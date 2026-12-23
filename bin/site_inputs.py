#!/usr/bin/env python3
"""Write the onsite PSM tables of a group: one `<run>.psm.parquet` per listed run.

Reads the group's andes PSM files and keeps the target PSMs
with q-value <= 0.01 that carry the PTM on one of its residues. Peptides become ProForma with
Unimod accessions; each delta is split into the run's own search modifications (the run's
`mods` in plan.json). The charge is the file's `charge` column; the scan is the field after
the spectrum title in the PSMId (`<run>/<title>_<scan>_<rank>`, `_<row>` appended when the
spectrum gave several rows). `feature_id` is the PSM's 0-based row in the PSM files read one
after the other in the order given, so later steps can find its proteins there. A run without such a PSM gets no table: onsite refuses a
run with no rows.
"""

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

import unimod

Q_VALUE_MAX = 0.01

DELTA_TOLERANCE = 0.001

FLANKED = re.compile(r"^[A-Z_\-]\.(.*)\.[A-Z_\-]$")
TOKEN = re.compile(r"([A-Z])|([+\-]\d+(?:\.\d+)?)")
SCAN = re.compile(r"scan=(\d+)")
INTEGER = re.compile(r"-?\d+")

SCHEMA = pa.schema([
    ("feature_id", pa.int64()),
    ("peptidoform", pa.string()),
    ("sequence", pa.string()),
    ("charge", pa.int16()),
    ("posterior_error_probability", pa.float64()),
    ("is_decoy", pa.bool_()),
    ("run_file_name", pa.string()),
    ("scan", pa.list_(pa.int32())),
    ("anchor_protein", pa.string()),
    ("q_value", pa.float64()),
])


class Mod:
    """One search modification: Unimod mass and accession, the residues it may sit on (empty
    for any residue of an N-terminal modification) and whether it is N-terminal or fixed."""

    def __init__(self, label, mass, accession, residues, nterm, fixed, protein=False):
        self.label = label
        self.protein = protein
        self.mass = mass
        self.accession = accession
        self.residues = residues
        self.nterm = nterm
        self.fixed = fixed

    def on(self, aa):
        return not self.residues or aa in self.residues


def parse_mod(label, fixed):
    resolved = unimod.resolve(label)
    if resolved is None:
        raise ValueError(f"cannot map search modification {label!r} to a Unimod mass")
    accession, mass = resolved
    position = unimod.split(label)[1]
    where = position.replace("Protein N-term", "N-term")
    nterm = "N-term" in where
    residues = where.replace("N-term", "").replace(" ", "")
    if "C-term" in where or not re.fullmatch(r"[A-Z]*", residues) or not (residues or nterm):
        raise ValueError(f"cannot map search modification {label!r}: unsupported position {position!r}")
    return Mod(label, mass, accession, residues, nterm, fixed, protein="Protein N-term" in position)


def run_mods(run):
    """The `mods` of a plan run: its fixed and variable modification labels."""
    mods = run.get("mods")
    if not isinstance(mods, dict) or not all(isinstance(mods.get(k), list) for k in ("fixed", "variable")):
        raise ValueError(f"run {run.get('run')} has no `mods` with `fixed` and `variable` lists in the plan; "
                         "write the plan with an andes that records them")
    return mods


def search_mods(mods):
    """The fixed and variable modifications of a run's plan `mods`."""
    return [parse_mod(label, True) for label in mods["fixed"]] + \
        [parse_mod(label, False) for label in mods["variable"]]


class AmbiguousDelta(ValueError):
    """A delta that several sums of the search modifications explain."""


def options(mods, aa, nterm, protein_nterm=True):
    """The modifications one slot of residue `aa` may carry: the residue slot, or the N-terminal
    slot of the first residue. A fixed modification is the default; a variable one replaces it;
    the slot may stay empty only without a fixed modification. A protein N-terminal
    modification is left out of a peptide that is not at the protein N-terminus."""
    on = [m for m in mods if m.nterm == nterm and m.on(aa) and (protein_nterm or not m.protein)]
    return on + ([] if any(m.fixed for m in on) else [None])


def decompose(delta, aa, first, mods, psm_id, ptm=None, protein_nterm=True):
    """The (N-terminal mod, residue mod) whose masses sum to `delta` on residue `aa`.

    When the sums that match are one modification read either as N-terminal or as on the
    first residue, and it is not the site PTM `ptm`, the N-terminal reading is taken: the
    choice moves no site. Without `ptm` such a delta is ambiguous."""
    nterms = options(mods, aa, True, protein_nterm) if first else [None]
    found = {}
    for n in nterms:
        for r in options(mods, aa, False):
            if n is None and r is None:
                continue
            total = (n.mass if n else 0.0) + (r.mass if r else 0.0)
            if abs(delta - total) <= DELTA_TOLERANCE:
                key = (n.accession if n else None, r.accession if r else None)
                found[key] = (n, r)
    labels = ", ".join(m.label for m in mods) or "none"
    if not found:
        raise ValueError(f"unknown modification delta {delta:+.5f} on {aa} in PSM {psm_id} "
                         f"(search modifications: {labels})")
    if len(found) > 1 and ptm is not None:
        accessions = {tuple(sorted(a for a in key if a)) for key in found}
        if len(accessions) == 1 and ptm not in next(iter(accessions)):
            nterminal = [v for key, v in found.items() if key[0] is not None and key[1] is None]
            if len(nterminal) == 1:
                return nterminal[0]
    if len(found) > 1:
        raise AmbiguousDelta(f"ambiguous modification delta {delta:+.5f} on {aa} in PSM {psm_id}: "
                         f"{len(found)} sums of the search modifications ({labels}) match")
    return next(iter(found.values()))


def to_proforma(peptide, psm_id, mods, ptm=None):
    """The ProForma peptidoform, the plain sequence and the residue modifications
    (1-based position, residue, accession) of an andes peptide such as `K.PEPS+79.96633K.A`.

    A delta follows the residue it modifies; on the first residue it may also hold the
    N-terminal modification, summed with the residue's own. `ptm`, the site PTM, settles
    a label that reads as N-terminal or on the first residue (see `decompose`). A peptide
    whose preceding residue is not M, `-` or `_` is not at the protein N-terminus and takes
    no protein N-terminal modification.
    """
    m = FLANKED.match(peptide)
    core = m.group(1) if m else peptide
    protein_nterm = not m or peptide[0] in "-_M"
    residues = []
    pos = 0
    for tok in TOKEN.finditer(core):
        if tok.start() != pos:
            raise ValueError(f"cannot read peptide {peptide!r} of PSM {psm_id}")
        pos = tok.end()
        if tok.group(1):
            residues.append([tok.group(1), float("nan")])
        elif not residues:
            raise ValueError(f"delta before the first residue in peptide {peptide!r} of PSM {psm_id}")
        else:
            residues[-1][1] = float(tok.group(2))
    if pos != len(core) or not residues:
        raise ValueError(f"cannot read peptide {peptide!r} of PSM {psm_id}")
    nterm = None
    sites = []
    text = []
    for i, (aa, delta) in enumerate(residues):
        if delta != delta:
            fixed = [m.label for m in options(mods, aa, False) + (options(mods, aa, True) if i == 0 else [])
                     if m is not None and m.fixed and not m.protein]
            if fixed:
                raise ValueError(f"{aa} at position {i + 1} of peptide {peptide!r} in PSM {psm_id} carries no "
                                 f"delta, but the run searched {', '.join(fixed)} fixed on it")
            text.append(aa)
            continue
        n, r = decompose(delta, aa, i == 0, mods, psm_id, ptm, protein_nterm)
        if n is not None:
            nterm = n.accession
        if r is not None:
            sites.append((i + 1, aa, r.accession))
            text.append(f"{aa}[{r.accession}]")
        else:
            text.append(aa)
    proforma = (f"[{nterm}]-" if nterm else "") + "".join(text)
    return proforma, "".join(aa for aa, _ in residues), sites


def scan_of(psm_id, run):
    """The scan of an andes PSMId `<run>/<title>_<scan>_<rank>`, with `_<row>` appended when
    the spectrum gave several rows.

    The run prefix is removed, then the remainder is read both ways (two or three integer
    fields after the title). A title holding `scan=N` keeps the readings whose scan is N; of
    several readings left, the one whose title has no `_` is taken; any other case is an error.
    """
    prefix = f"{run}/"
    if not psm_id.startswith(prefix):
        raise ValueError(f"PSMId {psm_id} does not start with its run {prefix}")
    rest = psm_id[len(prefix):]
    readings = []
    for fields in (2, 3):
        parts = rest.rsplit("_", fields)
        if len(parts) == fields + 1 and parts[0] and all(INTEGER.fullmatch(x) for x in parts[1:]):
            readings.append((parts[0], int(parts[1])))
    if not readings:
        raise ValueError(f"PSMId {psm_id} is not <run>/<title>_<scan>_<rank>[_<row>]")
    if any(SCAN.search(title) for title, _ in readings):
        readings = [(t, n) for t, n in readings if SCAN.findall(t) and int(SCAN.findall(t)[-1]) == n]
        if not readings:
            raise ValueError(f"PSMId {psm_id}: the scan field disagrees with the scan= of its title")
    if len(readings) > 1:
        readings = [(t, n) for t, n in readings if "_" not in t]
    if len(readings) != 1:
        raise ValueError(f"PSMId {psm_id}: cannot tell the scan field from the title")
    return readings[0][1]


def read_psms(path):
    """Rows of the PSM file as dicts; the proteins spill over the trailing columns."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        need = ["PSMId", "filename", "charge", "q-value", "posterior_error_prob", "peptide", "proteinIds"]
        missing = [c for c in need if c not in header]
        if missing:
            raise ValueError(f"{path}: missing column(s) {', '.join(missing)}; the charge column is written "
                             "by andes rescore from PINs with charge columns")
        cols = {c: header.index(c) for c in need}
        first_protein = cols["proteinIds"]
        for i, line in enumerate(fh):
            fields = line.rstrip("\n").split("\t")
            charge = fields[cols["charge"]] if cols["charge"] < len(fields) else ""
            if not charge.isdigit() or int(charge) < 1:
                raise ValueError(f"{path}: line {i + 2}: charge {charge!r} is not a positive integer")
            yield i, {
                "psm_id": fields[cols["PSMId"]],
                "run": fields[cols["filename"]],
                "charge": int(charge),
                "q": float(fields[cols["q-value"]]),
                "pep": float(fields[cols["posterior_error_prob"]]),
                "peptide": fields[cols["peptide"]],
                "proteins": [p for p in fields[first_protein:] if p],
            }


def read_all(paths):
    """Rows of the PSM files one after the other, numbered from 0 across all of them. With
    several files, a PSMId found in two of them is an error."""
    check = len(paths) > 1
    seen = {}
    offset = 0
    for path in paths:
        n = 0
        for i, p in read_psms(path):
            if check:
                if seen.get(p["psm_id"], path) != path:
                    raise ValueError(f"{p['psm_id']}: in {seen[p['psm_id']]} and {path}")
                seen[p["psm_id"]] = path
            n = i + 1
            yield offset + i, p
        offset += n


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--psms", nargs="+", required=True,
                        help="the group's <group>.target.psms.txt, or its projects' <project>.cohort.target.psms.txt")
    parser.add_argument("--plan", required=True, help="andes cohort plan.json (each run's search modifications)")
    parser.add_argument("--ptm", required=True, help="Unimod accession of the site PTM, e.g. UNIMOD:21")
    parser.add_argument("--residues", required=True, help="residues the site PTM is localized on, e.g. STY")
    parser.add_argument("--runs", nargs="+", required=True, help="run ids to write")
    parser.add_argument("--out-dir", required=True, help="folder for the <run>.psm.parquet tables")
    args = parser.parse_args()

    runs = set(args.runs)
    with open(args.plan) as fh:
        plan_runs = {r["run"]: r for r in json.load(fh).get("runs", [])}
    missing = sorted(runs - plan_runs.keys())
    if missing:
        raise ValueError(f"run(s) not in the plan: {', '.join(missing)}")
    mods = {run: search_mods(run_mods(plan_runs[run])) for run in runs}
    rows = defaultdict(list)
    ambiguous = 0
    for i, p in read_all(args.psms):
        if p["run"] not in runs or p["q"] > Q_VALUE_MAX:
            continue
        try:
            peptidoform, sequence, sites = to_proforma(p["peptide"], p["psm_id"], mods[p["run"]], args.ptm)
        except AmbiguousDelta:
            ambiguous += 1
            continue
        if not any(acc == args.ptm and aa in args.residues for _, aa, acc in sites):
            continue
        rows[p["run"]].append({
            "feature_id": i,
            "peptidoform": peptidoform,
            "sequence": sequence,
            "charge": p["charge"],
            "posterior_error_probability": p["pep"],
            "is_decoy": False,
            "run_file_name": p["run"],
            "scan": [scan_of(p["psm_id"], p["run"])],
            "anchor_protein": p["proteins"][0] if p["proteins"] else None,
            "q_value": p["q"],
        })

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for run in args.runs:
        if rows[run]:
            pq.write_table(pa.Table.from_pylist(rows[run], schema=SCHEMA), out / f"{run}.psm.parquet")
    written = sum(1 for r in args.runs if rows[r])
    print(f"site_inputs.py: {sum(len(v) for v in rows.values())} {args.ptm} PSM(s) in {written} of "
          f"{len(runs)} run(s); {ambiguous} PSM(s) left out with a delta several sums of the search "
          f"modifications explain", file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except ValueError as e:
        sys.exit(f"site_inputs.py: {e}")
