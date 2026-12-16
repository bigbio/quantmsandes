#!/usr/bin/env python3
"""Write the onsite PSM tables of a group: one `<run>.psm.parquet` per listed run.

Reads the group's pooled andes PSM file (`<group>.target.psms.txt`) and keeps the target PSMs
with q-value <= 0.01 that carry the PTM on one of its residues. Peptides become ProForma with
Unimod accessions; each delta is split into the run's own search modifications (plan.json). `feature_id` is the PSM's 0-based row in the PSM file, so later steps can find its
proteins there. A run without such a PSM gets no table: onsite refuses a run with no rows.
"""

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

Q_VALUE_MAX = 0.01

UNIMOD = {
    "TMTpro": (304.207146, "UNIMOD:2016"),
    "TMT6plex": (229.162932, "UNIMOD:737"),
    "Acetyl": (42.010565, "UNIMOD:1"),
    "GlyGly": (114.042927, "UNIMOD:121"),
    "Phospho": (79.966331, "UNIMOD:21"),
    "Oxidation": (15.994915, "UNIMOD:35"),
    "Carbamidomethyl": (57.021464, "UNIMOD:4"),
    "Deamidated": (0.984016, "UNIMOD:7"),
    "Gln->pyro-Glu": (-17.026549, "UNIMOD:28"),
    "Glu->pyro-Glu": (-18.010565, "UNIMOD:27"),
    "Carbamyl": (43.005814, "UNIMOD:5"),
}
DELTA_TOLERANCE = 0.001

MOD_NAME = re.compile(r"^\s*(.+?)\s*\(([^()]*)\)\s*$")
FLANKED = re.compile(r"^[A-Z\-]\.(.*)\.[A-Z\-]$")
TOKEN = re.compile(r"([A-Z])|([+\-]\d+(?:\.\d+)?)")
SCAN = re.compile(r"scan=(\d+)")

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

    def __init__(self, label, mass, accession, residues, nterm, fixed):
        self.label = label
        self.mass = mass
        self.accession = accession
        self.residues = residues
        self.nterm = nterm
        self.fixed = fixed

    def on(self, aa):
        return not self.residues or aa in self.residues


def parse_mod(label, fixed):
    m = MOD_NAME.match(label)
    if not m or m.group(1) not in UNIMOD:
        raise ValueError(f"cannot map search modification {label!r} to a Unimod mass")
    mass, accession = UNIMOD[m.group(1)]
    where = m.group(2).replace("Protein N-term", "N-term")
    nterm = "N-term" in where
    residues = where.replace("N-term", "").replace(" ", "")
    if "C-term" in where or not re.fullmatch(r"[A-Z]*", residues) or not (residues or nterm):
        raise ValueError(f"cannot map search modification {label!r}: unsupported position {m.group(2)!r}")
    return Mod(label, mass, accession, residues, nterm, fixed)


def mod_list(args, flag):
    if flag not in args:
        return []
    i = args.index(flag)
    if i + 1 >= len(args):
        raise ValueError(f"{flag} without a value")
    return [m.strip() for m in args[i + 1].split(",") if m.strip()]


def search_mods(args):
    """The fixed and variable modifications of a run's andes arguments."""
    return [parse_mod(label, True) for label in mod_list(args, "--fixed-mods")] + \
        [parse_mod(label, False) for label in mod_list(args, "--variable-mods")]


def options(mods, aa, nterm):
    """The modifications one slot of residue `aa` may carry: the residue slot, or the N-terminal
    slot of the first residue. A fixed modification is the default; a variable one replaces it;
    the slot may stay empty only without a fixed modification."""
    on = [m for m in mods if m.nterm == nterm and m.on(aa)]
    return on + ([] if any(m.fixed for m in on) else [None])


def decompose(delta, aa, first, mods, psm_id):
    """The (N-terminal mod, residue mod) whose masses sum to `delta` on residue `aa`."""
    nterms = options(mods, aa, True) if first else [None]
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
    if len(found) > 1:
        raise ValueError(f"ambiguous modification delta {delta:+.5f} on {aa} in PSM {psm_id}: "
                         f"{len(found)} sums of the search modifications ({labels}) match")
    return next(iter(found.values()))


def to_proforma(peptide, psm_id, mods):
    """The ProForma peptidoform, the plain sequence and the residue modifications
    (1-based position, residue, accession) of an andes peptide such as `K.PEPS+79.96633K.A`.

    A delta follows the residue it modifies; on the first residue it may also hold the
    N-terminal modification, summed with the residue's own.
    """
    m = FLANKED.match(peptide)
    core = m.group(1) if m else peptide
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
            text.append(aa)
            continue
        n, r = decompose(delta, aa, i == 0, mods, psm_id)
        if n is not None:
            nterm = n.accession
        if r is not None:
            sites.append((i + 1, aa, r.accession))
            text.append(f"{aa}[{r.accession}]")
        else:
            text.append(aa)
    proforma = (f"[{nterm}]-" if nterm else "") + "".join(text)
    return proforma, "".join(aa for aa, _ in residues), sites


def scan_and_charge(psm_id):
    """The scan (first number after `scan=`) and the charge (last `_` field) of a PSMId."""
    m = SCAN.search(psm_id)
    if not m:
        raise ValueError(f"no scan in PSMId {psm_id}")
    return int(m.group(1)), int(psm_id.rsplit("_", 1)[1])


def read_psms(path):
    """Rows of the PSM file as dicts; the proteins spill over the trailing columns."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        need = ["PSMId", "filename", "q-value", "posterior_error_prob", "peptide", "proteinIds"]
        missing = [c for c in need if c not in header]
        if missing:
            sys.exit(f"site_inputs.py: {path}: missing column(s) {', '.join(missing)}")
        cols = {c: header.index(c) for c in need}
        first_protein = cols["proteinIds"]
        for i, line in enumerate(fh):
            fields = line.rstrip("\n").split("\t")
            yield i, {
                "psm_id": fields[cols["PSMId"]],
                "run": fields[cols["filename"]],
                "q": float(fields[cols["q-value"]]),
                "pep": float(fields[cols["posterior_error_prob"]]),
                "peptide": fields[cols["peptide"]],
                "proteins": [p for p in fields[first_protein:] if p],
            }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--psms", required=True, help="the group's <group>.target.psms.txt")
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
    mods = {run: search_mods(plan_runs[run].get("args", [])) for run in runs}
    rows = defaultdict(list)
    for i, p in read_psms(args.psms):
        if p["run"] not in runs or p["q"] > Q_VALUE_MAX:
            continue
        peptidoform, sequence, sites = to_proforma(p["peptide"], p["psm_id"], mods[p["run"]])
        if not any(acc == args.ptm and aa in args.residues for _, aa, acc in sites):
            continue
        scan, charge = scan_and_charge(p["psm_id"])
        rows[p["run"]].append({
            "feature_id": i,
            "peptidoform": peptidoform,
            "sequence": sequence,
            "charge": charge,
            "posterior_error_probability": p["pep"],
            "is_decoy": False,
            "run_file_name": p["run"],
            "scan": [scan],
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
          f"{len(runs)} run(s)", file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except ValueError as e:
        sys.exit(f"site_inputs.py: {e}")
