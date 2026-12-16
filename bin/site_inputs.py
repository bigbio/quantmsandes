#!/usr/bin/env python3
"""Write the onsite PSM tables of a group: one `<run>.psm.parquet` per listed run.

Reads the group's pooled andes PSM file (`<group>.target.psms.txt`) and keeps the target PSMs
with q-value <= 0.01 whose peptide carries the PTM. Peptides become ProForma with Unimod
accessions. `feature_id` is the PSM's 0-based row in the PSM file, so later steps can find its
proteins there. A run without such a PSM gets no table: onsite refuses a run with no rows.
"""

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

Q_VALUE_MAX = 0.01

DELTAS = [
    (57.021464, "UNIMOD:4"),
    (15.994915, "UNIMOD:35"),
    (79.966331, "UNIMOD:21"),
    (42.010565, "UNIMOD:1"),
    (114.042927, "UNIMOD:121"),
    (229.162932, "UNIMOD:737"),
    (304.207146, "UNIMOD:2016"),
    (0.984016, "UNIMOD:7"),
    (-17.026549, "UNIMOD:28"),
    (-18.010565, "UNIMOD:27"),
    (43.005814, "UNIMOD:5"),
]
DELTA_TOLERANCE = 0.001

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


def accession_of(delta, psm_id):
    for mass, accession in DELTAS:
        if abs(delta - mass) <= DELTA_TOLERANCE:
            return accession
    raise ValueError(f"unknown modification delta {delta:+.5f} in PSM {psm_id}")


def to_proforma(peptide, psm_id):
    """The (ProForma peptidoform, plain sequence) of an andes peptide such as `K.PEPS+79.96633K.A`.

    A delta modifies the residue before it; a delta before the first residue is N-terminal.
    """
    m = FLANKED.match(peptide)
    core = m.group(1) if m else peptide
    nterm = []
    residues = []
    pos = 0
    for tok in TOKEN.finditer(core):
        if tok.start() != pos:
            raise ValueError(f"cannot read peptide {peptide!r} of PSM {psm_id}")
        pos = tok.end()
        if tok.group(1):
            residues.append([tok.group(1), []])
        else:
            accession = accession_of(float(tok.group(2)), psm_id)
            (residues[-1][1] if residues else nterm).append(accession)
    if pos != len(core) or not residues:
        raise ValueError(f"cannot read peptide {peptide!r} of PSM {psm_id}")
    proforma = "".join(f"[{a}]" for a in nterm) + ("-" if nterm else "")
    proforma += "".join(aa + "".join(f"[{a}]" for a in mods) for aa, mods in residues)
    return proforma, "".join(aa for aa, _ in residues)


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
    parser.add_argument("--ptm", required=True, help="Unimod accession of the site PTM, e.g. UNIMOD:21")
    parser.add_argument("--runs", nargs="+", required=True, help="run ids to write")
    parser.add_argument("--out-dir", required=True, help="folder for the <run>.psm.parquet tables")
    args = parser.parse_args()

    runs = set(args.runs)
    tag = f"[{args.ptm}]"
    rows = defaultdict(list)
    for i, p in read_psms(args.psms):
        if p["run"] not in runs or p["q"] > Q_VALUE_MAX:
            continue
        peptidoform, sequence = to_proforma(p["peptide"], p["psm_id"])
        if tag not in peptidoform:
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
