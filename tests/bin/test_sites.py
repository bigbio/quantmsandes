import csv
import json
import subprocess
import sys
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "sites.py"

HEADER = "PSMId\tfilename\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n"


def candidate(position, aa, accession, assigned, flr):
    return {"position": position, "amino_acid": aa, "name": "Phospho", "accession": accession,
            "assigned": assigned,
            "scores": [{"score_name": "onsite_lucxor_local_flr", "score_value": flr},
                       {"score_name": "onsite_lucxor_delta_score", "score_value": 10.0}]}


def onsite_table(path, rows):
    pq.write_table(pa.Table.from_pylist(rows), path)


def row(feature_id, run, sequence, candidates):
    return {"feature_id": feature_id, "peptidoform": sequence, "sequence": sequence, "charge": 2,
            "run_file_name": run, "scan": [feature_id + 1], "modification_candidates": candidates}


def run_sites(tmp_path, onsite_files, ptm="UNIMOD:21", residues="STY", fails=False):
    fasta = tmp_path / "db.fasta"
    fasta.write_text(">sp|P1|A desc\nMKAAPEPSKLL\n>sp|P2|B\nGGPEPSKGG\n>sp|P3|C\nMATCK\n")
    psms = tmp_path / "g.target.psms.txt"
    lines = [
        "r1/scan=1_1_2\tr1\t1\t0.001\t0.001\tK.PEPS+79.96633K.L\tsp|P1|A\tsp|P2|B\n",
        "r2/scan=2_2_2\tr2\t1\t0.001\t0.001\tK.PEPS+79.96633K.L\tsp|P1|A\n",
        "r2/scan=3_3_2\tr2\t1\t0.001\t0.001\tK.PEPS+79.96633K.L\tsp|P1|A\n",
        "r1/scan=4_4_2\tr1\t1\t0.001\t0.001\tM.AT+79.96633CK.-\tsp|P3|C\n",
    ]
    psms.write_text(HEADER + "".join(lines))
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"runs": [{"run": "r1", "project": "PXD1"}, {"run": "r2", "project": "PXD2"}],
                                "units": []}))
    out = tmp_path / f"{ptm.replace(':', '_')}.tsv"
    done = subprocess.run([sys.executable, str(SCRIPT), "--onsite", *map(str, onsite_files), "--psms", str(psms),
                           "--fasta", str(fasta), "--plan", str(plan), "--ptm", ptm, "--residues", residues,
                           "--out", str(out)],
                          check=not fails, capture_output=True, text=True)
    if fails:
        assert done.returncode != 0
        return done.stderr
    with out.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        assert reader.fieldnames == ["protein", "residue", "position", "psms", "studies"]
        return list(reader)


def test_counts_confident_sites_per_protein_position(tmp_path):
    a = tmp_path / "r1.UNIMOD_21.psm.parquet"
    onsite_table(a, [
        row(0, "r1", "PEPSK", [candidate(4, "S", "UNIMOD:21", True, 0.001),
                               candidate(2, "E", "UNIMOD:21", False, 0.001)]),
        row(3, "r1", "ATCK", [candidate(2, "T", "UNIMOD:21", True, 0.2)]),
    ])
    b = tmp_path / "r2.UNIMOD_21.psm.parquet"
    onsite_table(b, [
        row(1, "r2", "PEPSK", [candidate(4, "S", "UNIMOD:21", True, 0.005)]),
        row(2, "r2", "PEPSK", [candidate(1, "P", "UNIMOD:21", True, 0.001),
                               candidate(4, "S", "UNIMOD:21", False, 0.001)]),
    ])
    got = run_sites(tmp_path, [a, b])
    assert got == [
        {"protein": "sp|P1|A", "residue": "S", "position": "8", "psms": "2", "studies": "2"},
        {"protein": "sp|P2|B", "residue": "S", "position": "6", "psms": "1", "studies": "1"},
    ]


def test_no_onsite_tables_writes_header_only(tmp_path):
    assert run_sites(tmp_path, []) == []


def test_only_sites_on_the_ptm_residues(tmp_path):
    a = tmp_path / "r1.UNIMOD_1.psm.parquet"
    onsite_table(a, [
        row(0, "r1", "PEPSK", [candidate(5, "K", "UNIMOD:1", True, 0.001),
                               candidate(4, "S", "UNIMOD:1", True, 0.001),
                               candidate(0, "N-term", "UNIMOD:1", True, 0.001)]),
    ])
    got = run_sites(tmp_path, [a], ptm="UNIMOD:1", residues="K")
    assert got == [
        {"protein": "sp|P1|A", "residue": "K", "position": "9", "psms": "1", "studies": "1"},
        {"protein": "sp|P2|B", "residue": "K", "position": "7", "psms": "1", "studies": "1"},
    ]


def test_empty_or_missing_amino_acid_is_not_a_site(tmp_path):
    a = tmp_path / "r1.UNIMOD_21.psm.parquet"
    onsite_table(a, [
        row(0, "r1", "PEPSK", [candidate(4, "S", "UNIMOD:21", True, 0.001),
                               candidate(3, "", "UNIMOD:21", True, 0.001),
                               candidate(2, None, "UNIMOD:21", True, 0.001)]),
    ])
    got = run_sites(tmp_path, [a])
    assert [(g["protein"], g["residue"], g["position"]) for g in got] == [
        ("sp|P1|A", "S", "8"), ("sp|P2|B", "S", "6")]


def test_a_run_missing_from_the_plan_is_an_error(tmp_path):
    a = tmp_path / "r9.UNIMOD_21.psm.parquet"
    onsite_table(a, [row(0, "r9", "PEPSK", [candidate(4, "S", "UNIMOD:21", True, 0.001)])])
    err = run_sites(tmp_path, [a], fails=True)
    assert "run r9 is not in the plan" in err


def no_flr(position, aa, accession, assigned):
    c = candidate(position, aa, accession, assigned, None)
    c["scores"] = []
    return c


def test_unambiguous_psm_without_flr_is_counted(tmp_path):
    a = tmp_path / "r1.UNIMOD_21.psm.parquet"
    onsite_table(a, [row(0, "r1", "PEPSK", [no_flr(4, "S", "UNIMOD:21", True)])])
    got = run_sites(tmp_path, [a])
    assert [(g["protein"], g["residue"], g["position"], g["psms"]) for g in got] == [
        ("sp|P1|A", "S", "8", "1"), ("sp|P2|B", "S", "6", "1")]


def test_psm_without_flr_and_an_unassigned_alternative_is_not_counted(tmp_path):
    a = tmp_path / "r1.UNIMOD_21.psm.parquet"
    onsite_table(a, [row(0, "r1", "PEPSK", [no_flr(4, "S", "UNIMOD:21", True),
                                            no_flr(1, "P", "UNIMOD:21", False)])])
    assert run_sites(tmp_path, [a], residues="SP") == []


def test_proteins_come_from_the_row_across_several_psm_files(tmp_path):
    fasta = tmp_path / "db.fasta"
    fasta.write_text(">sp|P1|A\nMKAAPEPSKLL\n>sp|P2|B\nGGPEPSKGG\n")
    first = tmp_path / "G.cohort.target.psms.txt"
    first.write_text(HEADER + "r1/scan=1_1_2\tr1\t1\t0.001\t0.001\tK.PEPS+79.96633K.L\tsp|P1|A\n")
    empty = tmp_path / "H.cohort.target.psms.txt"
    empty.write_text(HEADER)
    second = tmp_path / "P.cohort.target.psms.txt"
    second.write_text(HEADER + "r2/scan=2_2_2\tr2\t1\t0.001\t0.001\tK.PEPS+79.96633K.L\tsp|P2|B\n")
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"runs": [{"run": "r1", "project": "G"}, {"run": "r2", "project": "P"}], "units": []}))
    onsite = tmp_path / "r2.UNIMOD_21.psm.parquet"
    onsite_table(onsite, [row(1, "r2", "PEPSK", [candidate(4, "S", "UNIMOD:21", True, 0.001)])])
    out = tmp_path / "UNIMOD_21.tsv"
    subprocess.run([sys.executable, str(SCRIPT), "--onsite", str(onsite), "--psms", str(first), str(empty), str(second),
                    "--fasta", str(fasta), "--plan", str(plan), "--ptm", "UNIMOD:21", "--residues", "STY",
                    "--out", str(out)], check=True)
    with out.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert [(r["protein"], r["position"], r["psms"], r["studies"]) for r in rows] == [("sp|P2|B", "6", "1", "1")]
