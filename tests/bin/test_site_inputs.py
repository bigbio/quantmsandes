import importlib.util
import subprocess
import sys
from pathlib import Path

import pyarrow.parquet as pq
import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "site_inputs.py"
_spec = importlib.util.spec_from_file_location("site_inputs", SCRIPT)
site_inputs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(site_inputs)

HEADER = "PSMId\tfilename\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n"


def psm(run, scan, charge, q, pep, *proteins, pep_value=0.001):
    return "\t".join([f"{run}/scan={scan}_{scan}_{charge}", run, "1.5", str(q), str(pep_value), pep, *proteins]) + "\n"


def test_proforma_residue_deltas():
    assert site_inputs.to_proforma("K.YEC+57.02146KS+79.96633AF.S", "id") == (
        "YEC[UNIMOD:4]KS[UNIMOD:21]AF", "YECKSAF")
    assert site_inputs.to_proforma("L.YRDVM+15.99492LENY.R", "id") == ("YRDVM[UNIMOD:35]LENY", "YRDVMLENY")
    assert site_inputs.to_proforma("-.AK+114.04293K+42.01057R.-", "id") == (
        "AK[UNIMOD:121]K[UNIMOD:1]R", "AKKR")


def test_proforma_n_terminal_delta():
    assert site_inputs.to_proforma("R.+304.20715PEPT+79.96633IDEK+304.20715.A", "id") == (
        "[UNIMOD:2016]-PEPT[UNIMOD:21]IDEK[UNIMOD:2016]", "PEPTIDEK")
    assert site_inputs.to_proforma("-.+42.01057M+15.99492AS.K", "id") == ("[UNIMOD:1]-M[UNIMOD:35]AS", "MAS")


def test_proforma_without_flanks_and_negative_delta():
    assert site_inputs.to_proforma("Q-17.02655PEPTIDE", "id") == ("Q[UNIMOD:28]PEPTIDE", "QPEPTIDE")


def test_unknown_delta_is_an_error():
    with pytest.raises(ValueError, match=r"\+12\.34500.*run1/scan=5_5_2"):
        site_inputs.to_proforma("K.PEPS+12.345K.A", "run1/scan=5_5_2")


def test_scan_and_charge_from_psm_id():
    assert site_inputs.scan_and_charge("PDC000749.C3L-07111_5136/scan=81433_81433_3") == (81433, 3)
    assert site_inputs.scan_and_charge("run/controllerType=0 controllerNumber=1 scan=12_12_2") == (12, 2)
    with pytest.raises(ValueError, match="no scan"):
        site_inputs.scan_and_charge("run/index=4_4_2")


def test_writes_one_table_per_run_with_ptm_psms(tmp_path):
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER
                    + psm("P1.r1", 10, 2, 0.001, "K.PEPS+79.96633K.A", "sp|P1|A", "sp|P2|B")
                    + psm("P1.r1", 11, 3, 0.001, "K.PEPSK.A", "sp|P1|A")
                    + psm("P1.r1", 12, 2, 0.02, "K.PEPS+79.96633K.A", "sp|P1|A")
                    + psm("P1.r2", 7, 2, 0.005, "K.AT+79.96633C+57.02146K.A", "sp|P3|C")
                    + psm("P1.r3", 8, 2, 0.005, "K.AT+79.96633CK.A", "sp|P3|C"))
    out = tmp_path / "psm"
    subprocess.run([sys.executable, str(SCRIPT), "--psms", str(psms), "--ptm", "UNIMOD:21",
                    "--runs", "P1.r1", "P1.r2", "--out-dir", str(out)], check=True)
    assert sorted(p.name for p in out.iterdir()) == ["P1.r1.psm.parquet", "P1.r2.psm.parquet"]
    r1 = pq.read_table(out / "P1.r1.psm.parquet").to_pylist()
    assert len(r1) == 1
    row = r1[0]
    assert row["peptidoform"] == "PEPS[UNIMOD:21]K"
    assert row["sequence"] == "PEPSK"
    assert row["charge"] == 2
    assert row["scan"] == [10]
    assert row["run_file_name"] == "P1.r1"
    assert row["is_decoy"] is False
    assert row["feature_id"] == 0
    assert row["anchor_protein"] == "sp|P1|A"
    assert row["q_value"] == pytest.approx(0.001)
    r2 = pq.read_table(out / "P1.r2.psm.parquet").to_pylist()
    assert [r["peptidoform"] for r in r2] == ["AT[UNIMOD:21]C[UNIMOD:4]K"]
    assert r2[0]["feature_id"] == 3


def test_run_without_ptm_psms_gets_no_table(tmp_path):
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER + psm("r1", 10, 2, 0.001, "K.PEPSK.A", "sp|P1|A"))
    out = tmp_path / "psm"
    subprocess.run([sys.executable, str(SCRIPT), "--psms", str(psms), "--ptm", "UNIMOD:21",
                    "--runs", "r1", "--out-dir", str(out)], check=True)
    assert list(out.iterdir()) == []
