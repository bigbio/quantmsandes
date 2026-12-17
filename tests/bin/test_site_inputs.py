import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pyarrow.parquet as pq
import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "site_inputs.py"
sys.path.insert(0, str(SCRIPT.parent))
_spec = importlib.util.spec_from_file_location("site_inputs", SCRIPT)
site_inputs = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(site_inputs)

HEADER = "PSMId\tfilename\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n"

TMTPRO = site_inputs.search_mods([
    "--fixed-mods", "Carbamidomethyl (C), TMTpro (K), TMTpro (N-term)",
    "--variable-mods", "Oxidation (M), GlyGly (K)",
])
PHOSPHO = site_inputs.search_mods([
    "--fixed-mods", "Carbamidomethyl (C)",
    "--variable-mods", "Oxidation (M), Phospho (STY), Acetyl (Protein N-term), Deamidated (NQ)",
])


def psm(run, scan, charge, q, pep, *proteins, pep_value=0.001):
    return "\t".join([f"{run}/scan={scan}_{scan}_{charge}", run, "1.5", str(q), str(pep_value), pep, *proteins]) + "\n"


def plan_file(tmp_path, runs):
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"runs": [{"run": r, "group": "g", "args": ["--enzyme", "trypsin", *args]}
                                         for r, args in runs.items()], "units": []}))
    return plan


def test_real_tmtpro_peptides_with_summed_n_terminal_deltas():
    assert site_inputs.to_proforma("K.L+304.20715HEEELQELQAQLQEQHVQLDVDVSK+114.04293PDLTAALR.D", "id", TMTPRO)[:2] == (
        "[UNIMOD:2016]-LHEEELQELQAQLQEQHVQLDVDVSK[UNIMOD:121]PDLTAALR",
        "LHEEELQELQAQLQEQHVQLDVDVSKPDLTAALR")
    assert site_inputs.to_proforma(
        "R.L+304.20715SNSTSPTSFVAWGGGAGTTHLNVQWQPSGGVTEPGSSGSPLYSPEK+304.20715R.V", "id", TMTPRO)[0] == (
        "[UNIMOD:2016]-LSNSTSPTSFVAWGGGAGTTHLNVQWQPSGGVTEPGSSGSPLYSPEK[UNIMOD:2016]R")
    assert site_inputs.to_proforma("K.K+418.25007LEEK+304.20715.A", "id", TMTPRO)[0] == (
        "[UNIMOD:2016]-K[UNIMOD:121]LEEK[UNIMOD:2016]")
    assert site_inputs.to_proforma("K.M+320.20206PEPK+304.20715.A", "id", TMTPRO)[0] == (
        "[UNIMOD:2016]-M[UNIMOD:35]PEPK[UNIMOD:2016]")
    assert site_inputs.to_proforma("K.C+361.22861PEPK+304.20715.A", "id", TMTPRO)[0] == (
        "[UNIMOD:2016]-C[UNIMOD:4]PEPK[UNIMOD:2016]")


def test_first_lysine_with_fixed_tmtpro_on_k_and_n_term():
    proforma, sequence, sites = site_inputs.to_proforma("R.K+608.41429AEGK+114.04293.A", "id", TMTPRO)
    assert proforma == "[UNIMOD:2016]-K[UNIMOD:2016]AEGK[UNIMOD:121]"
    assert sequence == "KAEGK"
    assert sites == [(1, "K", "UNIMOD:2016"), (5, "K", "UNIMOD:121")]


def test_non_first_residue_delta_is_a_plain_residue_mod():
    proforma, _, sites = site_inputs.to_proforma("K.AEM+15.99492S+79.96633C+57.02146K.A", "id", PHOSPHO)
    assert proforma == "AEM[UNIMOD:35]S[UNIMOD:21]C[UNIMOD:4]K"
    assert sites == [(3, "M", "UNIMOD:35"), (4, "S", "UNIMOD:21"), (5, "C", "UNIMOD:4")]


def test_variable_n_terminal_acetyl_on_first_residue():
    assert site_inputs.to_proforma("-.S+121.97690EPK.A", "id", PHOSPHO)[0] == "[UNIMOD:1]-S[UNIMOD:21]EPK"
    assert site_inputs.to_proforma("-.M+42.01057SEPK.A", "id", PHOSPHO)[0] == "[UNIMOD:1]-MSEPK"


def test_to_proforma_strips_underscore_flank():
    _, n_sequence, _ = site_inputs.to_proforma("_.M+42.01057SEPK.A", "id", PHOSPHO)
    assert n_sequence == "MSEPK"
    _, c_sequence, _ = site_inputs.to_proforma("K.AEM+15.99492SEPK._", "id", PHOSPHO)
    assert c_sequence == "AEMSEPK"


def test_fixed_modification_must_be_in_the_sum():
    with pytest.raises(ValueError, match=r"\+15\.99492.*r1/scan=5_5_2"):
        site_inputs.to_proforma("K.M+15.99492PEPK.A", "r1/scan=5_5_2", TMTPRO)


def test_ambiguous_delta_is_an_error():
    mods = site_inputs.search_mods(["--variable-mods", "Acetyl (K), Acetyl (N-term)"])
    with pytest.raises(ValueError, match=r"ambiguous.*\+42\.01057.*r1/scan=5_5_2"):
        site_inputs.to_proforma("R.K+42.01057PEPR.A", "r1/scan=5_5_2", mods)
    assert site_inputs.to_proforma("R.PK+42.01057EPR.A", "id", mods)[0] == "PK[UNIMOD:1]EPR"


def test_unknown_delta_names_delta_psm_and_modifications():
    with pytest.raises(ValueError, match=r"\+12\.34500.*run1/scan=5_5_2.*Phospho \(STY\)"):
        site_inputs.to_proforma("K.PEPS+12.345K.A", "run1/scan=5_5_2", PHOSPHO)


def test_unknown_modification_name_is_an_error():
    with pytest.raises(ValueError, match="Methyl \\(K\\)"):
        site_inputs.search_mods(["--variable-mods", "Oxidation (M), Methyl (K)"])


def test_scan_and_charge_from_psm_id():
    assert site_inputs.scan_and_charge("PDC000749.C3L-07111_5136/scan=81433_81433_3") == (81433, 3)
    assert site_inputs.scan_and_charge("run/controllerType=0 controllerNumber=1 scan=12_12_2") == (12, 2)
    with pytest.raises(ValueError, match="no scan"):
        site_inputs.scan_and_charge("run/index=4_4_2")


def run_script(tmp_path, psms, plan, ptm, residues, runs):
    out = tmp_path / "psm"
    subprocess.run([sys.executable, str(SCRIPT), "--psms", str(psms), "--plan", str(plan), "--ptm", ptm,
                    "--residues", residues, "--runs", *runs, "--out-dir", str(out)], check=True)
    return out


def test_writes_one_table_per_run_with_ptm_psms(tmp_path):
    args = ["--fixed-mods", "Carbamidomethyl (C)", "--variable-mods", "Phospho (STY)"]
    plan = plan_file(tmp_path, {"P1.r1": args, "P1.r2": args, "P1.r3": args})
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER
                    + psm("P1.r1", 10, 2, 0.001, "K.PEPS+79.96633K.A", "sp|P1|A", "sp|P2|B")
                    + psm("P1.r1", 11, 3, 0.001, "K.PEPSK.A", "sp|P1|A")
                    + psm("P1.r1", 12, 2, 0.02, "K.PEPS+79.96633K.A", "sp|P1|A")
                    + psm("P1.r2", 7, 2, 0.005, "K.AT+79.96633C+57.02146K.A", "sp|P3|C")
                    + psm("P1.r3", 8, 2, 0.005, "K.AT+79.96633CK.A", "sp|P3|C"))
    out = run_script(tmp_path, psms, plan, "UNIMOD:21", "STY", ["P1.r1", "P1.r2"])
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


def test_acetyl_k_ignores_n_terminal_and_other_residue_acetyl(tmp_path):
    plan = plan_file(tmp_path, {"r1": ["--variable-mods", "Acetyl (Protein N-term), Acetyl (K), Acetyl (S)"]})
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER
                    + psm("r1", 1, 2, 0.001, "-.M+42.01057ASK.A", "sp|P1|A")
                    + psm("r1", 2, 2, 0.001, "K.PS+42.01057EK.A", "sp|P1|A")
                    + psm("r1", 3, 2, 0.001, "K.PEK+42.01057R.A", "sp|P1|A"))
    out = run_script(tmp_path, psms, plan, "UNIMOD:1", "K", ["r1"])
    rows = pq.read_table(out / "r1.psm.parquet").to_pylist()
    assert [r["peptidoform"] for r in rows] == ["PEK[UNIMOD:1]R"]


def test_run_without_ptm_psms_gets_no_table(tmp_path):
    plan = plan_file(tmp_path, {"r1": ["--variable-mods", "Phospho (STY)"]})
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER + psm("r1", 10, 2, 0.001, "K.PEPSK.A", "sp|P1|A"))
    out = run_script(tmp_path, psms, plan, "UNIMOD:21", "STY", ["r1"])
    assert list(out.iterdir()) == []


PILOT_ARGS = ["--fixed-mods", "Carbamidomethyl (C), TMTpro (N-term)",
              "--variable-mods", "Oxidation (M), TMTpro (K), GG (K)"]


def test_pilot_gg_peptide_converts_and_is_selected(tmp_path):
    mods = site_inputs.search_mods(PILOT_ARGS)
    assert site_inputs.to_proforma("K.L+304.20715HEEELQELQAQLQEQHVQLDVDVSK+114.04293PDLTAALR.D", "id", mods)[0] == (
        "[UNIMOD:2016]-LHEEELQELQAQLQEQHVQLDVDVSK[UNIMOD:121]PDLTAALR")
    plan = plan_file(tmp_path, {"PDC1.s1": PILOT_ARGS})
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER
                    + psm("PDC1.s1", 81433, 4, 0.001, "K.L+304.20715HEEELQELQAQLQEQHVQLDVDVSK+114.04293PDLTAALR.D", "sp|X|Y")
                    + psm("PDC1.s1", 81434, 3, 0.001, "R.L+304.20715SNSTSPTSFVAWGGGAGTTHLNVQWQPSGGVTEPGSSGSPLYSPEK+304.20715R.V",
                          "sp|X|Y"))
    out = run_script(tmp_path, psms, plan, "UNIMOD:121", "K", ["PDC1.s1"])
    rows = pq.read_table(out / "PDC1.s1.psm.parquet").to_pylist()
    assert [(r["scan"], r["charge"]) for r in rows] == [([81433], 4)]


def test_tmt10plex_name_resolves_to_tmt6plex_mass():
    mods = site_inputs.search_mods(["--fixed-mods", "TMT10plex (K), TMT10plex (N-term)"])
    assert site_inputs.to_proforma("R.A+229.16293PEK+229.16293.L", "id", mods)[0] == (
        "[UNIMOD:737]-APEK[UNIMOD:737]")
