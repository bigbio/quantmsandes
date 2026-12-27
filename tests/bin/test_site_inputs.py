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

HEADER = "PSMId\tfilename\tcharge\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n"


def mods(fixed, variable):
    return {"fixed": fixed, "variable": variable}


TMTPRO = site_inputs.search_mods(mods(["Carbamidomethyl (C)", "TMTpro (K)", "TMTpro (N-term)"],
                                      ["Oxidation (M)", "GlyGly (K)"]))
PHOSPHO = site_inputs.search_mods(mods(["Carbamidomethyl (C)"],
                                       ["Oxidation (M)", "Phospho (STY)", "Acetyl (Protein N-term)",
                                        "Deamidated (NQ)"]))


def psm(run, scan, charge, q, pep, *proteins, pep_value=0.001, row=None):
    """A PSM row whose PSMId is a Thermo andes SpecId: rank 1, `_<row>` when `row` is given."""
    spec_id = f"{run}/controllerType=0 controllerNumber=1 scan={scan}_{scan}_1" + (f"_{row}" if row is not None else "")
    return "\t".join([spec_id, run, str(charge), "1.5", str(q), str(pep_value), pep, *proteins]) + "\n"


def plan_file(tmp_path, runs):
    """A plan whose runs carry `mods` and no modification flags in their args."""
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"runs": [{"run": r, "group": "g", "args": ["--enzyme", "trypsin"], "mods": m}
                                         for r, m in runs.items()], "units": []}))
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
    acetyl = site_inputs.search_mods(mods([], ["Acetyl (K)", "Acetyl (N-term)"]))
    with pytest.raises(ValueError, match=r"ambiguous.*\+42\.01057.*r1/scan=5_5_2"):
        site_inputs.to_proforma("R.K+42.01057PEPR.A", "r1/scan=5_5_2", acetyl)
    assert site_inputs.to_proforma("R.PK+42.01057EPR.A", "id", acetyl)[0] == "PK[UNIMOD:1]EPR"


def test_unknown_delta_names_delta_psm_and_modifications():
    with pytest.raises(ValueError, match=r"\+12\.34500.*run1/scan=5_5_2.*Phospho \(STY\)"):
        site_inputs.to_proforma("K.PEPS+12.345K.A", "run1/scan=5_5_2", PHOSPHO)


def test_unknown_modification_name_is_an_error():
    with pytest.raises(ValueError, match="Methyl \\(K\\)"):
        site_inputs.search_mods(mods([], ["Oxidation (M)", "Methyl (K)"]))


def test_plan_run_without_mods_is_an_error():
    with pytest.raises(ValueError, match="r1 has no `mods`"):
        site_inputs.run_mods({"run": "r1", "args": ["--variable-mods", "Phospho (STY)"]})


def test_bare_residue_with_a_fixed_modification_is_an_error():
    with pytest.raises(ValueError, match=r"C at position 3.*r1/scan=5_5_1.*Carbamidomethyl \(C\)"):
        site_inputs.to_proforma("K.AEC+57.02146CK.A".replace("C+57.02146C", "CC+57.02146"), "r1/scan=5_5_1",
                                PHOSPHO)
    with pytest.raises(ValueError, match=r"L at position 1.*TMTpro \(N-term\)"):
        site_inputs.to_proforma("K.LPEK+304.20715.A", "id", TMTPRO)
    protein_nterm = site_inputs.search_mods(mods(["Acetyl (Protein N-term)"], []))
    assert site_inputs.to_proforma("K.LPEK.A", "id", protein_nterm)[0] == "LPEK", \
        "a fixed protein N-terminal modification is absent from peptides inside the protein"


def test_scan_of_real_andes_spec_ids():
    run = "PDC000749.C3L-07111_5136"
    thermo = f"{run}/controllerType=0 controllerNumber=1 scan=81433"
    assert site_inputs.scan_of(f"{thermo}_81433_1", run) == 81433
    assert site_inputs.scan_of(f"{thermo}_81433_2_1", run) == 81433
    assert site_inputs.scan_of(f"{run}/scan=1_1_1_0", run) == 1
    assert site_inputs.scan_of(f"{run}/scan=1_1_1", run) == 1
    assert site_inputs.scan_of("r/Spectrum 12_12_1_3", "r") == 12, "a title without scan= and without _"
    with pytest.raises(ValueError, match="does not start with its run"):
        site_inputs.scan_of(f"{thermo}_81433_1", "other")
    with pytest.raises(ValueError, match="disagrees"):
        site_inputs.scan_of(f"{run}/scan=7_8_1", run)
    with pytest.raises(ValueError, match="cannot tell"):
        site_inputs.scan_of("r/a_b_5_10_1", "r")


def test_charge_comes_from_the_charge_column(tmp_path):
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER + psm("r1", 10, 3, 0.001, "K.PEPSK.A", "sp|P1|A", row=0))
    assert [p["charge"] for _, p in site_inputs.read_psms(psms)] == [3]
    psms.write_text(HEADER + psm("r1", 10, 0, 0.001, "K.PEPSK.A", "sp|P1|A"))
    with pytest.raises(ValueError, match=r"g.target.psms.txt: line 2: charge '0'"):
        list(site_inputs.read_psms(psms))
    psms.write_text(HEADER.replace("charge\t", "") + "r1/scan=1_1_1\tr1\t1.5\t0.001\t0.001\tK.PEPSK.A\tsp|P1|A\n")
    with pytest.raises(ValueError, match="missing column.*charge"):
        list(site_inputs.read_psms(psms))


def run_script(tmp_path, psms, plan, ptm, residues, runs):
    out = tmp_path / "psm"
    subprocess.run([sys.executable, str(SCRIPT), "--psms", str(psms), "--plan", str(plan), "--ptm", ptm,
                    "--residues", residues, "--runs", *runs, "--out-dir", str(out)], check=True)
    return out


def test_writes_one_table_per_run_with_ptm_psms(tmp_path):
    m = mods(["Carbamidomethyl (C)"], ["Phospho (STY)"])
    plan = plan_file(tmp_path, {"P1.r1": m, "P1.r2": m, "P1.r3": m})
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER
                    + psm("P1.r1", 10, 2, 0.001, "K.PEPS+79.96633K.A", "sp|P1|A", "sp|P2|B")
                    + psm("P1.r1", 11, 3, 0.001, "K.PEPSK.A", "sp|P1|A")
                    + psm("P1.r1", 12, 2, 0.02, "K.PEPS+79.96633K.A", "sp|P1|A")
                    + psm("P1.r2", 7, 2, 0.005, "K.AT+79.96633C+57.02146K.A", "sp|P3|C", row=0)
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
    assert r2[0]["scan"] == [7], "the scan of a multi-row SpecId"


def test_acetyl_k_ignores_n_terminal_and_other_residue_acetyl(tmp_path):
    plan = plan_file(tmp_path, {"r1": mods([], ["Acetyl (Protein N-term)", "Acetyl (K)", "Acetyl (S)"])})
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER
                    + psm("r1", 1, 2, 0.001, "-.M+42.01057ASK.A", "sp|P1|A")
                    + psm("r1", 2, 2, 0.001, "K.PS+42.01057EK.A", "sp|P1|A")
                    + psm("r1", 3, 2, 0.001, "K.PEK+42.01057R.A", "sp|P1|A"))
    out = run_script(tmp_path, psms, plan, "UNIMOD:1", "K", ["r1"])
    rows = pq.read_table(out / "r1.psm.parquet").to_pylist()
    assert [r["peptidoform"] for r in rows] == ["PEK[UNIMOD:1]R"]


def test_run_without_ptm_psms_gets_no_table(tmp_path):
    plan = plan_file(tmp_path, {"r1": mods([], ["Phospho (STY)"])})
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER + psm("r1", 10, 2, 0.001, "K.PEPSK.A", "sp|P1|A"))
    out = run_script(tmp_path, psms, plan, "UNIMOD:21", "STY", ["r1"])
    assert list(out.iterdir()) == []


PILOT_MODS = mods(["Carbamidomethyl (C)", "TMTpro (N-term)"], ["Oxidation (M)", "TMTpro (K)", "GG (K)"])


def test_pilot_gg_peptide_converts_and_is_selected(tmp_path):
    pilot = site_inputs.search_mods(PILOT_MODS)
    assert site_inputs.to_proforma("K.L+304.20715HEEELQELQAQLQEQHVQLDVDVSK+114.04293PDLTAALR.D", "id", pilot)[0] == (
        "[UNIMOD:2016]-LHEEELQELQAQLQEQHVQLDVDVSK[UNIMOD:121]PDLTAALR")
    plan = plan_file(tmp_path, {"PDC1.s1": PILOT_MODS})
    psms = tmp_path / "g.target.psms.txt"
    psms.write_text(HEADER
                    + psm("PDC1.s1", 81433, 4, 0.001, "K.L+304.20715HEEELQELQAQLQEQHVQLDVDVSK+114.04293PDLTAALR.D", "sp|X|Y")
                    + psm("PDC1.s1", 81434, 3, 0.001, "R.L+304.20715SNSTSPTSFVAWGGGAGTTHLNVQWQPSGGVTEPGSSGSPLYSPEK+304.20715R.V",
                          "sp|X|Y"))
    out = run_script(tmp_path, psms, plan, "UNIMOD:121", "K", ["PDC1.s1"])
    rows = pq.read_table(out / "PDC1.s1.psm.parquet").to_pylist()
    assert [(r["scan"], r["charge"]) for r in rows] == [([81433], 4)]


def test_tmt10plex_name_resolves_to_tmt6plex_mass():
    tmt10 = site_inputs.search_mods(mods(["TMT10plex (K)", "TMT10plex (N-term)"], []))
    assert site_inputs.to_proforma("R.A+229.16293PEK+229.16293.L", "id", tmt10)[0] == (
        "[UNIMOD:737]-APEK[UNIMOD:737]")


def test_itraq4plex_labels_split_from_a_phospho_delta():
    itraq = site_inputs.search_mods(mods(["Carbamidomethyl (C)", "iTRAQ4plex (K)", "iTRAQ4plex (N-term)"],
                                         ["Oxidation (M)", "Phospho (STY)"]))
    assert site_inputs.to_proforma("R.A+144.10206PS+79.96633EK+144.10206.L", "id", itraq)[0] == (
        "[UNIMOD:214]-APS[UNIMOD:21]EK[UNIMOD:214]")


TMTPRO_PHOSPHO = mods(["Carbamidomethyl (C)", "TMTpro (K)", "TMTpro (N-term)"], ["Oxidation (M)", "Phospho (STY)"])
COHORT_PEPTIDE = "R.P+304.20715LQLPGAEGPALS+79.96633DGEEGGGEPGAGGGAAGAAGAGR.R"


def run_files(tmp_path, files, plan, ptm, residues, runs, fails=False):
    out = tmp_path / "psm"
    done = subprocess.run([sys.executable, str(SCRIPT), "--psms", *map(str, files), "--plan", str(plan), "--ptm", ptm,
                           "--residues", residues, "--runs", *runs, "--out-dir", str(out)],
                          check=not fails, capture_output=True, text=True)
    return done.stderr if fails else out


def test_two_cohort_files_one_table_per_run(tmp_path):
    plan = plan_file(tmp_path, {"G.g1": TMTPRO_PHOSPHO, "G.g2": TMTPRO_PHOSPHO, "P.p1": TMTPRO_PHOSPHO})
    g = tmp_path / "G.cohort.target.psms.txt"
    g.write_text(HEADER
                 + psm("G.g1", 10, 3, 0.001, COHORT_PEPTIDE, "sp|P1|A")
                 + psm("G.g2", 11, 3, 0.001, COHORT_PEPTIDE, "sp|P1|A"))
    p = tmp_path / "P.cohort.target.psms.txt"
    p.write_text(HEADER
                 + psm("P.p1", 20, 3, 0.02, COHORT_PEPTIDE, "sp|P1|A")
                 + psm("P.p1", 21, 4, 0.005, COHORT_PEPTIDE, "sp|P2|B"))
    out = run_files(tmp_path, [g, p], plan, "UNIMOD:21", "STY", ["G.g1", "P.p1"])
    assert sorted(f.name for f in out.iterdir()) == ["G.g1.psm.parquet", "P.p1.psm.parquet"]
    g1 = pq.read_table(out / "G.g1.psm.parquet").to_pylist()
    assert [(r["scan"], r["feature_id"]) for r in g1] == [([10], 0)]
    assert g1[0]["peptidoform"] == "[UNIMOD:2016]-PLQLPGAEGPALS[UNIMOD:21]DGEEGGGEPGAGGGAAGAAGAGR"
    p1 = pq.read_table(out / "P.p1.psm.parquet").to_pylist()
    assert [(r["scan"], r["feature_id"], r["anchor_protein"]) for r in p1] == [([21], 3, "sp|P2|B")], \
        "feature_id counts the rows of all files, in the order given"


def test_header_only_file_is_fine(tmp_path):
    plan = plan_file(tmp_path, {"G.g1": TMTPRO_PHOSPHO, "P.p1": TMTPRO_PHOSPHO})
    g = tmp_path / "G.cohort.target.psms.txt"
    g.write_text(HEADER)
    p = tmp_path / "P.cohort.target.psms.txt"
    p.write_text(HEADER + psm("P.p1", 21, 4, 0.005, COHORT_PEPTIDE, "sp|P2|B"))
    out = run_files(tmp_path, [g, p], plan, "UNIMOD:21", "STY", ["G.g1", "P.p1"])
    assert [f.name for f in out.iterdir()] == ["P.p1.psm.parquet"]
    assert pq.read_table(out / "P.p1.psm.parquet").column("feature_id").to_pylist() == [0]


def test_repeated_psmid_fails(tmp_path):
    plan = plan_file(tmp_path, {"P.p1": TMTPRO_PHOSPHO})
    g = tmp_path / "G.cohort.target.psms.txt"
    p = tmp_path / "P.cohort.target.psms.txt"
    for f in (g, p):
        f.write_text(HEADER + psm("P.p1", 21, 4, 0.005, COHORT_PEPTIDE, "sp|P2|B"))
    err = run_files(tmp_path, [g, p], plan, "UNIMOD:21", "STY", ["P.p1"], fails=True)
    assert "P.p1/controllerType=0 controllerNumber=1 scan=21_21_1: in" in err
    assert str(g) in err and str(p) in err


def test_repeated_psmids_are_only_checked_across_files():
    """One file is read as is: the PSMId check is between projects' files, so a large pooled file
    does not hold all its PSMIds in memory."""
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        f = Path(d) / "g.target.psms.txt"
        row = psm("P.p1", 21, 4, 0.005, COHORT_PEPTIDE, "sp|P2|B")
        f.write_text(HEADER + row + row)
        assert [i for i, _ in site_inputs.read_all([f])] == [0, 1]
        empty = Path(d) / "h.cohort.target.psms.txt"
        empty.write_text(HEADER)
        assert [i for i, _ in site_inputs.read_all([f, empty])] == [0, 1]


def test_a_label_on_the_n_terminus_or_the_first_residue_reads_as_n_terminal():
    """TMTpro on the N-terminus and TMTpro on a first S have one mass. Neither is the site PTM,
    so the label is read as N-terminal; without a site PTM, or for the site PTM itself, the
    delta stays ambiguous."""
    m = site_inputs.search_mods(mods(["Carbamidomethyl (C)", "TMTpro (K)"],
                                     ["TMTpro (N-term)", "TMTpro (S)", "Phospho (STY)"]))
    proforma, _, sites = site_inputs.to_proforma("K.S+304.20715EPT+79.96633K+304.20715.A", "id", m,
                                                 ptm="UNIMOD:21")
    assert proforma == "[UNIMOD:2016]-SEPT[UNIMOD:21]K[UNIMOD:2016]"
    assert sites == [(4, "T", "UNIMOD:21"), (5, "K", "UNIMOD:2016")]
    with pytest.raises(ValueError, match="ambiguous"):
        site_inputs.to_proforma("K.S+304.20715EPK+304.20715.A", "id", m)
    with pytest.raises(ValueError, match="ambiguous"):
        site_inputs.to_proforma("K.S+304.20715EPK+304.20715.A", "id", m, ptm="UNIMOD:2016")


LSCC_ACETYL = (["Carbamidomethyl (C)", "TMT6plex (K)"],
               ["Oxidation (M)", "TMT6plex (N-term)", "Acetyl (Protein N-term)", "Acetyl (K)"])


def test_a_protein_n_terminal_modification_is_not_read_on_an_internal_peptide():
    """+271.17350 on a first K is TMT6plex on the N-terminus and Acetyl on K, or a protein
    N-terminal Acetyl and TMT6plex on K; after a tryptic cleavage the peptide is not at the
    protein N-terminus, so only the first reading is possible."""
    m = site_inputs.search_mods(mods(*LSCC_ACETYL))
    proforma, _, sites = site_inputs.to_proforma("K.K+271.17350PEPR.A", "id", m, ptm="UNIMOD:1")
    assert proforma == "[UNIMOD:737]-K[UNIMOD:1]PEPR"
    assert sites == [(1, "K", "UNIMOD:1")]


def test_an_ambiguous_site_ptm_at_the_protein_n_terminus_is_its_own_error():
    """At the protein N-terminus both readings stay possible and one of them moves the site
    PTM: the PSM cannot place it, which main() counts and skips."""
    m = site_inputs.search_mods(mods(*LSCC_ACETYL))
    with pytest.raises(site_inputs.AmbiguousDelta):
        site_inputs.to_proforma("-.K+271.17350PEPR.A", "id", m, ptm="UNIMOD:1")
    with pytest.raises(site_inputs.AmbiguousDelta):
        site_inputs.to_proforma("M.K+271.17350PEPR.A", "id", m, ptm="UNIMOD:1")
