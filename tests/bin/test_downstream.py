import json
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "downstream.py"


def run_entry(run, group, mods, project="PXD1"):
    args = ["--enzyme", "trypsin", "--fixed-mods", "Carbamidomethyl (C)"]
    if mods is not None:
        args += ["--variable-mods", mods]
    args += ["--index-cache-dir", "index"]
    return {"run": run, "project": project, "file": f"/raw/{run}.raw", "group": group, "args": args}


def downstream(tmp_path, runs, groups):
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"runs": runs, "groups": groups, "units": []}))
    out = tmp_path / "downstream.json"
    subprocess.run([sys.executable, str(SCRIPT), "--plan", str(plan), "--out", str(out)], check=True)
    return json.loads(out.read_text())


def test_phospho_tmt_group(tmp_path):
    runs = [
        run_entry("t1", "tmt", "Oxidation (M), Phospho (STY)"),
        run_entry("t2", "tmt", "Oxidation (M), Phospho (STY)"),
    ]
    got = downstream(tmp_path, runs, [{"name": "tmt", "kind": "tmt"}])
    assert got == {"onsite": [{"group": "tmt", "ptm": "UNIMOD:21", "residues": "STY",
                               "runs": ["t1", "t2"], "label_swap": True}]}


def test_no_site_ptm_no_onsite(tmp_path):
    runs = [
        run_entry("l1", "lfq", "Oxidation (M), Acetyl (Protein N-term)"),
        run_entry("l2", "lfq", None),
    ]
    got = downstream(tmp_path, runs, [{"name": "lfq", "kind": "lfq"}])
    assert got == {"onsite": []}


def test_acetyl_and_gg_in_one_group(tmp_path):
    runs = [
        run_entry("a1", "lfq", "Oxidation (M), Acetyl (K), GlyGly (K)"),
        run_entry("a2", "lfq", "GlyGly (K)"),
    ]
    got = downstream(tmp_path, runs, [{"name": "lfq", "kind": "lfq"}])
    assert got == {"onsite": [
        {"group": "lfq", "ptm": "UNIMOD:1", "residues": "K", "runs": ["a1"], "label_swap": False},
        {"group": "lfq", "ptm": "UNIMOD:121", "residues": "K", "runs": ["a1", "a2"], "label_swap": False},
    ]}


def test_phospho_on_one_residue_and_runs_of_other_groups(tmp_path):
    runs = [
        run_entry("p1", "lfq", "Phospho (Y)"),
        run_entry("p2", "lfq", "Phospho (ST)"),
        run_entry("t1", "tmt", "Oxidation (M)"),
    ]
    groups = [{"name": "lfq", "kind": "lfq"}, {"name": "tmt", "kind": "tmt"}]
    got = downstream(tmp_path, runs, groups)
    assert got == {"onsite": [{"group": "lfq", "ptm": "UNIMOD:21", "residues": "STY",
                               "runs": ["p1", "p2"], "label_swap": False}]}


def test_acetyl_on_other_residue_is_not_a_site(tmp_path):
    runs = [run_entry("a1", "lfq", "Acetyl (S)")]
    got = downstream(tmp_path, runs, [{"name": "lfq", "kind": "lfq"}])
    assert got == {"onsite": []}


def test_gg_name_is_glygly(tmp_path):
    runs = [run_entry("s1", "tmt", "Oxidation (M), TMTpro (K), GG (K)")]
    got = downstream(tmp_path, runs, [{"name": "tmt", "kind": "tmt"}])
    assert got == {"onsite": [{"group": "tmt", "ptm": "UNIMOD:121", "residues": "K",
                               "runs": ["s1"], "label_swap": True}]}


def test_phospho_aliases_and_case(tmp_path):
    runs = [run_entry("p1", "lfq", "Phosphorylation (STY)"), run_entry("p2", "lfq", "phospho (STY), Methyl (K)")]
    got = downstream(tmp_path, runs, [{"name": "lfq", "kind": "lfq"}])
    assert got == {"onsite": [{"group": "lfq", "ptm": "UNIMOD:21", "residues": "STY",
                               "runs": ["p1", "p2"], "label_swap": False}]}
