import json
import subprocess
import sys
from pathlib import Path

import yaml

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "cohort_config.py"


def run(tmp_path, *args):
    out = tmp_path / "cohort.yaml"
    subprocess.run(
        [sys.executable, str(SCRIPT), "--root-folder", "/data/raw", "--database", "/db/h.fasta",
         "--name", "demo", "--index-cache-dir", "/cache/index", "--out", str(out), *args],
        check=True,
    )
    return yaml.safe_load(out.read_text())


def test_single_sdrf_is_cohort_of_one(tmp_path):
    sdrf = tmp_path / "PXD000001.sdrf.tsv"
    sdrf.write_text("source name\n")
    cfg = run(tmp_path, "--input", str(sdrf))
    assert cfg["io"] == {"database": "/db/h.fasta"}
    c = cfg["cohort"]
    assert c["sdrfs"] == [{"project": "PXD000001", "sdrf": str(sdrf)}]
    assert c["name"] == "demo"
    assert c["data_dir"] == "/data/raw"
    assert c["output_dir"] == "."
    assert c["run_name"] == "{project}.{stem}"
    assert c["index_cache_dir"] == "/cache/index"
    assert "overrides" not in c and "exclude" not in c


def test_tsv_lists_projects(tmp_path):
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "b.sdrf.tsv").write_text("x\n")
    tsv = tmp_path / "cohort.tsv"
    tsv.write_text("project\tsdrf\nPXD1\t/abs/a.sdrf.tsv\nPXD2\tsub/b.sdrf.tsv\n")
    cfg = run(tmp_path, "--input", str(tsv))
    assert cfg["cohort"]["sdrfs"] == [
        {"project": "PXD1", "sdrf": "/abs/a.sdrf.tsv"},
        {"project": "PXD2", "sdrf": str(tmp_path / "sub" / "b.sdrf.tsv")},
    ]


def test_tsv_without_header(tmp_path):
    tsv = tmp_path / "list.tsv"
    tsv.write_text("PXD1\t/abs/a.sdrf.tsv\n")
    cfg = run(tmp_path, "--input", str(tsv))
    assert cfg["cohort"]["sdrfs"] == [{"project": "PXD1", "sdrf": "/abs/a.sdrf.tsv"}]


def test_andes_config_merged_params_win(tmp_path):
    sdrf = tmp_path / "PXD000001.sdrf.tsv"
    sdrf.write_text("x\n")
    user = tmp_path / "andes.yaml"
    user.write_text(yaml.safe_dump({
        "io": {"database": "/other.fasta", "threads": 4},
        "search": {"enzyme": "trypsin"},
        "rescoring": {"fdr": 0.01},
        "cohort": {
            "data_dir": "/elsewhere",
            "sdrfs": [{"project": "X", "sdrf": "/x"}],
            "exclude": ["PXD000001.run7"],
            "overrides": {"PXD000001": {"search": {"enzyme": "lysc"}}},
        },
    }))
    cfg = run(tmp_path, "--input", str(sdrf), "--andes-config", str(user))
    assert cfg["io"] == {"database": "/db/h.fasta", "threads": 4}
    assert cfg["search"] == {"enzyme": "trypsin"}
    assert cfg["rescoring"] == {"fdr": 0.01}
    c = cfg["cohort"]
    assert c["data_dir"] == "/data/raw"
    assert c["sdrfs"] == [{"project": "PXD000001", "sdrf": str(sdrf)}]
    assert c["exclude"] == ["PXD000001.run7"]
    assert c["overrides"] == {"PXD000001": {"search": {"enzyme": "lysc"}}}


def test_andes_config_must_be_a_mapping(tmp_path):
    import pytest

    sdrf = tmp_path / "PXD000001.sdrf.tsv"
    sdrf.write_text("x\n")
    for body in ("- a\n- b\n", ""):
        bad = tmp_path / "bad.yaml"
        bad.write_text(body)
        with pytest.raises(subprocess.CalledProcessError) as err:
            subprocess.run(
                [sys.executable, str(SCRIPT), "--input", str(sdrf), "--root-folder", "/r",
                 "--database", "/d", "--name", "n", "--index-cache-dir", "/c",
                 "--andes-config", str(bad), "--out", str(tmp_path / "o.yaml")],
                check=True, capture_output=True,
            )
        assert b"must be a YAML mapping" in err.value.stderr
        assert b"Traceback" not in err.value.stderr


def test_sdrf_dir_names_the_staged_copies(tmp_path, monkeypatch):
    (tmp_path / "sub").mkdir()
    tsv = tmp_path / "cohort.tsv"
    tsv.write_text("project\tsdrf\nPXD1\t/abs/a.sdrf.tsv\nPXD2\tsub/b.sdrf.tsv\n")
    task = tmp_path / "task"
    (task / "sdrf").mkdir(parents=True)
    for p in ("PXD1", "PXD2"):
        (task / "sdrf" / f"{p}.sdrf.tsv").write_text("source name\n")
    monkeypatch.chdir(task)
    cfg = run(tmp_path, "--input", str(tsv), "--sdrf-dir", "sdrf")
    assert cfg["cohort"]["sdrfs"] == [
        {"project": "PXD1", "sdrf": "sdrf/PXD1.sdrf.tsv"},
        {"project": "PXD2", "sdrf": "sdrf/PXD2.sdrf.tsv"},
    ]


def test_sdrf_dir_without_a_project_fails(tmp_path, monkeypatch):
    import pytest

    sdrf = tmp_path / "PXD000001.sdrf.tsv"
    sdrf.write_text("source name\n")
    task = tmp_path / "task"
    (task / "sdrf").mkdir(parents=True)
    monkeypatch.chdir(task)
    with pytest.raises(subprocess.CalledProcessError) as err:
        subprocess.run(
            [sys.executable, str(SCRIPT), "--input", str(sdrf), "--root-folder", "/r",
             "--database", "/d", "--name", "n", "--index-cache-dir", "/c",
             "--sdrf-dir", "sdrf", "--out", str(tmp_path / "o.yaml")],
            check=True, capture_output=True,
        )
    assert b"PXD000001" in err.value.stderr and b"not staged" in err.value.stderr


def sdrf_file(tmp_path):
    sdrf = tmp_path / "PXD000001.sdrf.tsv"
    sdrf.write_text("source name\n")
    return sdrf


def test_cohort_fdr_params_reach_the_config(tmp_path):
    cfg = run(tmp_path, "--input", str(sdrf_file(tmp_path)), "--cohort-fdr", "dataset", "--cohort-candidate-fdr", "0.04")
    assert cfg["cohort"]["fdr"] == "dataset"
    assert cfg["cohort"]["candidate_fdr"] == 0.04


def test_unset_fdr_params_write_nothing(tmp_path):
    cfg = run(tmp_path, "--input", str(sdrf_file(tmp_path)))
    assert "fdr" not in cfg["cohort"] and "candidate_fdr" not in cfg["cohort"]


def test_param_beats_andes_config(tmp_path):
    andes = tmp_path / "andes.yaml"
    andes.write_text("cohort:\n  fdr: pooled\n  candidate_fdr: 0.05\n")
    cfg = run(tmp_path, "--input", str(sdrf_file(tmp_path)), "--andes-config", str(andes), "--cohort-fdr", "dataset")
    assert cfg["cohort"]["fdr"] == "dataset"
    assert cfg["cohort"]["candidate_fdr"] == 0.05


def test_schema_constrains_the_fdr_params():
    schema = json.loads((SCRIPT.parents[1] / "nextflow_schema.json").read_text())
    props = {k: v for d in schema["$defs"].values() for k, v in d.get("properties", {}).items()}
    assert props["cohort_fdr"]["enum"] == ["pooled", "dataset"]
    assert props["cohort_candidate_fdr"]["type"] == "number"
    assert props["cohort_candidate_fdr"]["exclusiveMinimum"] == 0
    assert props["cohort_candidate_fdr"]["maximum"] == 1
