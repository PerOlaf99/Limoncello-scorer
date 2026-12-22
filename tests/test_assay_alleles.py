"""Assay alleles: the bases of Homo1/Homo2 per assay, the genotype in bases,
and MeltScope's prediction read through its JSON answer."""
import json
import sys
from pathlib import Path

import pytest

import assay_alleles as AA
import mark_library
import meltscope_link as M


@pytest.fixture
def lib(tmp_path, monkeypatch):
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path / "library")
    return tmp_path


def test_assay_from_run_name_and_override(lib):
    assert AA.assay_of("OY_rs1695_T3_160910Run02") == "rs1695"
    assert AA.assay_of("/x/OY_RS1695_T1Run01") == "rs1695"
    assert AA.assay_of("110214_P2F6_96tumorsRun01") == ""
    AA.set_run_assay(["110214_P2F6_96tumorsRun01"], "KRAS-ex1")
    assert AA.assay_of("110214_P2F6_96tumorsRun01") == "KRAS-ex1"
    AA.set_run_assay(["110214_P2F6_96tumorsRun01"], "")
    assert AA.assay_of("110214_P2F6_96tumorsRun01") == ""


def test_genotype_in_bases(lib):
    run = "OY_rs1695_T3_160910Run02"
    assert AA.in_bases("1/2", run) == ""                  # nothing set yet
    AA.set_alleles("rs1695", "g", "a")
    assert AA.alleles_of(run) == {"1": "G", "2": "A"}
    assert AA.in_bases("1/2", run) == "G/A"
    assert AA.in_bases("1", run) == "G/G"
    assert AA.in_bases("2", run) == "A/A"
    assert AA.in_bases("2/4", run) == "A/4"
    assert AA.in_bases("", run) == ""
    with pytest.raises(ValueError):
        AA.set_alleles("rs1695", "G", "G")
    with pytest.raises(ValueError):
        AA.set_alleles("rs1695", "G", "X")
    AA.set_alleles("rs1695", "", "")
    assert AA.alleles_of(run) == {}


ANSWER = {"species": [
    {"name": "Homo1", "kind": "homo", "label": "G/G", "allele": "G"},
    {"name": "Homo2", "kind": "homo", "label": "A/A", "allele": "A"},
    {"name": "Hetero1", "kind": "hetero", "label": "G·T"},
    {"name": "Hetero2", "kind": "hetero", "label": "A·C"}],
    "pattern_empirical": [0, 0.27, 0.82, 1], "warnings": ["test warning"]}


def test_predict_through_meltscope_json(lib, monkeypatch):
    d = lib / "MeltScope"
    (d / "varmelt" / "gui").mkdir(parents=True)
    (d / "varmelt" / "__init__.py").write_text("")
    (d / "varmelt" / "gui" / "__main__.py").write_text("")
    (d / "varmelt" / "peaks.py").write_text(
        "import json, sys\nassert '--json' in sys.argv and '--rsid' in sys.argv\n"
        f"print(json.dumps({json.dumps(ANSWER)!s}))\n")
    py = d / ".venv" / "bin" / "python"
    py.parent.mkdir(parents=True)
    py.symlink_to(sys.executable)
    monkeypatch.setattr(M, "DEFAULT_DIRS", ())
    monkeypatch.setattr(M.shutil, "which", lambda n: None)
    assert M.remember(str(d))
    r = AA.from_prediction(AA.predict("rs1695", "ACCCCAGGGCTCTATGGGAA", "TGAGGGCACAAGAAGCCCCT"))
    assert r["1"] == "G" and r["2"] == "A"
    assert r["het"] == ["G·T", "A·C"] and r["order"] == ["G/G", "A/A", "G·T", "A·C"]
    assert r["warnings"] == ["test warning"]
    (d / "varmelt" / "peaks.py").write_text("import sys\nsys.exit('rs not found')\n")
    with pytest.raises(AA.PredictError, match="rs not found"):
        AA.predict("rs0", "A", "C")


def test_layout_note():
    import snp_genotyping as S
    for ok in [(97, 148, 50), (66, 182, 113), (94, 210, 89), (70, 183, 98), (90, 200, 0)]:
        assert S.layout_note(ok) == ""
    assert "check the standard" in S.layout_note((30, 300, 10))
