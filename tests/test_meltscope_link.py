"""Starting MeltScope from Limoncello: finding it, remembering a picked
folder, the per-fragment project path."""
import json
import sys
from pathlib import Path

import pytest

import mark_library
import meltscope_link as M


def _fake_meltscope(root: Path) -> Path:
    d = root / "MeltScope"
    (d / "varmelt" / "gui").mkdir(parents=True)
    (d / "varmelt" / "__init__.py").write_text("")
    (d / "varmelt" / "gui" / "__init__.py").write_text("")
    (d / "varmelt" / "gui" / "__main__.py").write_text(
        "import sys, pathlib\npathlib.Path(sys.argv[0]).parent; "
        "print('started', sys.argv[1:])\n")
    py = d / ".venv" / "bin" / "python"
    py.parent.mkdir(parents=True)
    py.symlink_to(sys.executable)
    return d


@pytest.fixture
def lib(tmp_path, monkeypatch):
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path / "library")
    monkeypatch.setattr(M, "MELT_DIR", tmp_path / "library" / "melt")
    monkeypatch.setattr(M, "DEFAULT_DIRS", ())
    monkeypatch.setattr(M.shutil, "which", lambda name: None)
    return tmp_path


def test_not_found_then_remembered(lib):
    assert M.find() is None
    with pytest.raises(M.MeltScopeNotFound):
        M.launch()
    assert not M.remember(str(lib))          # not a MeltScope folder
    d = _fake_meltscope(lib)
    assert M.remember(str(d))
    prefs = json.loads((lib / "library" / "prefs.json").read_text())
    assert prefs["meltscope"]["src"] == str(d)
    cmd, src = M.find()
    assert cmd[1:] == ["-m", "varmelt.gui"] and src == str(d)


def test_launch_passes_project_and_logs(lib):
    d = _fake_meltscope(lib)
    M.remember(str(d))
    proj = M.project_path("P1F14 rs/1695")
    assert proj.name == "P1F14_rs_1695.varmelt.json"
    p = M.launch(proj)
    assert p.wait(timeout=20) == 0
    assert "started" in M.log_tail() and proj.name in M.log_tail()


def test_default_folder(lib, monkeypatch):
    d = _fake_meltscope(lib)
    monkeypatch.setattr(M, "DEFAULT_DIRS", (str(d),))
    assert M.find()[1] == str(d)
