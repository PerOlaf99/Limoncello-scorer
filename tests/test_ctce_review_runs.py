"""The CTCE review opens a run folder, or every run folder inside a chosen folder."""
import ctce_review as CR


def test_a_folder_of_runs_opens_every_run(tmp_path):
    for name in ("B_run", "A_run"):
        (tmp_path / name).mkdir()
        (tmp_path / name / "A01.rsd").write_bytes(b"")
    (tmp_path / "notes").mkdir()                              # no wells: not a run
    assert [p.name for p in CR.run_folders(tmp_path)] == ["A_run", "B_run"]
    assert CR.run_folders(tmp_path / "A_run") == [tmp_path / "A_run"]
    assert CR.run_folders(tmp_path / "notes") == []
    assert CR.run_folders(tmp_path / "missing") == []
