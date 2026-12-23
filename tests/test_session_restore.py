"""Data folders come back after a restart or a crash: the session (run
folders, opened runs, hidden files, the well on screen) is saved as it
changes and reopened by restore_session(), which only main() calls."""
import os

import pytest

tk = pytest.importorskip("tkinter")


@pytest.fixture()
def make_app(tmp_path, monkeypatch):
    if not os.environ.get("DISPLAY"):
        pytest.skip("no DISPLAY for the GUI test")
    import mark_library
    import sequence_analyzer as sa
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path / "library")
    monkeypatch.setattr(sa.LimoncelloAnalyzerApp, "redraw", lambda self, *a, **k: None)
    apps = []

    def make(restore=True, folders=None):
        try:
            a = sa.LimoncelloAnalyzerApp(initial_folders=folders or [])
        except tk.TclError as e:
            pytest.skip(f"cannot open a window: {e}")
        a.update()
        if restore:
            a.restore_session()
        apps.append(a)
        return a

    yield make
    for a in apps:
        try:
            a.destroy()
        except tk.TclError:
            pass


def _runs(tmp_path, *names):
    out = []
    for n in names:
        d = tmp_path / "data" / n
        d.mkdir(parents=True)
        for w in ("A01", "A02", "B01"):
            (d / f"{w}.rsd").write_bytes(b"")
        out.append(d)
    return out


def _crash(app):
    """No _on_close: the window just goes, as in a crash."""
    app.destroy()


def test_folders_opened_runs_hidden_and_well_come_back(make_app, tmp_path):
    r1, r2 = _runs(tmp_path, "PLATE_Run01", "PLATE_Run02")
    a = make_app()
    a._add_picked_folders([tmp_path / "data"])
    assert len(a.folders) == 2 and not a.active_runs
    a.active_runs.add(str(r1.resolve()))
    a._after_runs_changed(opened=[r1])
    a.file_list.selection_clear(0, tk.END)
    a.file_list.selection_set(2)
    a.remove_samples()                     # hide B01
    a.file_list.selection_clear(0, tk.END)
    a.file_list.selection_set(1)
    a.on_file_select(None)
    shown = a.selected[0]
    _crash(a)

    b = make_app()
    assert [p.name for p in b.folders] == ["PLATE_Run01", "PLATE_Run02"]
    assert b.active_runs == {str(r1.resolve())}
    assert len(b.files) == 2 and len(b.excluded) == 1
    assert b.selected and b.selected[0] == shown
    assert "Reopened" in b.status_var.get()


def test_missing_folder_is_kept_for_next_start(make_app, tmp_path):
    r1, r2 = _runs(tmp_path, "P_Run01", "P_Run02")
    a = make_app()
    a._add_picked_folders([r1, r2])
    a.active_runs.add(str(r2.resolve()))
    a._after_runs_changed()
    _crash(a)

    hidden = tmp_path / "unmounted"
    r2.rename(hidden)                      # the disk is not mounted
    b = make_app()
    assert [p.name for p in b.folders] == ["P_Run01"]
    assert "not found" in b.status_var.get() and "P_Run02" in b.status_var.get()
    b.refresh_file_list()                  # any change saves the session again
    _crash(b)

    hidden.rename(r2)                      # mounted again
    c = make_app()
    assert [p.name for p in c.folders] == ["P_Run01", "P_Run02"]
    assert c.active_runs == {str(r2.resolve())}


def test_clear_folders_and_the_switch(make_app, tmp_path):
    (r1,) = _runs(tmp_path, "Q_Run01")
    a = make_app()
    a._add_picked_folders([r1])
    a.clear_folders()
    _crash(a)
    assert not make_app().folders          # cleared stays cleared

    b = make_app()
    b._add_picked_folders([r1])
    b.reopen_folders.set(False)
    b._reopen_changed()
    _crash(b)
    assert not make_app().folders          # switched off: start empty


def test_no_restore_without_main_or_with_folders_given(make_app, tmp_path):
    r1, r2 = _runs(tmp_path, "S_Run01", "S_Run02")
    a = make_app()
    a._add_picked_folders([r1])
    _crash(a)
    # a script or test that never calls restore_session sees nothing and
    # does not overwrite the saved session
    t = make_app(restore=False)
    assert not t.folders
    t._add_picked_folders([r2])
    _crash(t)
    # folders named on the command line win over the saved session
    c = make_app(folders=[r2])
    assert [p.name for p in c.folders] == ["S_Run02"]
    _crash(c)
    d = make_app()
    assert [p.name for p in d.folders] == ["S_Run02"]
