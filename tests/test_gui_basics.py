"""Everyday-desktop behaviour of the main window: it asks before throwing work
away, has the usual shortcuts, and its toolbars wrap instead of cutting
controls off on a small screen."""
import os

import pytest

tk = pytest.importorskip("tkinter")


@pytest.fixture()
def app(tmp_path, monkeypatch):
    if not os.environ.get("DISPLAY"):
        pytest.skip("no DISPLAY for the GUI test")
    import mark_library
    import sequence_analyzer as sa
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path / "library")
    try:
        a = sa.LimoncelloAnalyzerApp(initial_folders=[])
    except tk.TclError as e:
        pytest.skip(f"cannot open a window: {e}")
    a.update()
    yield a
    a.destroy()


def test_clear_folders_asks_first_and_no_keeps_them(app, tmp_path, monkeypatch):
    run = tmp_path / "Run01"
    run.mkdir()
    app._folder_paths.append(run)
    asked = []
    monkeypatch.setattr(app, "_confirm", lambda *a: asked.append(a) or False)
    app.clear_folders(confirm=True)
    assert asked and app._folder_paths == [run]
    monkeypatch.setattr(app, "_confirm", lambda *a: True)
    app.clear_folders(confirm=True)
    assert app._folder_paths == []


def test_forget_standard_asks_first(app, monkeypatch):
    app._auto_saved_run = "SeedRun"
    monkeypatch.setattr(app, "_confirm", lambda *a: False)
    app.forget_plate_model(confirm=True)
    assert app._auto_saved_run == "SeedRun"
    app.forget_plate_model()                    # from code: no question
    assert app._auto_saved_run == ""


def test_ctrl_z_outside_picking_only_says_so(app, monkeypatch):
    from tkinter import messagebox
    monkeypatch.setattr(messagebox, "showinfo",
                        lambda *a, **k: pytest.fail("Ctrl+Z opened a dialog"))
    assert app._undo_key() == "break"
    assert "Nothing to undo" in app.status_var.get()


def test_menus_list_their_shortcuts(app):
    file_m = app._menus["File"]
    accels = {file_m.entrycget(i, "label"): file_m.entrycget(i, "accelerator")
              for i in range(file_m.index("end") + 1)
              if file_m.type(i) == "command"}
    assert accels["Add data folder…"] == "Ctrl+O"
    assert accels["Exit"] == "Ctrl+Q"
    win = app.show_shortcuts()
    assert len(win.winfo_children()[0].get_children()) == len(app.SHORTCUTS)
    win.destroy()


def test_tour_interval_is_in_seconds_everywhere(app):
    app.cycle_s.set("4.5")
    assert app.cycle_ms.get() == 4500
    app.cycle_ms.set(2000)
    assert app.cycle_s.get() == "2"


@pytest.mark.parametrize("width", [1040, 1366])
def test_toolbars_wrap_and_cut_nothing_off(app, width):
    app.geometry(f"{width}x720")
    for _ in range(4):
        app.update()
    for bar in (app._chan_bar, app.view_bar):
        right = bar.winfo_rootx() + bar.winfo_width()
        for w in bar.winfo_children():
            if w.winfo_class() == "TFrame" or not w.winfo_ismapped():
                continue
            assert w.winfo_rootx() + w.winfo_reqwidth() <= right + 1, w


def test_empty_view_says_what_to_do_next(app):
    assert "Add data folder" in app._empty_view_text()
