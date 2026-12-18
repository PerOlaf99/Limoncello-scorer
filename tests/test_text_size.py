"""View > Text size: one size for the whole window, never below 9 pt, kept
between sessions, and plot text scaled with it."""
import os

import pytest

tk = pytest.importorskip("tkinter")
import tkinter.font as tkfont  # noqa: E402

import textsize  # noqa: E402


@pytest.fixture()
def app(tmp_path, monkeypatch):
    if not os.environ.get("DISPLAY"):
        pytest.skip("no DISPLAY for the GUI test")
    import mark_library
    import sequence_analyzer as sa
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path / "library")
    monkeypatch.setattr(sa.LimoncelloAnalyzerApp, "redraw", lambda self, *a, **k: None)
    try:
        a = sa.LimoncelloAnalyzerApp(initial_folders=[])
    except tk.TclError as e:
        pytest.skip(f"cannot open a window: {e}")
    a.update()
    _APP.append(a)
    yield a
    _APP.clear()
    a.destroy()
    textsize._scale = 1.0


_APP = []


def _size(name):
    return tkfont.nametofont(name, root=_APP[-1]).cget("size")


def test_step_walks_the_sizes_and_stops_at_the_ends():
    assert textsize.step(10, 1) == 11
    assert textsize.step(14, 1) == 16
    assert textsize.step(18, 1) == 18
    assert textsize.step(9, -1) == 9
    assert textsize.step(16, 0) == textsize.DEFAULT
    assert textsize.clamp(4) == textsize.MIN and textsize.clamp("x") == textsize.DEFAULT


def test_default_size_leaves_plot_text_as_it_was(app):
    assert app.text_size.get() == 10
    assert textsize.pt(8) == 8
    for name in ("LimBold", "LimSmall", "LimSmallBold", "LimH1", "TkFixedFont"):
        assert _size(name) >= textsize.MIN


def test_ctrl_keys_change_every_font_and_are_remembered(app):
    import mark_library
    app._text_size_step(1)
    assert app.text_size.get() == 11
    assert _size("TkDefaultFont") == 11 and _size("LimBold") == 11
    assert _size("LimSmall") == 10 and _size("LimH1") == 16
    assert textsize.pt(10) == 11
    assert "Text size 11 pt" in app.status_var.get()
    assert mark_library.load_prefs()["view"]["text_size"] == 11
    app._text_size_step(0)
    assert _size("TkDefaultFont") == 10 and textsize.pt(10) == 10


def test_smallest_size_keeps_the_floor(app, monkeypatch):
    bells = []
    monkeypatch.setattr(app, "bell", lambda: bells.append(1))
    app._apply_text_size(9)
    app._text_size_step(-1)                     # already at the floor: a beep
    assert bells and app.text_size.get() == 9
    for name in ("TkDefaultFont", "LimSmall", "LimSmallBold", "TkTooltipFont"):
        assert _size(name) == 9


def test_treeview_rows_grow_with_the_text(app):
    from tkinter import ttk
    app._apply_text_size(10)
    low = int(ttk.Style(app).lookup("Treeview", "rowheight"))
    app._apply_text_size(16)
    high = int(ttk.Style(app).lookup("Treeview", "rowheight"))
    assert high > low >= 20


def test_view_menu_has_text_size(app):
    view = app._menus["View"]
    labels = [view.entrycget(i, "label") for i in range(view.index("end") + 1)
              if view.type(i) != "separator"]
    assert "Text size" in labels
    assert any(k == "Ctrl+= / Ctrl+- / Ctrl+0" for _l, k in app.SHORTCUTS)


def test_review_plate_grid_grows_only_above_default():
    textsize._scale = 1.0
    assert textsize.well_grid() == (25, 26, 26, 22, 9)
    textsize._scale = 0.9
    assert textsize.well_grid() == (25, 26, 26, 22, 9)
    textsize._scale = 1.6
    assert textsize.well_grid()[0] == 40
    textsize._scale = 1.0
