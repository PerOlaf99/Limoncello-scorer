"""Zoom back / forward and the right-click graph menu (GUI step 3).

Built on the bundled M13 traces; the window tests skip without a display."""
import os
import shutil
from pathlib import Path
from types import SimpleNamespace

import pytest

import sequence_analyzer as sa

tk = pytest.importorskip("tkinter")

M13 = Path(__file__).resolve().parents[1] / "example_data" / "M13"
WELLS = ("A01", "A02", "A03")
RUN = "PLATE_Z_Run01"


@pytest.fixture()
def app(tmp_path, monkeypatch):
    if not os.environ.get("DISPLAY"):
        pytest.skip("no DISPLAY for the GUI test")
    if not all((M13 / f"{w}.rsd").exists() for w in WELLS):
        pytest.skip("example M13 traces not present")
    import mark_library
    from tkinter import messagebox
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path / "library")
    for name in ("showinfo", "showwarning", "showerror"):
        monkeypatch.setattr(messagebox, name, lambda *a, **k: "ok")
    root = tmp_path / "data"
    (root / RUN).mkdir(parents=True)
    for w in WELLS:
        shutil.copy(M13 / f"{w}.rsd", root / RUN / f"{w}.rsd")
    try:
        a = sa.LimoncelloAnalyzerApp(initial_folders=[root])
    except tk.TclError as e:
        pytest.skip(f"cannot open a window: {e}")
    a.geometry("1400x900+0+0")
    a.update()
    if not a.files:
        a.folder_list.selection_set(0)
        a.open_selected_runs()
    a.update()
    a.n_graphs.set(2)
    a.file_list.selection_clear(0, tk.END)
    a.file_list.selection_set(0)
    a.file_list.selection_set(1)
    a.on_file_select()
    a.update()
    if not a._plot_axes or a._full_xlim is None:
        a.destroy()
        pytest.skip("no traces drawn")
    yield a
    a.destroy()


def _window(app):
    lo, hi = app._ref_window()
    return round(lo), round(hi)


def _at_graph(app, i=0, button=3, fx=0.5, fy=0.5):
    """A mouse event at (fx, fy) of graph *i*, in display pixels."""
    app.canvas.draw()
    bb = app._plot_axes[i].get_window_extent()
    return SimpleNamespace(x=bb.x0 + fx * bb.width, y=bb.y0 + fy * bb.height,
                           button=button, guiEvent=None, dblclick=False,
                           key=None, inaxes=app._plot_axes[i])


def test_back_and_forward_step_through_the_views(app):
    full = _window(app)
    x0, x1 = app._full_xlim
    a, b = x0 + 0.2 * (x1 - x0), x0 + 0.6 * (x1 - x0)
    app._zoom_to_scans(a, b)
    first = _window(app)
    assert first != full
    app._zoom_to_scans(a + 100, a + 300)
    second = _window(app)
    app.zoom_back()
    assert _window(app) == first
    app.zoom_back()
    assert _window(app) == full
    app.zoom_back()                                    # nothing further back
    assert _window(app) == full and "No earlier view" in app.status_var.get()
    app.zoom_forward()
    app.zoom_forward()
    assert _window(app) == second
    # a new zoom after going back drops the forward steps
    app.zoom_back()
    app._reset_zoom()
    app.zoom_forward()
    assert "No later view" in app.status_var.get()


def test_a_burst_of_wheel_steps_is_one_step_back(app):
    full = _window(app)
    for _ in range(5):
        app._wheel_zoom("x", 1)
    assert _window(app) != full
    app.zoom_back()
    assert _window(app) == full
    assert app._zoom_back == []


def test_the_view_comes_back_after_a_redraw(app):
    x0, x1 = app._full_xlim
    app._zoom_to_scans(x0 + 0.3 * (x1 - x0), x0 + 0.5 * (x1 - x0))
    app._reset_zoom()
    app.redraw()
    app.update()
    app.zoom_back()
    lo, hi = app._ref_window()
    assert abs(lo - (x0 + 0.3 * (x1 - x0))) < 2 and abs(hi - (x0 + 0.5 * (x1 - x0))) < 2


def test_backspace_goes_back_but_not_while_typing(app):
    x0, x1 = app._full_xlim
    app._zoom_to_scans(x0 + 0.2 * (x1 - x0), x0 + 0.4 * (x1 - x0))
    zoomed = _window(app)
    app.well_entry.focus_force()
    app.update()
    assert app._zoom_key(None, back=True) is None      # Backspace edits the box
    assert _window(app) == zoomed
    app.file_list.focus_force()
    app.update()
    app._zoom_key(None, back=True)
    assert _window(app) != zoomed


def test_mouse_back_and_forward_buttons(app):
    full = _window(app)
    x0, x1 = app._full_xlim
    app._zoom_to_scans(x0 + 0.2 * (x1 - x0), x0 + 0.4 * (x1 - x0))
    zoomed = _window(app)
    app._on_plot_press(_at_graph(app, button=8))
    assert _window(app) == full
    app._on_plot_press(_at_graph(app, button=9))
    assert _window(app) == zoomed


def test_right_click_opens_the_menu_and_no_longer_resets(app, monkeypatch):
    x0, x1 = app._full_xlim
    app._zoom_to_scans(x0 + 0.2 * (x1 - x0), x0 + 0.4 * (x1 - x0))
    zoomed = _window(app)
    posted = []
    monkeypatch.setattr(tk.Menu, "tk_popup", lambda self, x, y, *a: posted.append((x, y)))
    app._on_plot_press(_at_graph(app))
    assert posted and _window(app) == zoomed
    labels = [app._plot_menu.entrycget(i, "label")
              for i in range(app._plot_menu.index("end") + 1)
              if app._plot_menu.type(i) == "command"]
    assert "Zoom back" in labels and "Reset view" in labels
    assert labels[0].startswith(f"{RUN}/A01 · scan ")


def test_menu_items_copy_zoom_in_and_reset(app):
    items = [it for it in app._plot_menu_items(_at_graph(app, fx=0.5)) if it]
    by = {label: cmd for label, cmd, _acc in items}
    assert by["Zoom back"] is None and by["Reset view"] is None   # nothing to undo yet
    width = app._ref_window()[1] - app._ref_window()[0]
    by["Zoom in here"]()
    lo, hi = app._ref_window()
    assert hi - lo < 0.3 * width
    by = {it[0]: it[1] for it in app._plot_menu_items(_at_graph(app)) if it}
    assert by["Zoom back"] is not None and by["Reset view"] is not None
    by["Copy scan and height"]()
    text = app.clipboard_get()
    assert text.startswith(f"{RUN}/A01\t") and len(text.split("\t")) == 3


def test_menu_offers_pick_and_remove_while_picking(app, monkeypatch):
    app.enter_genotyping_picking()
    app.update()
    calls = []
    monkeypatch.setattr(app, "_gen_pick_at",
                        lambda i, x, y, remove=False: calls.append((i, remove)))
    by = {it[0]: it[1] for it in app._plot_menu_items(_at_graph(app)) if it}
    by["Pick the peak here"]()
    by["Remove the pick here"]()
    assert calls == [(0, False), (0, True)]
    app.exit_genotyping_picking()
    by = {it[0]: it[1] for it in app._plot_menu_items(_at_graph(app)) if it}
    assert "Pick the peak here" not in by


def test_menu_resets_an_aligned_graph(app):
    key = app._axes_keys[0]
    app._set_alignment(key, (1.0, 25.0))
    by = {it[0]: it[1] for it in app._plot_menu_items(_at_graph(app)) if it}
    label = next(k for k in by if k.startswith("Reset this graph's alignment"))
    assert "+25" in label
    by[label]()
    assert key not in app._align
