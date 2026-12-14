"""Things that used to work only half or say one thing and do another:
Space / Home while typing, Esc in every dialog, Show hidden wells, the Wrap
rows tick, the sized-peaks table, calls from hand-picked peaks, the QC
report, Library contents, the About check and the dye-overlap crosstalk.
Built on the bundled M13 traces; the window tests skip without a display."""
import os
import shutil
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import sequence_analyzer as sa
import spectral

M13 = Path(__file__).resolve().parents[1] / "example_data" / "M13"
WELLS = ("A01", "A02", "A03")
RUN = "PLATE_Z_Run01"


def test_leftover_crosstalk_is_lower_after_a_good_correction():
    rng = np.random.default_rng(1)
    true = np.eye(4)
    for d in range(3):
        true[d + 1, d] = 0.4              # each dye bleeds 40 % into the next channel
    m = spectral.SpectralMatrix(name="t", m=true)
    x = np.arange(3000)
    wells = {}
    for w in range(6):
        pure = np.zeros((3000, 4))
        for k, c in enumerate(range(4)):
            pure[:, c] += 2000 * np.exp(-0.5 * ((x - 400 - 600 * k - 30 * w) / 5) ** 2)
        wells[f"W{w}"] = pure @ true.T + rng.normal(0, 2, (3000, 4))
    before = spectral.leftover_crosstalk(wells, None)
    assert before and before[0] > 0.2
    after = spectral.leftover_crosstalk(wells, m)
    assert after[0] < 0.1 < before[0]


tk = pytest.importorskip("tkinter")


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
    yield a
    a.destroy()


def test_space_toggles_the_tour_but_not_while_typing(app, monkeypatch):
    seen = []
    monkeypatch.setattr(app, "toggle_tour", lambda: seen.append(1))
    app.file_list.focus_force()
    app.update()
    app._space_key()
    assert seen == [1]
    app.well_entry.focus_force()
    app.update()
    assert app._space_key() is None and seen == [1]
    reset = []
    monkeypatch.setattr(app, "_reset_zoom", lambda: reset.append(1))
    app.event_generate("<Home>")
    app.update()
    assert reset == []                           # Home moves the caret instead


def test_esc_and_ctrl_w_close_a_dialog_and_settings_only_hides(app):
    app.show_shortcuts()
    app.update()
    win = [w for w in app.winfo_children()
           if isinstance(w, tk.Toplevel) and w.title() == "Keyboard shortcuts"][-1]
    ev = SimpleNamespace(widget=win, keysym="Escape")
    assert app._dialog_close_key(ev) == "break"
    app.update()
    assert not win.winfo_exists()
    app.open_settings()
    app.update()
    # through the handler, as above: a synthetic key press only arrives when a
    # window manager has given the dialog focus (not under a bare xvfb)
    ev = SimpleNamespace(widget=app.settings_win, keysym="w")
    assert app._dialog_close_key(ev) == "break"
    app.update()
    assert app.settings_win.winfo_exists() and app.settings_win.state() == "withdrawn"
    app.open_settings()                                   # and it opens again
    app.update()
    assert app.settings_win.state() == "normal"
    app.settings_win.withdraw()
    assert app._dialog_close_key(SimpleNamespace(widget=app.file_list, keysym="Escape")) is None


def test_hidden_wells_come_back(app):
    n = len(app.files)
    app.file_list.selection_set(0)
    app.remove_samples()
    assert len(app.files) == n - 1 and "1 hidden" in app.samples_label.cget("text")
    assert str(app._show_hidden_btn.cget("state")) == "normal"
    app.show_hidden_samples()
    assert len(app.files) == n and str(app._show_hidden_btn.cget("state")) == "disabled"


def test_wrap_rows_menu_uses_the_real_setting(app):
    app.wrap_rows.set(3)
    for w in app.winfo_children():
        if not isinstance(w, tk.Menu):
            continue
        for i in range((w.index("end") or -1) + 1):
            try:
                if w.type(i) == "radiobutton" and w.entrycget(i, "label") == "3 rows":
                    assert str(w.entrycget(i, "variable")) == str(app.wrap_rows)
                    return
            except tk.TclError:
                pass
    pytest.fail("no Wrap rows menu found")


def _sizing_result(path):
    lad = SimpleNamespace(name="GS500")
    return SimpleNamespace(
        well="A01", file="A01.rsd", path=str(path), ladder=lad, matrix="",
        warnings=["ladder band 250 missing"],
        standards=[{"well": "A01", "scan": 900, "length_bp": 100.0}],
        rows=[{"well": "A01", "channel": 2, "dye": "FAM", "scan": 1500, "length_bp": 210.5,
               "height": 800.0, "area": 9000.0, "snr": 80.0, "quality": 90, "flags": "",
               "ladder_ok": True},
              {"well": "A01", "channel": 2, "dye": "FAM", "scan": 1800, "length_bp": 260.1,
               "height": 60.0, "area": 500.0, "snr": 5.0, "quality": 20, "flags": "weak",
               "ladder_ok": True}])


def test_sized_peaks_table_lists_peaks_warnings_and_filters(app, monkeypatch):
    app._last_sizing = [_sizing_result(app.files[0])]
    win = app.show_sizing_table()
    tree = win._tree
    assert len(tree.get_children()) == 2
    win._good.set(True)
    win._fill()
    assert len(tree.get_children()) == 1
    win._bands.set(True)
    win._fill()
    kinds = [tree.set(i, "kind") for i in tree.get_children()]
    assert kinds.count("standard") == 1
    shown = []
    monkeypatch.setattr(app, "_show_wells", lambda p: shown.append(p))
    tree.selection_set(tree.get_children()[-1])
    win._show()
    assert shown and shown[0][0].name == app.files[0].name
    win.destroy()


def test_picked_peaks_are_saved_with_their_call_and_as_a_report(app, tmp_path, monkeypatch):
    from tkinter import filedialog

    def row(scan, area):
        return {"file": "A01.rsd", "well": "A01", "scan": scan, "channel": 2, "base": "G",
                "kind": "main", "area_Vscan": area, "height_V": 1.0, "duplex": "",
                "length_bp": 300, "fraction": ""}

    class Pk:
        path = Path("A01.rsd")
        records = [1, 2]

        def export_rows(self):
            return [row(1000, 100.0), row(1003, 95.0)]
    app._gen_pickers = {"a": Pk()}
    app.area_mode = False
    out = tmp_path / "peaks.csv"
    monkeypatch.setattr(filedialog, "asksaveasfilename", lambda **k: str(out))
    app._gen_save()
    text = out.read_text(encoding="utf-8-sig")
    assert "call" in text.splitlines()[0] and "het" in text
    rep = tmp_path / "peaks.html"
    monkeypatch.setattr(filedialog, "asksaveasfilename", lambda **k: str(rep))
    app._gen_save()
    assert "A01" in rep.read_text(encoding="utf-8") and "het" in rep.read_text(encoding="utf-8")


def test_qc_report_writes_html(app, tmp_path, monkeypatch):
    import scorer
    import webbrowser
    from tkinter import filedialog
    monkeypatch.setattr(scorer, "well_qc", lambda doc, settings=None: {
        "well": doc.well, "length": 500, "q_mean": 30.0, "pass": True})
    monkeypatch.setattr(webbrowser, "open", lambda *a, **k: True)
    out = tmp_path / "qc.html"
    monkeypatch.setattr(filedialog, "asksaveasfilename", lambda **k: str(out))
    app.selected = list(app.files[:2])
    app.qc_report()
    assert out.exists() and "2 well(s) pass" in app.status_var.get()


def test_about_lists_the_installed_parts(app):
    assert "environment check" in app._environment_text().lower()


def test_new_items_are_in_the_menus(app):
    labels = set()
    for w in app.winfo_children():
        if isinstance(w, tk.Menu):
            for i in range((w.index("end") or -1) + 1):
                try:
                    labels.add(w.entrycget(i, "label"))
                except tk.TclError:
                    pass
    for item in ("Library contents…", "QC report of selected wells…", "Sized peaks table…",
                 "Base-call settings…".join(["⚙ ", ""]), "Show marked standard wells…",
                 "Semi-automatic standard…"):
        assert item in labels, item


def test_smooth_display_methods_keep_shape_and_cut_noise():
    from analyzer_core import SMOOTH_METHODS, smooth_display
    rng = np.random.default_rng(3)
    x = np.arange(2000)
    clean = 1000 * np.exp(-0.5 * ((x - 1000) / 6) ** 2)
    noisy = np.column_stack([clean + rng.normal(0, 30, x.size)] * 2)
    for name in SMOOTH_METHODS:
        out = smooth_display(noisy, name, 7)
        assert out.shape == noisy.shape, name
        assert np.std(out[:800, 0] - clean[:800]) < np.std(noisy[:800, 0] - clean[:800]), name
        assert abs(int(np.argmax(out[:, 0])) - 1000) <= 3, name
    sg = smooth_display(noisy, "Savitzky-Golay", 7)[:, 0].max()
    ma = smooth_display(noisy, "Moving average", 21)[:, 0].max()
    assert sg > ma                        # Savitzky-Golay keeps the peak height
    assert smooth_display(np.zeros((2, 4)), "Median", 7).shape == (2, 4)


def test_smooth_tick_and_menu_change_the_shown_trace(app):
    from analyzer_core import display_trace
    path = app.files[0]
    app.file_list.selection_clear(0, tk.END)
    app.file_list.selection_set(0)
    app.on_file_select()
    app.update()
    doc = app._ensure_doc(path)
    plain = display_trace(doc, app._settings_from_ui())
    app.smooth_on.set(True)
    app._smooth_changed()
    smoothed = display_trace(doc, app._settings_from_ui())
    assert smoothed.shape == plain.shape and not np.allclose(smoothed, plain)
    assert "Smoothing on" in app.status_var.get()
    app.smooth_on.set(False)
    app.smooth_method.set("Median")
    app._smooth_changed(turn_on=True)               # picking a method turns it on
    assert app.smooth_on.get()
    y, label = app._drag_trace(doc)
    assert "Median" in label and not np.allclose(y, np.asarray(doc.acgt, float))
    import mark_library
    view = mark_library.load_prefs()["view"]
    assert view["smooth"] is True and view["smooth_method"] == "Median"


def test_colors_box_shows_the_whole_name_and_ch5_stays_after_ch4(app, monkeypatch):
    import analyzer_core
    cb = app.theme_cb
    longest = max(sa.TRACE_THEMES, key=len)
    font = cb.tk.call("ttk::style", "lookup", "TCombobox", "-font") or "TkDefaultFont"
    assert cb.winfo_reqwidth() > cb.tk.call("font", "measure", font, longest)
    app._ensure_doc(app.files[0])                   # the count is taken from loaded files
    monkeypatch.setattr(analyzer_core, "n_channels", lambda doc: 5)
    monkeypatch.setattr(analyzer_core, "channel_dye", lambda doc, ci: "LIZ")
    for geo in ("1400x900", "1000x700"):
        app.geometry(geo + "+0+0")
        app._sync_extra_channel_buttons()
        for _ in range(4):
            app.update()
        ch4, ch5 = app._chan_cbs[3], app._extra_cbs[0]
        assert ch5.winfo_ismapped()
        assert (ch5.winfo_rooty(), ch5.winfo_rootx()) > (ch4.winfo_rooty(), ch4.winfo_rootx())
        assert cb.winfo_ismapped()
        bar = app._chan_bar
        assert cb.winfo_rootx() + cb.winfo_width() <= bar.winfo_rootx() + bar.winfo_width()
    monkeypatch.setattr(analyzer_core, "n_channels", lambda doc: 4)
    app._sync_extra_channel_buttons()
    app.update()
    assert not app._extra_cbs[0].winfo_ismapped()


def _fake_zenity(tmp_path, monkeypatch, body):
    """A stand-in zenity on PATH running *body* (a shell script)."""
    bindir = tmp_path / "bin"
    bindir.mkdir(exist_ok=True)
    z = bindir / "zenity"
    z.write_text("#!/bin/sh\n" + body)
    z.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    return z


def _pump(app, until, secs=5.0):
    import time
    end = time.time() + secs
    while time.time() < end and not until():
        app.update()
        time.sleep(0.02)


def test_add_folder_keeps_the_window_alive_and_adds_the_pick(app, tmp_path, monkeypatch):
    run = tmp_path / "more" / "PLATE_Y_Run02"
    run.mkdir(parents=True)
    shutil.copy(M13 / "A01.rsd", run / "A01.rsd")
    _fake_zenity(tmp_path, monkeypatch, f"sleep 0.5\necho '{run}'\n")
    before = len(app._folder_paths)
    app.add_folder()                       # returns at once: the window is not frozen
    assert app._folder_picker is not None
    assert "folder window" in app.status_var.get()
    app.add_folder()                       # a second Ctrl+O opens no second picker
    assert "already open" in app.status_var.get()
    _pump(app, lambda: len(app._folder_paths) > before)
    assert any(p.name == "PLATE_Y_Run02" for p in app._folder_paths)
    assert app._folder_picker is None


def test_quit_closes_an_open_add_folder_window(app, tmp_path, monkeypatch):
    _fake_zenity(tmp_path, monkeypatch, "exec sleep 60\n")
    app.add_folder()
    proc = app._folder_picker
    assert proc is not None and proc.poll() is None
    destroyed = []
    with monkeypatch.context() as m:       # the fixture still destroys the real window
        m.setattr(app, "destroy", lambda: destroyed.append(1))
        app._on_close(confirm=False)
    assert destroyed == [1]
    assert proc.poll() is not None         # the picker went with the program
    assert app._folder_picker is None


def test_cancelled_add_folder_says_so(app, tmp_path, monkeypatch):
    _fake_zenity(tmp_path, monkeypatch, "exit 1\n")
    before = list(app._folder_paths)
    app.add_folder()
    _pump(app, lambda: app._folder_picker is None)
    assert app._folder_paths == before
    assert "cancelled" in app.status_var.get()


def test_each_listed_run_and_its_files_share_a_colour(app, tmp_path):
    second = tmp_path / "data" / "PLATE_Y_Run02"
    second.mkdir()
    shutil.copy(M13 / "A01.rsd", second / "A01.rsd")
    app._absorb_runs(tmp_path / "data")
    app.folder_list.selection_clear(0, tk.END)
    app.folder_list.selection_set(0, tk.END)
    app.open_selected_runs()
    app.update()
    tints = [app.folder_list.itemcget(i, "bg") for i in range(len(app._folder_paths))]
    assert len(set(tints)) == len(tints) == 2 and "#FFFFFF" not in tints
    by_run = {p.name: t for p, t in zip(app._folder_paths, tints)}
    for i, f in enumerate(app.files):
        assert app.file_list.itemcget(i, "bg") == by_run[f.parent.name], f
        assert app.file_list.itemcget(i, "fg") == sa.SRC_FG["rsd"]   # type colour kept
    # a run not listed any more goes white; its colour comes back with it
    first = app._folder_paths[0]
    app.active_runs.discard(str(first.resolve()))
    app._after_runs_changed()
    assert app.folder_list.itemcget(0, "bg") == "#FFFFFF"
    app.active_runs.add(str(first.resolve()))
    app._after_runs_changed()
    assert app.folder_list.itemcget(0, "bg") == tints[0]
