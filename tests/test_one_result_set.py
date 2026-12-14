"""GUI step 2, one result set: Genotype plate feeds the table, the docked
plate map, the overlay and Save; genotypes such as "2/4"; corrections kept
with their history and revertible.

The helpers are tested headless.  The window tests use the bundled M13 traces
copied into a plate folder (like test_view_controls.py) and a stand-in for the
SNP engine, so they need no data disk; they skip where there is no display."""
import csv
import os
import shutil
from pathlib import Path

import pytest

import sequence_analyzer as sa

M13 = Path(__file__).resolve().parents[1] / "example_data" / "M13"
WELLS = ("A01", "A02", "A03")
RUN = "PLATE_Y_Run01"


# ------------------------------------------------------------- helpers
def test_genotype_and_call_go_both_ways():
    assert sa.genotype_of({"call": "hom-2"}) == "2"
    assert sa.genotype_of({"call": "het"}) == "1/2"
    assert sa.genotype_of({"call": "het", "genotype": "2/4"}) == "2/4"
    assert sa.genotype_of({"call": "no-call"}) == ""
    assert sa.call_for_genotype("2/4") == "het"
    assert sa.call_for_genotype("1") == "hom-1"
    assert sa.call_for_genotype("4") == "hom-major"


def test_plate_class_marks_a_new_allele():
    pc = sa.plate_class
    assert pc({"call": "hom-1"}) == "hom1"
    assert pc({"genotype": "2"}) == "hom2"
    assert pc({"call": "het"}) == "het"
    assert pc({"call": "het", "genotype": "2/4"}) == "new"
    assert pc({"call": "no-call"}) == "nocall"
    assert pc({}) == "unscored"


def test_typed_genotypes_are_read_and_tidied():
    parse = sa.LimoncelloAnalyzerApp._parse_genotype_entry
    assert parse("2/4") == ("het", "2/4")
    assert parse(" 4 / 2 ") == ("het", "2/4")          # low allele first
    assert parse("2/2") == ("hom-2", "2")
    assert parse("no-call") == ("no-call", "")
    assert parse("het") == ("het", "1/2")
    assert parse("banana") is None


def test_an_edit_keeps_the_engine_answer_and_a_history():
    row = {"call": "hom-2", "genotype": "2"}
    sa.record_edit(row, "genotype", "2", "2/4", "faint 4 band")
    row["call"], row["genotype"] = "het", "2/4"
    sa.record_edit(row, "genotype", "2/4", "1/2")
    assert (row["engine_call"], row["engine_genotype"]) == ("hom-2", "2")
    assert sa.is_edited(row) and len(row["history"]) == 2
    text = sa.history_text(row)
    assert "genotype 2→2/4 (faint 4 band)" in text and "2/4→1/2" in text
    out = sa.export_rows([row])
    assert isinstance(out[0]["history"], str) and isinstance(row["history"], list)


def test_snp_rows_become_table_rows():
    raw = {"well": "B10", "call": "het", "genotype": "2/4", "frac2": 0.4,
           "homo1": 0, "homo2": 900, "hetero": "300/280", "std_scans": "1/2/3/4"}
    r = sa.snp_table_row(raw, "R1", "REV3L_668", 1, 2)
    assert (r["call"], r["genotype"], r["het1"], r["het2"]) == ("het", "2/4", 300.0, 280.0)
    assert r["engine"] == "snp" and r["assay"] == "REV3L_668"


# ------------------------------------------------------------- the window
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


ENGINE = {"A01": {"call": "het", "genotype": "2/4", "homo2": 900, "hetero": "300/280"},
          "A02": {"call": "hom2", "genotype": "2", "homo2": 1000},
          "A03": {"call": "no-call", "genotype": "", "flags": "no STD"}}


@pytest.fixture()
def engine(monkeypatch):
    """Stand-in for snp_genotyping.genotype_plate: fixed rows, call log."""
    import snp_genotyping
    calls = []
    answer = {k: dict(v) for k, v in ENGINE.items()}

    def fake(docs, **kw):
        calls.append(kw)
        return {w: dict(answer[w], well=w) for w in docs if w in answer}
    monkeypatch.setattr(snp_genotyping, "genotype_plate", fake)
    return answer, calls


def _row_index(app, well):
    for i, r in enumerate(app._geno_rows):
        if r.get("well") == well:
            return i
    raise AssertionError(f"{well} not in the table")


def _cell(app, well, col):
    return app._auto_tree.set(app._auto_iids[(RUN, well)], app._geno_col(col))


def test_genotype_plate_fills_the_table_with_genotypes(app, engine):
    assert app.files, "the plate's files are listed"
    rows = app.genotype_plate_runs([RUN])
    assert {r["well"]: r["genotype"] for r in rows} == {"A01": "2/4", "A02": "2", "A03": ""}
    assert app._geno_col("genotype") == "#3" and app._geno_col("ispeaks") == "#13"
    assert _cell(app, "A01", "genotype") == "2/4"
    assert _cell(app, "A01", "call") == "het"
    assert "flagged" in app._auto_tree.item(app._auto_iids[(RUN, "A03")], "tags")
    assert set(app._snp_rows[RUN]) == {"A01", "A02", "A03"}


def test_an_edit_is_logged_tinted_saved_and_revertible(app, engine):
    import mark_library
    app.genotype_plate_runs([RUN])
    app._auto_edit_call_at(_row_index(app, "A02"))
    win = app._auto_edit_win
    win._var.set("4/2")
    win._note.set("4 band seen")
    win._apply()
    assert app._auto_edit_win is None
    row = app._geno_rows[_row_index(app, "A02")]
    assert (row["call"], row["genotype"]) == ("het", "2/4")
    assert (row["engine_call"], row["engine_genotype"]) == ("hom-2", "2")
    assert row["history"][-1]["note"] == "4 band seen"
    assert "edited" in app._auto_tree.item(app._auto_iids[(RUN, "A02")], "tags")
    saved = mark_library.load_run(RUN)["A02"]["result"]
    assert saved["genotype"] == "2/4" and saved["label_source"] == "edited"

    app._auto_edit_call_at(_row_index(app, "A02"))
    app._auto_edit_win._revert()
    row = app._geno_rows[_row_index(app, "A02")]
    assert (row["call"], row["genotype"]) == ("hom-2", "2")
    assert not sa.is_edited(row) and [h["what"] for h in row["history"]] == ["genotype", "revert"]
    assert "edited" not in app._auto_tree.item(app._auto_iids[(RUN, "A02")], "tags")


def test_a_rerun_keeps_the_correction_and_records_the_new_engine_answer(app, engine):
    answer, calls = engine
    app.genotype_plate_runs([RUN])
    app._auto_edit_call_at(_row_index(app, "A02"))
    app._auto_edit_win._var.set("1/2")
    app._auto_edit_win._apply()
    answer["A02"].update(call="hom1", genotype="1")      # the engine changes its mind
    app.genotype_plate_runs([RUN], assay="plate vote")
    row = next(r for r in app._auto_rows if r["well"] == "A02")
    assert (row["call"], row["genotype"]) == ("het", "1/2")
    assert row["engine_genotype"] == "1" and row["history"]
    assert len(calls) == 2


def test_plate_map_docks_with_ctrl_p_and_shows_genotypes(app, engine):
    import mark_library
    app.genotype_plate_runs([RUN])
    app._auto_edit_call_at(_row_index(app, "A02"))
    app._auto_edit_win._var.set("1/2")
    app._auto_edit_win._apply()
    assert not app._plate_map_shown()
    app.event_generate("<Control-p>")
    app.update()
    assert app._plate_map_shown() and app.plate_map_on.get()
    assert mark_library.load_prefs()["plate_map_docked"] is True
    assert app._plate_run.get() == RUN and RUN in app._plate_run_cb.cget("values")
    cv = app._plate_canvas
    assert "new" in cv.gettags(cv.find_withtag("wellA1")[0])          # 2/4
    assert any(cv.type(i) == "text" and cv.itemcget(i, "text") == "2/4"
               for i in cv.find_all())
    assert cv.find_withtag("editedA2") and not cv.find_withtag("editedA1")
    assert cv.find_withtag("flaggedA3")
    # the plate fits the sidebar: no well outside the canvas
    rows, ncol, cell, x0, y0 = app._plate_layout
    assert x0 + ncol * cell <= cv.winfo_width() + 2
    app.toggle_plate_map()
    app.update()
    assert not app._plate_map_shown() and not app.plate_map_on.get()
    assert mark_library.load_prefs()["plate_map_docked"] is False


def test_overlay_uses_the_table_rows_and_calls(app, engine):
    answer, calls = engine
    app.genotype_plate_runs([RUN])
    assert app._overlay_calls(RUN) == {"A01": "2/4", "A02": "hom2", "A03": "no-call"}
    import plate_overlay
    seen = {}

    class Fake:
        def __init__(self, master, **kw):
            seen.update(kw)

        def exists(self):
            return True
    orig = plate_overlay.PlateOverlay
    plate_overlay.PlateOverlay = Fake
    try:
        app.show_plate_overlay()
    finally:
        plate_overlay.PlateOverlay = orig
    assert seen["rows_for"](RUN) is app._snp_rows[RUN]
    assert seen["calls_for"](RUN)["A01"] == "2/4"
    assert len(calls) == 1                     # the overlay did not run the engine


def test_save_writes_genotype_and_readable_history(app, engine, tmp_path, monkeypatch):
    from tkinter import filedialog
    app.genotype_plate_runs([RUN])
    app._auto_edit_call_at(_row_index(app, "A03"))
    app._auto_edit_win._var.set("2")
    app._auto_edit_win._note.set("re-read")
    app._auto_edit_win._apply()
    out = tmp_path / "plate.csv"
    monkeypatch.setattr(filedialog, "asksaveasfilename", lambda *a, **k: str(out))
    app.auto_genotype_save()
    with open(out, encoding="utf-8-sig") as fh:
        got = {r["well"]: r for r in csv.DictReader(fh)}
    assert got["A01"]["genotype"] == "2/4"
    assert got["A03"]["genotype"] == "2" and got["A03"]["engine_call"] == "no-call"
    assert "genotype no-call→2 (re-read)" in got["A03"]["history"]


def test_auto_genotype_keeps_corrections_too(app, engine, monkeypatch):
    """The older Auto-genotype command goes through the same funnel as
    Genotype plate: a corrected well stays corrected, on screen and on disk."""
    import genotyping
    import mark_library
    app.genotype_plate_runs([RUN])
    app._auto_edit_call_at(_row_index(app, "A02"))
    app._auto_edit_win._var.set("2/4")
    app._auto_edit_win._apply()

    def fake(doc, run_name=None, **kw):
        return {"run": run_name, "well": doc.path.stem if hasattr(doc, "path") else "A02",
                "call": "hom-1", "frac": 0.0}
    monkeypatch.setattr(genotyping, "auto_genotype", fake)
    a02 = next(p for p in app.files if p.stem == "A02")
    monkeypatch.setattr(app, "_auto_targets", lambda: [a02])
    monkeypatch.setattr(app, "_auto_learn_from_marks", lambda *a, **k: None)
    app.auto_genotype_wells()
    row = next(r for r in app._auto_rows if r["well"] == "A02")
    assert (row["call"], row["genotype"]) == ("het", "2/4") and row["engine_call"] == "hom-1"
    assert {r["well"] for r in app._auto_rows} == {"A01", "A02", "A03"}   # others stay
    saved = mark_library.load_run(RUN)["A02"]["result"]
    assert saved["genotype"] == "2/4" and saved["label_source"] == "edited"


def test_save_after_a_restart_writes_the_library_rows(app, engine, tmp_path, monkeypatch):
    """After a restart the table shows the plate from the library; Save must
    write those rows, not refuse because this session ran nothing."""
    from tkinter import filedialog
    app.genotype_plate_runs([RUN])
    app._auto_rows = []                       # a new session over the same plate
    app._sync_geno_table()
    assert len(app._geno_rows) == 3
    out = tmp_path / "restart.csv"
    monkeypatch.setattr(filedialog, "asksaveasfilename", lambda *a, **k: str(out))
    app.auto_genotype_save()
    with open(out, encoding="utf-8-sig") as fh:
        assert {r["well"] for r in csv.DictReader(fh)} == {"A01", "A02", "A03"}


def test_the_on_screen_rows_stay_marked_after_an_edit(app, engine):
    app.genotype_plate_runs([RUN])
    app._show_wells([p for p in app.files if p.stem == "A01"])
    app.update()
    app._below_follow()
    before = app._auto_tree.selection()
    assert before
    app._auto_edit_call_at(_row_index(app, "A03"))
    app._auto_edit_win._var.set("2")
    app._auto_edit_win._apply()
    app.update()
    assert app._auto_tree.selection() == before


def test_quitting_with_unsaved_picks_asks_first(app, monkeypatch):
    from tkinter import messagebox
    destroyed = []
    monkeypatch.setattr(app, "destroy", lambda: destroyed.append(1))
    app._on_close()
    assert destroyed == [1]                        # nothing picked: no question
    destroyed.clear()

    class Pk:
        records = [{"gid": 1, "scan": 100}]
    app._gen_pickers = {"x": Pk()}
    asked = []
    monkeypatch.setattr(messagebox, "askyesnocancel", lambda *a, **k: asked.append(a) or None)
    app._on_close()
    assert asked and "1 picked peak" in asked[0][1] and not destroyed   # Cancel stays
    monkeypatch.setattr(messagebox, "askyesnocancel", lambda *a, **k: False)
    app._on_close()
    assert destroyed == [1]                        # No quits without saving
    destroyed.clear()
    app._saved_picks = {False: app._picks_signature(False)}
    monkeypatch.setattr(messagebox, "askyesnocancel", lambda *a, **k: asked.append("again"))
    app._on_close()
    assert destroyed == [1] and asked[-1] != "again"                     # saved: no question


def test_caps_lock_ctrl_s_saves_the_table_not_the_image(app, monkeypatch):
    seen = []
    monkeypatch.setattr(app, "_save_key", lambda *a: seen.append("table"))
    monkeypatch.setattr(app, "save_figure", lambda *a: seen.append("image"))
    app.focus_force()
    app.update()
    app.event_generate("<Control-S>", state=0x4 | 0x2)        # Ctrl + Caps Lock
    app.event_generate("<Control-S>", state=0x4 | 0x1)        # Ctrl + Shift
    app.update()
    assert seen == ["table", "image"]


def test_save_suggests_a_name_and_remembers_the_folder(app, tmp_path, monkeypatch):
    from tkinter import filedialog
    seen = []
    target = tmp_path / "out" / "x.json"   # .xlsx needs openpyxl (not on every PC)
    target.parent.mkdir()
    monkeypatch.setattr(filedialog, "asksaveasfilename",
                        lambda **k: seen.append(k) or str(target))
    app.selected = [p for p in app.files if p.stem == "A01"]
    assert app._ask_save("genotypes", "t", app._table_types())
    kw = seen[-1]
    assert kw["initialfile"].startswith(f"{RUN}_genotypes_") and kw["initialfile"].endswith(".csv")
    app._ask_save("genotypes", "t", app._table_types())
    kw = seen[-1]
    assert kw["initialdir"] == str(target.parent) and kw["defaultextension"] == ".json"
    assert kw["filetypes"][0][1] == "*.json"
