"""Review queue (GUI step 3): J / K, 1 2 H N, Enter, U, filters, and
the call written to the library.  Bundled M13 traces with made-up calls."""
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


def _rows():
    base = {"run": RUN, "frac": 0.0, "std_scans": "2000/2100/2200/2300",
            "engine": "snp", "flags": "", "reason": ""}
    return [dict(base, well="A01", call="hom-1", genotype="1"),
            dict(base, well="A02", call="no-call", genotype=""),
            dict(base, well="A03", call="het", genotype="1/2", flags="ai")]


def test_filters_pick_the_wells_worth_a_look():
    a01, a02, a03 = _rows()
    assert [r["well"] for r in _rows() if sa.in_review(r)] == ["A02", "A03"]
    assert sa.in_review(a02, "No-call") and not sa.in_review(a03, "No-call")
    assert sa.in_review(a03, "Flagged") and not sa.in_review(a01, "Flagged")
    assert sa.in_review(dict(a01, genotype="2/4"), "New allele")
    assert sa.review_reasons(a03) == ["flagged: ai"]
    a02["reviewed"] = "2026-12-21T10:00:00"
    assert not sa.in_review(a02) and sa.in_review(a02, "No-call")
    assert sa.in_review(a01, "Not reviewed") and not sa.in_review(a02, "Not reviewed")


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
    a.n_graphs.set(1)
    a.file_list.selection_set(0)
    a.on_file_select()
    a._auto_rows = _rows()
    a._build_auto_table()
    a.update()
    yield a
    a.destroy()


def _key(app, keysym):
    return app._rq_key(SimpleNamespace(keysym=keysym, widget=app))


def _top(app):
    return Path(app.selected[0]).stem


def test_queue_walks_the_wells_and_zooms_on_the_standard(app):
    rq = app.review_queue()
    assert [k[1] for k in rq["keys"]] == ["A02", "A03"]
    assert _top(app) == "A02"
    lo, hi = app._ref_window()
    assert lo < 2000 < 2300 < hi and hi - lo < 1000
    assert "A02" in app._rq_info.get() and "no-call" in app._rq_info.get()
    _key(app, "j")
    assert _top(app) == "A03"
    _key(app, "j")                                   # end: stays
    assert _top(app) == "A03" and "End" in app.status_var.get()
    _key(app, "k")
    assert _top(app) == "A02"


def test_keys_set_the_call_keep_history_and_undo(app):
    import mark_library
    app.review_queue()
    assert _key(app, "2") == "break"
    row = app._rq_rows_by_key()[(RUN, "A02")]
    assert (row["call"], row["genotype"]) == ("hom-2", "2")
    assert row["engine_call"] == "no-call" and sa.is_edited(row) and row["reviewed"]
    saved = mark_library.load_run(RUN)["A02"]["result"]
    assert saved["genotype"] == "2" and saved["label_source"] == "edited"
    assert _top(app) == "A03"                        # moved on
    _key(app, "Return")                              # accept A03 as it is
    row3 = app._rq_rows_by_key()[(RUN, "A03")]
    assert row3["reviewed"] and not sa.is_edited(row3)
    assert row3["history"][-1]["what"] == "accepted"
    assert mark_library.load_run(RUN)["A03"]["result"]["label_source"] == "reviewed"
    _key(app, "u")                                   # undo the accept
    row3 = app._rq_rows_by_key()[(RUN, "A03")]
    assert "reviewed" not in row3 and not row3.get("history")
    _key(app, "k")
    _key(app, "u")                                   # undo the 2
    row = app._rq_rows_by_key()[(RUN, "A02")]
    assert row["call"] == "no-call" and not sa.is_edited(row)
    _key(app, "h")
    assert app._rq_rows_by_key()[(RUN, "A02")]["genotype"] == "1/2"


def test_filter_change_and_close(app):
    app.review_queue()
    app._rq_refilter("All")
    assert [k[1] for k in app._rq["keys"]] == ["A01", "A02", "A03"]
    app._rq_refilter("New allele")
    assert app._rq["keys"] == [] and "nothing" in app._rq_info.get()
    app._on_escape()
    assert not app._rq_active()
    assert _key(app, "j") is None                    # keys are free again


def test_keys_are_left_alone_while_typing_or_closed(app):
    assert _key(app, "1") is None
    app.review_queue()
    app.well_entry.focus_force()
    app.update()
    assert _key(app, "1") is None
    assert app._rq_rows_by_key()[(RUN, "A02")]["call"] == "no-call"


def test_menu_has_the_review_queue(app):
    m = app._menus["Auto genotyping"]
    labels = [m.entrycget(i, "label") for i in range(m.index("end") + 1)
              if m.type(i) == "command"]
    assert "Review queue…" in labels
