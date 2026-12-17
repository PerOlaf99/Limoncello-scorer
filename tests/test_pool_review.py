"""The pool review's pure parts: pairing runs, the common axis, storing verdicts."""
from pathlib import Path

import numpy as np

import mark_library
import pool_review as P


def test_runs_pair_by_plate_and_temperature(tmp_path):
    for n in ["p2_190111_run1Run01", "p2_190111_run2Run01", "P4_190111_run1Run01", "P4_190111_run1Run02",
              "p10_210111_run1Run01", "p6_200111Run01", "100211Run01"]:
        (tmp_path / n).mkdir()
    pairs = P.find_pairs(tmp_path)
    assert list(pairs) == ["p2", "p4", "p10"]                  # by plate number
    assert [p.name for p in pairs["p4"]["1"]] == ["P4_190111_run1Run01", "P4_190111_run1Run02"]
    assert pairs["p10"]["2"] == []
    assert list(P.find_pairs(tmp_path / "p2_190111_run1Run01")) == ["p2", "p4", "p10"]   # from a run


def _run(shift):
    x = np.arange(3000, dtype=float)
    wells = {}
    for k, w in enumerate(["A01", "A02", "B01"]):
        wt = 1800 + shift + 7 * k
        y = 1000 * np.exp(-0.5 * ((x - wt) / 4) ** 2) + 30 * np.exp(-0.5 * ((x - wt + 120) / 5) ** 2)
        wells[w] = dict(y=y, std=y, std_scan=wt + 3, wt=wt, h=float(y[wt]))
    return dict(name="r", wells=wells)


def test_the_wild_type_axis_lines_up_runs_of_different_speed():
    for shift in (0, 110):
        x, Y = P.aligned(_run(shift), "from wild type")
        for y in Y.values():
            assert abs(y[np.searchsorted(x, 0)] - 1.0) < 1e-6           # wild type at 0, height 1
            assert abs(y[np.searchsorted(x, -120)] - 0.03) < 0.002      # the small peak at -120
    x, Y = P.aligned(_run(0), "standard scale")
    assert x[0] == 0.80 and len(Y) == 3


def test_neighbours_stay_on_the_plate():
    assert sorted(P.neighbours("A01")) == ["A02", "B01"]
    assert sorted(P.neighbours("D06")) == ["C06", "D05", "D07"]      # E06 is the other primer set
    assert sorted(P.neighbours("E06")) == ["E05", "E07", "F06"]


def test_each_half_has_its_own_median():
    Y = {"A01": np.array([1.0, 0.0]), "B01": np.array([1.0, 0.0]),
         "E01": np.array([0.0, 1.0]), "H12": np.array([0.0, 1.0])}
    m = P.half_medians(Y)
    assert list(m["top"]) == [1.0, 0.0] and list(m["bottom"]) == [0.0, 1.0]


def test_a_verdict_is_stored_in_both_runs_and_cleared(tmp_path, monkeypatch):
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path)
    cache = {}
    lib = lambda run: cache.setdefault(run, mark_library.load_run(run))
    rec = dict(verdict="variant", note="two heteroduplexes")
    P.store(lib, ["p2_190111_run1Run01", "p2_190111_run2Run01"], "D11", rec)
    for run in ("p2_190111_run1Run01", "p2_190111_run2Run01"):
        assert mark_library.load_run(run)["D11"][P.KEY]["verdict"] == "variant"
    P.store(lib, ["p2_190111_run1Run01", "p2_190111_run2Run01"], "D11", None)
    assert P.KEY not in mark_library.load_run("p2_190111_run1Run01")["D11"]
