"""std_marks: the operator's standard marks as a guide for every engine."""
import numpy as np

import mark_library
import std_marks


def test_bands_from_the_library(tmp_path, monkeypatch):
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path)
    mark_library.save_run("R1", {
        "A01": {"std": [[100, "HOM1"], [160, "HOM2"], [340, "HET1"], [440, "HET2"]]},
        "A02": {"std": [[110, "hom1"], [172, "Homo2"], [350, "HET1"], [450, "HET2"]]},
        "A03": {"std": [[110, "HOM1"], [172, "HOM2"]]},
        "A04": {"std": [[100, "HOM1"], [160, "HOM2"], [340, "HET"]]}})
    b = std_marks.bands("/x/R1")
    assert b == {"A01": (100, 160, 340, 440), "A02": (110, 172, 350, 450)}
    assert std_marks.bands("R1", n=3) == {"A04": (100, 160, 340)}


def test_tolerance_follows_the_marks_spread():
    marks = {"A": (0, 70, 260, 360), "B": (0, 36, 168, 270), "C": (0, 62, 238, 336)}
    g = std_marks.gaps(marks)
    tol = std_marks.tolerance(marks, g, 1.25)
    assert tol[0] > 1.4 and tol[0] > tol[1]


def test_sample_offset_from_the_marked_bands():
    f = np.zeros(1000)
    f[[85, 145, 325]] = [100.0, 3000.0, 50.0]
    f[160] = 2000.0              # the sample's bleed at offset 0: outvoted by the bands
    off = std_marks.sample_offset({"A": f}, {"A": (100, 160, 340, 440)}, 25)
    assert off == -15.0


def test_esd_rings_only_the_engines_peaks():
    """A genotyped well rings the standard's bands and the sample's peaks on
    them (moved by the offset), not every primer peak."""
    from pathlib import Path
    from types import SimpleNamespace
    import sequence_analyzer as sa
    doc = SimpleNamespace(path=Path("/data/RunX/B12.rsd"))
    me = SimpleNamespace(_snp_rows={"RunX": {"B12": {"std_scans": "2580/2618/2750/2857", "offset": -14.0}}})
    got = cls_or(sa)._snp_measured_scans(me, doc)
    assert got == [2566, 2580, 2604, 2618, 2736, 2750, 2843, 2857]
    assert cls_or(sa)._snp_measured_scans(SimpleNamespace(_snp_rows={}), doc) is None


def cls_or(sa):
    return next(c for c in vars(sa).values() if isinstance(c, type) and hasattr(c, "_snp_measured_scans"))


def test_ladder_bands_read_lengths(tmp_path, monkeypatch):
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path)
    mark_library.save_run("L1", {
        "A01": {"std": [[1500, "100"], [1800, "150 bp"], [2100, "200"]], "std_col": 0},
        "A02": {"std": [[1500, "HOM1"], [1560, "HOM2"]], "std_col": 3},
        "A03": {"std": [[1500, "100"]], "std_col": 0}})
    w, col = std_marks.ladder_bands("L1")
    assert w == {"A01": [(1500, 100.0), (1800, 150.0), (2100, 200.0)]} and col == 0


def test_a_marked_well_off_the_others_is_left_out():
    """MIT149 B06: four peaks of a three-allele standard named as a two-allele
    one (2859 marked HET1) -- its spacing is far off the other marked wells'."""
    marks = {"A01": (2726, 2778, 2952, 3053), "A06": (2799, 2859, 3043, 3139),
             "A11": (2588, 2631, 2770, 2872), "A12": (2600, 2660, 2800, 2905),
             "B06": (2699, 2782, 2859, 3049)}
    odd = std_marks.outliers(marks)
    assert list(odd) == ["B06"] and "gap 2" in odd["B06"]
    assert std_marks.outliers({k: marks[k] for k in ("A01", "B06")}) == {}     # too few to judge


def test_three_alleles_marked_on_four_peaks(tmp_path, monkeypatch):
    import mark_library
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path)
    mark_library.save_run("R", {"B06": {"std": [[2699, "HOM1"], [2782, "HOM2"], [2859, "HOM3"], [3049, "HET1"]]}})
    assert std_marks.pattern_bands("R") == (("HOM", "HOM", "HOM", "HET"), {"B06": (2699, 2782, 2859, 3049)})
    assert std_marks.bands("R") == {}
