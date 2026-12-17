"""Gen-2 pattern mode: a standard made from a mutant sample (synthetic mtDNA
LCM plate, as Paulo's N170: ATTO532 standard in Ch4, sample co-eluting)."""
import numpy as np
import pytest

import ctce_gen2 as G
import ctce_pattern as P

OPTICS = {"application": "Genotyping", "chemistry": "GT DyeSet2 (ET-ROX;FAM;NED;HEX)",
          "laser_mode": "Green And Blue", "beamsplitters": ["540DRLP", "570DRLP"],
          "dyes": ["ET-ROX", "FAM", "NED", "HEX"], "bases": ["", "", "", ""],
          "filters": ["610DF20", "520DF20", "580DF20", "555DF20"]}
N = 3600
P1 = 2350.0
GAPS = [75.0, 110.0, 45.0]            # P1->P2->P3->P4 at an average capillary
STD_H = [5000.0, 1500.0, 3000.0, 3000.0]   # the standard's own pattern (mutant homo weak)


def _g(x, c, h, w):
    return h * np.exp(-0.5 * ((x - c) / w) ** 2)


def _well(frac, rng, novel=False, sample_shift=0.0, gap1=(0.85, 1.15)):
    """One LCM spot with mutant fraction *frac*; mass action gives the four
    duplexes.  Each gap of the capillary stretches on its own (temperature)."""
    x = np.arange(N, dtype=float)
    shift = rng.uniform(-150, 150)
    g = [gp * rng.uniform(*(gap1 if k == 0 else (0.85, 1.15))) for k, gp in enumerate(GAPS)]
    pos = [P1 + shift] + list(P1 + shift + np.cumsum(g))
    q = frac
    shares = [(1 - q) ** 2, q * q, q * (1 - q), q * (1 - q)]   # wt, mut, het, het
    tot = 120000.0
    sample = np.zeros(N)
    for s_, x0 in zip(shares, pos):
        sample += _g(x, x0 + sample_shift, tot * s_ / 2, 4)
    sample += _g(x, pos[0] - 420 + rng.normal(0, 10), 30000, 5)      # primer: no standard
    if novel:                                     # another variant, between P2 and P3
        sample += _g(x, pos[1] + 0.5 * g[1], 0.3 * sample.max(), 4)
    std = np.zeros(N)
    for h, x0 in zip(STD_H, pos):
        std += _g(x, x0, h, 4)
    std += _g(x, pos[0] - 190, 40000, 18)          # broad non-melting peak
    for k in range(6):                            # primer / ssDNA cluster ahead
        std += _g(x, pos[0] - 420 + 22 * k + rng.normal(0, 3), rng.uniform(2000, 8000), 5)
    A = np.zeros((N, 4))
    A[:, 1] = sample + 0.01 * std
    A[:, 0] = 0.18 * sample + 0.2 * std
    A[:, 3] = std + 0.023 * sample
    A[:, 2] = 0.1 * A[:, 3]
    A += rng.normal(0, 8, A.shape)
    return dict(raw=A[:, 1].copy(), A=A, ys=A[:, 1].copy(), col=1, optics=OPTICS, path="",
                _pos=[int(round(v)) for v in pos])


NOVEL = ("A01", "B05", "C09", "D02")


@pytest.fixture(scope="module")
def plate():
    rng = np.random.default_rng(7)
    T = {}
    fr = {}
    for i in range(96):
        w = f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}"
        f = [0.0, 0.05, 0.2, 0.4, 0.6, 0.8][i % 6]
        T[w] = _well(f, rng, novel=w in NOVEL)
        fr[w] = f
    pm, res, why = G.review_run("x", channels=[3, 4], T=T)
    return T, fr, pm, res


def test_the_plate_ruler_gives_way_to_the_pattern(plate):
    T, fr, pm, res = plate
    assert getattr(pm, "mode", None) == "pattern"
    kinds = [sp["kind"] for sp in pm.species[:4]]
    # homoduplexes first; the wild type is S1 unless the operator says otherwise
    assert kinds == ["wt", "homo", "hetero", "hetero"]


def test_fractions_from_wild_type_to_mutant_dominant(plate):
    T, fr, pm, res = plate
    err = [abs(res[w]["fraction"] - (fr[w] ** 2 + fr[w] * (1 - fr[w])))
           for w in T if res[w]["fraction"] is not None and w not in NOVEL]
    # mass action: (q^2 + q(1-q)) = q, the mutant fraction
    assert len(err) >= 85
    assert np.median(err) < 0.01 and np.percentile(err, 90) < 0.03
    wt = [w for w in T if fr[w] == 0.0 and w not in NOVEL]
    assert sum(res[w]["call"] == "wild type" for w in wt) >= len(wt) - 1


def test_other_variant_is_novel_and_placed_on_the_ruler(plate):
    T, fr, pm, res = plate
    nov = [sp for sp in pm.species if sp["band"] is None]
    assert len(nov) == 1 and nov[0]["kind"] == "novel"
    assert nov[0]["r"] == pytest.approx((GAPS[0] + 0.5 * GAPS[1]) / sum(GAPS), abs=0.04)
    for w in NOVEL:              # listed beside the main variant's call, not instead of it
        assert res[w]["novel"] and res[w]["call"] != "novel variant", (w, res[w]["call"], res[w]["notes"])
    assert sum(bool(res[w]["novel"]) for w in T if w not in NOVEL) <= 1


def test_review_correction_in_pattern_mode_uses_heights(plate):
    T, fr, pm, res = plate
    w = next(w for w in T if fr[w] == 0.4 and w not in NOVEL)
    r = res[w]
    scans = [p["scan"] for p in r["peaks"]]
    named = G.peaks_from_scans(pm, r["_trace"], scans)
    assert [p["kind"] for p in named] == ["wt", "homo", "hetero", "hetero"]
    assert G.mutant_fraction(named) == pytest.approx(r["fraction"], abs=0.02)


def test_pattern_needs_a_standard():
    rng = np.random.default_rng(3)
    T = {f"A{i + 1:02d}": _well(0.3, rng) for i in range(12)}
    for t in T.values():
        t["A"][:, 2:] = rng.normal(0, 8, (N, 2))         # no standard at all
    pm, data = P.plate_model(T, [3, 4])
    assert pm is None


def test_a_sample_off_its_standard_is_refused():
    """A failed run (Testis5 S3 P2F2 150115Run01): the sample's duplexes do
    not run on the standard's, so there is nothing to read them against."""
    rng = np.random.default_rng(5)
    T = {f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}": _well([0.0, 0.3, 0.6][i % 3], rng, sample_shift=-150.0)
         for i in range(96)}
    pm, data = P.plate_model(T, [3, 4])
    assert pm is None and "does not run on its standard" in data["why"]


def test_the_operators_marked_bands_are_the_ruler():
    """MIT149 P1F14: the sample runs 15 scans ahead of its standard, its own
    bleed in the standard channel sits at offset 0, and the homoduplex gap
    varies far more than the others.  The operator's marks in row A fix the
    offset and the gap tolerance; the marked wells keep their bands."""
    rng = np.random.default_rng(11)
    T = {f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}": _well(0.0, rng, sample_shift=-15.0, gap1=(0.5, 1.4))
         for i in range(96)}
    for t in T.values():
        t["A"][:, 3] += 0.03 * t["A"][:, 1]          # the sample's bleed, on top of its own
    marks = {w: tuple(T[w]["_pos"]) for w in T if w.startswith("A")}
    pm, data = P.plate_model(T, [3, 4], marks=marks)
    assert pm is not None and data["off"] == pytest.approx(-15, abs=1)
    for w, q in marks.items():
        assert data["Q"][w] == q
    def right(Q):
        return sum(w in Q and all(abs(a - b) <= 3 for a, b in zip(Q[w], T[w]["_pos"])) for w in T)
    _, plain = P.plate_model(T, [3, 4])
    assert right(data["Q"]) >= 85 and right(data["Q"]) >= right(plain["Q"]) + 10   # 88 vs 68
    assert right(data["Q"]) == len(data["Q"])                                     # none wrong
    assert any("as you marked them in 12 wells" in n for n in pm.notes)


def test_marked_bands_are_read_from_the_mark_library(tmp_path, monkeypatch):
    import mark_library
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path)
    mark_library.save_run("RunX", {
        "A01": {"std": [[2726, "HOM1"], [2778, "HOM2"], [2952, "HET1"], [3053, "HET2"]]},
        "A02": {"std": [[2737, "HOM1"], [2790, "HOM2"]]},             # not all four: ignored
        "A03": {"verdict": "wrong"}})
    assert P.marked_bands("/data/RunX") == {"A01": (2726, 2778, 2952, 3053)}
