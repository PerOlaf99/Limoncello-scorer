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


# --------------------------------------------------------------------------- #
# a standard of three alleles (a tumour with two variants), as marked
# --------------------------------------------------------------------------- #
OFF7 = [0.0, 70.0, 130.0, 300.0, 350.0, 395.0, 425.0]   # S1..S7 from S1, average capillary
ROLES7 = ("HOM", "HOM", "HOM", "HET", "HET", "HET", "HET")
# S1 homo of allele B, S2 homo of allele A, S3 wild type; S4, S5 = A x wt,
# S6, S7 = B x wt (the A x B heteroduplexes too weak to see)
PAIRS7 = {3: (1, 2), 4: (1, 2), 5: (0, 2), 6: (0, 2)}


def _shares7(pb, pa):
    pw = 1 - pa - pb
    return [pb * pb, pa * pa, pw * pw, pa * pw, pa * pw, pb * pw, pb * pw]


def _well7(pb, pa, rng):
    x = np.arange(N, dtype=float)
    shift = rng.uniform(-150, 150)
    g = np.diff(OFF7) * rng.uniform(0.88, 1.12, len(OFF7) - 1)
    pos = list(P1 + shift + np.concatenate([[0.0], np.cumsum(g)]))
    sample = sum(_g(x, x0, 120000.0 * s_ / 2, 4) for s_, x0 in zip(_shares7(pb, pa), pos))
    sample = sample + _g(x, pos[0] - 420 + rng.normal(0, 10), 30000, 5)
    std = sum(_g(x, x0, 30000.0 * s_, 4) for s_, x0 in zip(_shares7(0.15, 0.35), pos))
    std = std + _g(x, pos[0] - 190, 40000, 18)
    for k in range(6):
        std += _g(x, pos[0] - 420 + 22 * k + rng.normal(0, 3), rng.uniform(2000, 8000), 5)
    A = np.zeros((N, 4))
    A[:, 1] = sample + 0.01 * std
    A[:, 0] = 0.18 * sample + 0.2 * std
    A[:, 3] = std + 0.023 * sample
    A[:, 2] = 0.1 * A[:, 3]
    A += rng.normal(0, 8, A.shape)
    return dict(raw=A[:, 1].copy(), A=A, ys=A[:, 1].copy(), col=1, optics=OPTICS, path="",
                _pos=[int(round(v)) for v in pos])


GT7 = [(0.0, 0.0), (0.0, 0.2), (0.2, 0.0), (0.1, 0.1), (0.0, 0.4), (0.0, 0.05), (0.0, 1.0)]
# (0, 1.0): mtDNA homoplasmy for allele A -- no heteroduplex at all, mutant fraction 100 %


@pytest.fixture(scope="module")
def plate7():
    rng = np.random.default_rng(11)
    T, gt = {}, {}
    for i in range(96):
        w = f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}"
        gt[w] = GT7[i % len(GT7)]
        T[w] = _well7(*gt[w], rng)
    marks = {w: tuple(T[w]["_pos"]) for w in list(T)[:8]}
    pm, data = P.plate_model(T, [3, 4], marks=marks, roles=ROLES7)
    return T, gt, pm, P.well_results(T, pm, data), data


def test_a_three_allele_standard_finds_its_bands_and_pairs(plate7):
    T, gt, pm, res, data = plate7
    assert pm.homs == [0, 1, 2] and len(pm.bands) == 7
    assert pm.wt == 2                     # the homoduplex that dominates most wells
    assert P.ref_name(pm) == "HOM3" and "HOM3 " in P.wt_note(pm)
    assert G.species_label(pm.species[2]) == "HOM3 (most common)" and G.species_label(pm.species[3]) == "HET1"
    assert pm.pairs == PAIRS7             # heteroduplexes to their alleles, by mass action
    right = sum(np.allclose(data["Q"][w], T[w]["_pos"], atol=3) for w in data["Q"])
    assert right >= 92


def test_three_allele_fractions_and_calls(plate7):
    T, gt, pm, res, data = plate7
    for w, (pb, pa) in gt.items():
        r = res[w]
        if pa + pb == 0:
            assert r["call"] == "wild type", (w, r["notes"])
        elif pa + pb == 1:
            assert r["call"] == "homozygous mutant" and r["fraction"] > 0.95, (w, r["notes"])
        else:
            assert r["call"] == "mutant", (w, r["fraction"])
            assert r["fraction"] == pytest.approx(pa + pb, abs=0.04), (w, r["notes"])
            fr = P.allele_fractions(pm, data["H"][w])
            assert fr[0] == pytest.approx(pb, abs=0.04) and fr[1] == pytest.approx(pa, abs=0.04)


def test_two_allele_fractions_are_the_hand_keys():
    class PM:
        homs, pairs = [0, 1], {2: (0, 1), 3: (0, 1)}
    h = [70.0, 10.0, 12.0, 8.0]
    fr = P.allele_fractions(PM, h)
    assert fr[1] == pytest.approx((10 + 0.5 * 20) / 100) and fr[0] + fr[1] == pytest.approx(1)


def test_a_multi_allele_standard_is_read_from_the_marks(tmp_path, monkeypatch):
    import mark_library
    import std_marks
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path)
    names = ["HOM1", "HOM2", "HOM3", "HET1", "HET2", "HET3", "HET4"]
    mark_library.save_run("R7", {
        "A01": {"std": [[2350 + int(o), n] for o, n in zip(OFF7, names)]},
        "A02": {"std": [[2400 + int(o), n] for o, n in zip(OFF7, names)]},
        "A03": {"std": [[2300, "HOM1"], [2370, "HOM2"], [2550, "HET1"], [2600, "HET2"]]}})
    roles, marks = P.marked_pattern("R7")
    assert roles == ROLES7 and sorted(marks) == ["A01", "A02"]
    assert marks["A02"][0] == 2400
    assert std_marks.bands("R7", n=4) == {"A03": (2300, 2370, 2550, 2600)}   # not misread as four
    P.save_wt_choice("R7", 2, 7)
    assert P.wt_choice("R7", 7) == 2 and P.wt_choice("R7") is None


def test_a_minor_variant_beside_a_large_one_is_seen():
    """mtDNA: several variants in one spot.  B at 5 % beside A at 40 %: B's
    heteroduplexes with the reference are 0.05 x 0.55 = 2.75 % each -- under
    a fixed 3 %, above this plate's own background on those bands."""
    rng = np.random.default_rng(13)
    T, gt = {}, {}
    for i in range(96):
        w = f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}"
        gt[w] = [(0.0, 0.0), (0.05, 0.4), (0.0, 0.0), (0.0, 0.2)][i % 4]
        T[w] = _well7(*gt[w], rng)
    marks = {w: tuple(T[w]["_pos"]) for w in list(T)[:8]}
    pm, data = P.plate_model(T, [3, 4], marks=marks, roles=ROLES7)
    res = P.well_results(T, pm, data)
    assert max(pm.floors[j] for j in pm.pairs) < 0.0275
    seen = 0
    for w, (pb, pa) in gt.items():
        notes = " ".join(res[w]["notes"])
        if pb:
            hom1 = next(x for x in res[w]["notes"] if x.startswith("Alleles")).split(",")[0]
            seen += "not counted" not in hom1                  # counted: its pair is above the floor
        elif not pa:
            assert res[w]["call"] == "wild type", (w, notes)
    assert seen >= 21                     # of 24 (a weak tail band now and then misplaced)
    P.set_wt(T, pm, pm.wt)
    P.well_results(T, pm, data)
    assert pm.notes[-1].count("detection floor") == 1          # not piled up on a re-read


def test_an_unmarked_plate_of_mostly_mutants_says_how_to_check():
    """MIT149 P1F14 unmarked reads 78 of 78 spots mutant (its seven-band
    standard taken as four); marked plates of mutant tissue are left alone."""
    rng = np.random.default_rng(5)
    T = {f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}": _well(0.6, rng) for i in range(96)}
    pm, data = P.plate_model(T, [3, 4])
    P.well_results(T, pm, data)
    assert "Check:" in pm.notes[-1] and "not marked" in pm.notes[-1]
    marks = {w: tuple(T[w]["_pos"]) for w in list(T)[:6]}
    pm, data = P.plate_model(T, [3, 4], marks=marks)
    P.well_results(T, pm, data)
    assert not any("Check:" in n for n in pm.notes)
    rng = np.random.default_rng(5)
    T = {f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}": _well(0.0, rng) for i in range(96)}
    pm, data = P.plate_model(T, [3, 4])
    P.well_results(T, pm, data)
    assert not any("Check:" in n for n in pm.notes)
