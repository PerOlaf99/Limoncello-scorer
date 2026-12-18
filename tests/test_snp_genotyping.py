"""SNP genotyping engine (snp_genotyping): synthetic plates.

The real-data check is tools/genotyping_qc/benchmark_snp.py against Per's hand
calls (12 plates, 95 %).  These synthetic plates pin the behaviour: the
standard is found with no marks, in whichever channel carries it, past a
channel the sample bleeds into; wells drift and their spacing varies; calls
cover hom1 / hom2 / het / AI het / merged heteroduplexes / no product.
"""
import numpy as np
import pytest

import snp_genotyping as sg

N = 4000
ORDER = "ACTG"                       # Ch1=A, Ch2=C, Ch3=T, Ch4=G


def _peak(t, c, h, w=2.5):
    return h * np.exp(-0.5 * ((t - c) / w) ** 2)


def _well(rng, genotype, gaps=(90, 210, 90), ai=1.0, product=8000.0,
          std_h=1500.0, sample_ch=2, std_ch=3, bleed_ch=1, offset=-12,
          std_rel=(1.0, 1.0, 1.0, 1.0), extra=0.0, pos_out=None):
    """One well's acgt array.  *genotype* hom1/hom2/het/none."""
    t = np.arange(N, dtype=float)
    shift = rng.uniform(2000, 2350)
    jit = rng.normal(1.0, 0.06, 3)
    g = np.asarray(gaps, float) * jit
    pos = shift + np.concatenate([[0], np.cumsum(g)])
    std = np.zeros(N)
    for i, p in enumerate(pos):
        if gaps[2] == 0 and i == 3:
            continue
        std += _peak(t, p, std_h * std_rel[i] * rng.uniform(0.8, 1.2))
        std += _peak(t, p + 20, 0.35 * std_h * std_rel[i])   # the satellite every band has
    samp = np.zeros(N)
    sp = pos + offset
    if genotype == "hom1":
        samp += _peak(t, sp[0], product)
    elif genotype == "hom2":
        samp += _peak(t, sp[1], product)
    elif genotype == "het":
        a1, a2 = product, product * ai
        samp += _peak(t, sp[0], a1) + _peak(t, sp[1], a2)
        het = 0.6 * np.sqrt(a1 * a2)
        samp += _peak(t, sp[2], het)
        if gaps[2] > 0:
            samp += _peak(t, sp[3], het)
    if extra:                                   # another allele's homoduplex, past Homo2
        samp += _peak(t, sp[1] + 0.5 * g[1], extra * product)
    if pos_out is not None:
        pos_out.append([int(round(x)) for x in pos])
    # primer/dye front: tall, uneven peaks early in every channel
    front = sum(_peak(t, 1650 + 17 * k, 1200 * (1 + k % 3)) for k in range(5))
    a = np.zeros((N, 4))
    col = {ch: sg.acgt_index_for_channel(ORDER, ch) for ch in (1, 2, 3, 4)}
    a[:, col[sample_ch]] = samp + 0.3 * front
    a[:, col[std_ch]] = std + front + 0.01 * samp
    a[:, col[bleed_ch]] = 0.25 * samp + 0.2 * front
    a += 100 + rng.normal(0, 5, a.shape)
    return a


def _plate(seed=1, genotypes=None, **kw):
    rng = np.random.default_rng(seed)
    genotypes = genotypes or (["hom1"] * 30 + ["hom2"] * 30 + ["het"] * 30 + ["none"] * 6)
    wells = [f"{r}{c:02d}" for c in range(1, 13) for r in "ABCDEFGH"]
    truth, arrs = {}, {}
    for w, gt in zip(wells, genotypes):
        truth[w] = gt
        arrs[w] = _well(rng, gt, **kw)
    return truth, arrs


def _agree(truth, rows):
    norm = {"no-call": "none"}
    return {w: (truth[w], norm.get(rows[w]["call"], rows[w]["call"]))
            for w in truth if norm.get(rows[w]["call"], rows[w]["call"]) != truth[w]}


def test_finds_the_standard_with_no_marks():
    truth, arrs = _plate()
    ps = sg.find_plate_standard(arrs, ORDER)
    assert ps is not None
    assert ps.is_col == sg.acgt_index_for_channel(ORDER, 3)
    assert ps.sample_col == sg.acgt_index_for_channel(ORDER, 2)
    assert abs(ps.gaps[0] - 90) < 12 and abs(ps.gaps[1] - 210) < 20
    assert abs(ps.gaps[2] - 90) < 15
    assert ps.wells_agree >= 60


def test_calls_every_genotype():
    truth, arrs = _plate()
    rows = sg.genotype_plate(arrs, ORDER)
    assert _agree(truth, rows) == {}


def test_standard_in_another_channel_and_a_bleed_channel():
    truth, arrs = _plate(seed=2, std_ch=4, bleed_ch=3)
    rows = sg.genotype_plate(arrs, ORDER)
    assert "standard on Ch4" in next(iter(rows.values()))["plate_note"]
    assert _agree(truth, rows) == {}


def test_merged_heteroduplexes():
    truth, arrs = _plate(seed=3, gaps=(60, 230, 0))
    rows = sg.genotype_plate(arrs, ORDER)
    assert "merged" in next(iter(rows.values()))["plate_note"]
    assert _agree(truth, rows) == {}
    assert all("merged-het" in rows[w]["flags"] for w in truth if truth[w] != "none")


def test_allelic_imbalance_is_het_and_flagged():
    gts = ["hom1"] * 30 + ["hom2"] * 30 + ["het"] * 36
    rng = np.random.default_rng(4)
    wells = [f"{r}{c:02d}" for c in range(1, 13) for r in "ABCDEFGH"]
    arrs, truth = {}, {}
    for i, (w, gt) in enumerate(zip(wells, gts)):
        ai = 0.15 if (gt == "het" and i % 2) else 1.0
        arrs[w] = _well(rng, gt, ai=ai)
        truth[w] = (gt, ai)
    rows = sg.genotype_plate(arrs, ORDER)
    for w, (gt, ai) in truth.items():
        assert rows[w]["call"] == gt, (w, gt, rows[w])
        if gt == "het":
            assert ("ai" in rows[w]["flags"].split(",")) == (ai < 1.0), (w, rows[w])
            assert 0.0 < rows[w]["frac2"] < 1.0


def test_directional_fraction():
    truth, arrs = _plate(seed=5)
    rows = sg.genotype_plate(arrs, ORDER)
    for w, gt in truth.items():
        if gt == "hom1":
            assert rows[w]["frac2"] < 0.1
        elif gt == "hom2":
            assert rows[w]["frac2"] > 0.9
        elif gt == "het":
            assert 0.3 < rows[w]["frac2"] < 0.7


def test_no_product_is_a_no_call_with_a_reason():
    truth, arrs = _plate(seed=6)
    rows = sg.genotype_plate(arrs, ORDER)
    for w, gt in truth.items():
        if gt == "none":
            assert rows[w]["call"] == "no-call"
            assert "no product" in rows[w]["reason"]


def test_plate_without_a_standard():
    rng = np.random.default_rng(7)
    arrs = {f"A{c:02d}": rng.normal(100, 5, (N, 4)) for c in range(1, 13)}
    rows = sg.genotype_plate(arrs, ORDER)
    assert all(r["call"] == "no-call" for r in rows.values())
    assert all("no internal standard" in r["reason"] for r in rows.values())


@pytest.mark.parametrize("h1,h2,he,want", [
    (5000, 30, 20, "hom1"),
    (30, 5000, 20, "hom2"),
    (3000, 2500, 1500, "het"),
    (3000, 2500, 0, "het"),          # heteroduplexes lost, two homoduplexes still say two alleles
    (3000, 300, 900, "het"),         # AI het
    (3000, 60, 2000, "hom1"),        # a stray band without a second homoduplex
    (20, 10, 5, "no-call"),
])
def test_call_rule(h1, h2, he, want):
    assert sg.call_well(h1, h2, [he])[0] == want


# --------------------------------------------------------------- alignment
def test_align_map_methods():
    std, ref = [2100, 2190, 2400, 2490], [2000, 2100, 2300, 2400]
    pw = sg.align_map(std, ref, "piecewise")
    assert np.allclose(pw(std), ref)                       # exact through the bands
    assert pw([2145])[0] == pytest.approx(2050)            # straight in between
    sc = sg.align_map(std, ref, "scale")                   # Per's sum normalisation
    assert sc([sum(std) / 4])[0] == pytest.approx(sum(ref) / 4)
    af = sg.align_map(std, ref, "affine")
    assert np.abs(af(std) - ref).max() < 15
    with pytest.raises(ValueError):
        sg.align_map(std, ref, "warp")


def test_plate_reference_uses_hetero2_only_where_present():
    ref = sg.plate_reference({"A": [10, 20, 40, 50], "B": [12, 22, 42], "C": [11, 21, 41, 51],
                              "D": [10, 20, 40, 50], "E": None})
    assert ref[:3] == [10.5, 20.5, 40.5] and ref[3] == 50


def test_alignment_lines_up_the_sample_across_wells():
    truth, arrs = _plate(seed=8)
    rows = sg.genotype_plate(arrs, ORDER)
    aligned, ref = sg.align_plate(arrs, rows)
    col = sg.acgt_index_for_channel(ORDER, 2)
    raw = [int(np.argmax(arrs[w][1500:, col])) + 1500 for w in aligned if truth[w] == "hom1"]
    lined = [int(np.argmax(aligned[w][1500:, col])) + 1500 for w in aligned if truth[w] == "hom1"]
    assert np.std(raw) > 50                                # capillaries drift ~100 scans
    assert np.std(lined) < 4                               # one plate axis
    assert abs(np.median(lined) - (ref[0] - 12)) < 4       # beside the reference Homo1


def test_failed_pcr_plate_is_all_no_calls():
    """Standard and dye front in every well, no product anywhere: the
    standard is found without the sample and nothing is called."""
    truth, arrs = _plate(seed=12, genotypes=["none"] * 96)
    # the unused primers carry the sample's dye: the tallest peaks of the plate
    col = sg.acgt_index_for_channel(ORDER, 2)
    t = np.arange(N, dtype=float)
    for a in arrs.values():
        a[:, col] += _peak(t, 1580, 30000.0) + _peak(t, 1600, 20000.0)
    rows = sg.genotype_plate(arrs, ORDER)
    assert "no sample product" in next(iter(rows.values()))["plate_note"]
    assert all(r["call"] == "no-call" for r in rows.values())
    assert sum(bool(r["std_scans"]) for r in rows.values()) >= 90


def test_a_placement_far_from_the_plate_is_placed_again():
    """A well whose bands fit the spacing on the dye front as well as on the
    standard is placed where the rest of the plate has its standard."""
    truth, arrs = _plate(seed=13)
    rows = sg.genotype_plate(arrs, ORDER)
    h1 = np.array([int(r["std_scans"].split("/")[0]) for r in rows.values() if r["std_scans"]])
    assert np.all(np.abs(h1 - np.median(h1)) <= sg.POSITION_WINDOW)


def test_a_well_without_its_standard_is_not_called():
    """Per's "no STD": product but (almost) no standard -> no call; a weak
    standard keeps the call and flags it."""
    truth, arrs = _plate(seed=14)
    col = sg.acgt_index_for_channel(ORDER, 3)
    rng = np.random.default_rng(14)
    gone, weak = "A01", "B01"                    # both hom1 wells
    for w, k in ((gone, 0.002), (weak, 0.12)):
        a = arrs[w]
        base = np.median(a[:, col])
        a[:, col] = base + (a[:, col] - base) * k + rng.normal(0, 5, len(a))   # same noise
    rows = sg.genotype_plate(arrs, ORDER)
    assert rows[gone]["call"] == "no-call" and "no internal standard" in rows[gone]["reason"]
    assert rows[weak]["call"] == "hom1" and "weak-std" in rows[weak]["flags"]
    assert all(0.5 < rows[w]["std_rel"] < 2 for w in ("C01", "D01", "E01"))


# ------------------------------------------------- template-placed assays (REV3L)
def _rev3l_well(rng, genotype, product=8000.0, std_h=1500.0):
    """A REV3L #672/#673-like well: NED standard on Ch3 with the long gap no
    longer than the first (215/210/95), Homo1 at ~2900; FAM sample on Ch2,
    11 scans ahead; and a decoy on Ch3 in the primer region (~2200) with the
    same spacing, which a plate vote can take for the standard."""
    t = np.arange(N, dtype=float)
    tpl_gaps = np.array([215.0, 210.0, 95.0]) * rng.normal(1.0, 0.04, 3)
    pos = rng.uniform(2860, 2960) + np.concatenate([[0], np.cumsum(tpl_gaps)])
    std = sum(_peak(t, p, std_h * rng.uniform(0.85, 1.15)) for p in pos)
    decoy = sum(_peak(t, p, 2.0 * std_h, w=6) for p in 2150 + np.concatenate([[0], np.cumsum(tpl_gaps)]) * 0.55)
    sp = pos - 11
    g1 = sp[1] - sp[0]
    samp = np.zeros(N)
    if genotype in ("hom1", "het"):
        samp += _peak(t, sp[0], product)
    if genotype in ("hom2", "het", "het23"):
        samp += _peak(t, sp[1], product)
    if genotype == "het23":
        samp += _peak(t, sp[1] + 0.4 * g1, product)
    if genotype in ("het", "het23"):
        samp += _peak(t, sp[2], 0.5 * product) + _peak(t, sp[3], 0.5 * product)
    primers = sum(_peak(t, 2050 + 40 * k, 6000) for k in range(4))
    a = np.zeros((N, 4))
    col = {ch: sg.acgt_index_for_channel(ORDER, ch) for ch in (1, 2, 3, 4)}
    a[:, col[2]] = samp + primers + 0.05 * std          # the standard bleeds into Ch2
    a[:, col[3]] = std + decoy
    a[:, col[1]] = 0.5 * samp
    a += 100 + rng.normal(0, 5, a.shape)
    return a


def _rev3l_plate(seed=3):
    rng = np.random.default_rng(seed)
    gts = ["hom2"] * 60 + ["het"] * 20 + ["hom1"] * 4 + ["het23"] * 4 + ["none"] * 8
    wells = [f"{r}{c:02d}" for c in range(1, 13) for r in "ABCDEFGH"]
    return dict(zip(wells, gts)), {w: _rev3l_well(rng, g) for w, g in zip(wells, gts)}


def test_template_places_the_standard_past_a_primer_decoy():
    truth, arrs = _rev3l_plate()
    rows = sg.genotype_plate(arrs, ORDER, template="REV3L_672")
    note = next(iter(rows.values()))["plate_note"]
    assert "template REV3L_672" in note and "standard on Ch3, sample on Ch2" in note
    h1 = [int(r["std_scans"].split("/")[0]) for r in rows.values() if r["std_scans"]]
    assert len(h1) >= 90 and min(h1) > 2700          # never on the primer decoy at ~2150
    got = {w: rows[w]["call"] for w in truth}
    for w, gt in truth.items():
        if gt in ("hom1", "hom2", "het"):
            assert got[w] == gt, (w, gt, rows[w])


def test_no_product_well_is_not_called_from_the_standards_crosstalk():
    truth, arrs = _rev3l_plate()
    rows = sg.genotype_plate(arrs, ORDER, template="REV3L_672")
    for w, gt in truth.items():
        if gt == "none":
            assert rows[w]["call"] == "no-call", rows[w]
            assert rows[w]["genotype"] == ""


def test_allele_beyond_homo2_is_named_3():
    truth, arrs = _rev3l_plate()
    rows = sg.genotype_plate(arrs, ORDER, template="REV3L_672")
    for w, gt in truth.items():
        want = {"hom2": "2", "hom1": "1", "het": "1/2", "het23": "2/3"}.get(gt)
        if want:
            assert rows[w]["genotype"] == want, (w, gt, rows[w])


def test_known_allele_is_named_from_the_templates_ladder():
    """With the allele's position on the template (Per's numbering is the
    assay's, not the plate's), the extra homoduplex is that allele; at a
    position matching no known allele it is flagged and left out."""
    import ctce_standard as cs
    truth, arrs = _rev3l_plate()
    base = cs.TEMPLATES["REV3L_672"]
    # the synthetic extra runs 0.4 Homo1->Homo2 gaps past Homo2: (1.4 * 215) / 520 of the span
    at = cs.Template(base.shares, base.span, window=base.window, channels=base.channels,
                     alleles=(("4", 0.58),))
    off = cs.Template(base.shares, base.span, window=base.window, channels=base.channels,
                      alleles=(("4", 0.85),))
    rows_at = sg.genotype_plate(arrs, ORDER, template=at)
    rows_off = sg.genotype_plate(arrs, ORDER, template=off)
    for w, gt in truth.items():
        if gt == "het23":
            assert rows_at[w]["genotype"] == "2/4", rows_at[w]
            assert rows_off[w]["genotype"] == "2", rows_off[w]
            assert "matches no known allele" in rows_off[w]["flags"]


def test_strong_product_is_called_beside_a_stronger_standard():
    """A plate with a very strong standard: product clearly there (far over
    PRODUCT_SURE_SIGMA x noise) but under twice the standard's band is still
    called; without the rescue it would be "no product"."""
    rng = np.random.default_rng(7)
    gts = ["hom2"] * 60 + ["het"] * 36
    wells = [f"{r}{c:02d}" for c in range(1, 13) for r in "ABCDEFGH"]
    arrs = {w: _rev3l_well(rng, g, product=8000.0, std_h=6000.0) for w, g in zip(wells, gts)}
    rows = sg.genotype_plate(arrs, ORDER, template="REV3L_672")
    got = [rows[w]["call"] == g for w, g in zip(wells, gts)]
    assert sum(got) >= 90, [rows[w]["reason"] for w in wells if rows[w]["call"] == "no-call"][:3]
    old = sg.PRODUCT_SURE_SIGMA
    try:
        sg.PRODUCT_SURE_SIGMA = float("inf")
        rows = sg.genotype_plate(arrs, ORDER, template="REV3L_672")
        assert sum(r["call"] == "no-call" for r in rows.values()) >= 80
    finally:
        sg.PRODUCT_SURE_SIGMA = old


def test_new_allele_needs_its_heteroduplexes():
    """Per: a peak at allele 4's place is a 2/4 only with the 2/4
    heteroduplexes; without them it is most likely ssDNA, flagged, not called."""
    import ctce_standard as cs
    truth, arrs = _rev3l_plate()
    base = cs.TEMPLATES["REV3L_672"]
    tpl = cs.Template(base.shares, base.span, window=base.window, channels=base.channels,
                      alleles=(("4", 0.58),), het_pairs=(("2/4", ((1.12, 1.18), (1.27, 1.33))),))
    rows = sg.genotype_plate(arrs, ORDER, template=tpl)
    w = next(k for k, g in truth.items() if g == "het23")
    assert rows[w]["genotype"] == "2", rows[w]
    assert "without its heteroduplexes" in rows[w]["flags"]
    h = [int(x) for x in rows[w]["std_scans"].split("/")]
    t = np.arange(N, dtype=float)
    col = sg.acgt_index_for_channel(ORDER, 2)
    for p in (1.15, 1.30):
        arrs[w][:, col] += _peak(t, h[0] - 11 + p * (h[3] - h[0]), 4000.0)
    rows = sg.genotype_plate(arrs, ORDER, template=tpl)
    assert rows[w]["genotype"] == "2/4", rows[w]


def test_only_a_new_allele_is_a_no_call():
    """A well whose tallest homoduplex is a new allele, with no Homo1/Homo2
    homoduplex of note, points to a misplaced standard, not a homozygous
    new allele (130309 Run07 F08)."""
    import ctce_standard as cs
    truth, arrs = _rev3l_plate()
    base = cs.TEMPLATES["REV3L_672"]
    tpl = cs.Template(base.shares, base.span, window=base.window, channels=base.channels,
                      alleles=(("4", 0.58),))
    rows = sg.genotype_plate(arrs, ORDER, template=tpl)
    w = next(k for k, g in truth.items() if g == "hom2")
    h = [int(x) for x in rows[w]["std_scans"].split("/")]
    t = np.arange(N, dtype=float)
    arrs[w][:, sg.acgt_index_for_channel(ORDER, 2)] += _peak(t, h[0] - 11 + 0.58 * (h[3] - h[0]), 40000.0)
    rows = sg.genotype_plate(arrs, ORDER, template=tpl)
    assert rows[w]["call"] == "no-call" and rows[w]["genotype"] == "", rows[w]
    assert "standard misplaced" in rows[w]["reason"]


def _std_trace(t, pos, hs, seed=5):
    rng = np.random.default_rng(seed)
    return sum(_peak(t, p, h) for p, h in zip(pos, hs)) + 100.0 + rng.normal(0, 5, len(t))


def test_a_het_sample_anchors_all_four_bands():
    """The sample of a het mirrors the standard's four bands anchor_lag scans
    early; that settles a Homo1 the standard alone leaves to a taller decoy."""
    import ctce_standard as cs
    tpl = cs.TEMPLATES["REV3L_672"]
    t = np.arange(N, dtype=float)
    true = [2900, 3115, 3325, 3420]
    y = _std_trace(t, true + [2870], [900, 1500, 1500, 1500, 1500])   # weaker Homo1, taller decoy
    assert cs.place(y, tpl).scans[0] == 2870                         # the standard alone is fooled
    s = _std_trace(t, [p - 11 for p in true], [8000, 8000, 3000, 3000], seed=6)
    s += sum(_peak(t, 2050 + 40 * k, 4000) for k in range(4))       # primer peaks
    pk = cs.sample_peaks(s)
    p = cs.place(y, tpl, anchors=(pk, int(pk[np.argmax(s[pk])])))
    assert p.scans == true


def test_tallest_sample_peak_is_never_a_heteroduplex_anchor():
    import ctce_standard as cs
    tpl = cs.TEMPLATES["REV3L_672"]
    t = np.arange(N, dtype=float)
    true = [2900, 3115, 3325, 3420]
    y = _std_trace(t, true, [1500] * 4)
    s = _std_trace(t, [true[1] - 11], [8000], seed=7)              # a hom2 sample
    pk = cs.sample_peaks(s)
    p = cs.place(y, tpl, anchors=(pk, int(pk[0])))
    assert p.scans == true


def test_marks_find_a_standard_of_unequal_bands():
    """A standard made from a pool (one allele rare) or from several variants
    mixed has bands of very different heights; the plate vote wants them
    about equal.  The operator's marks in a few wells give the spacing."""
    rng = np.random.default_rng(21)
    gts = ["hom1"] * 30 + ["hom2"] * 30 + ["het"] * 30 + ["none"] * 6
    wells = [f"{r}{c:02d}" for c in range(1, 13) for r in "ABCDEFGH"]
    truth, arrs, pos = {}, {}, {}
    for w, gt in zip(wells, gts):
        out = []
        truth[w] = gt
        arrs[w] = _well(rng, gt, std_rel=(1.0, 0.12, 0.5, 0.5), pos_out=out)
        pos[w] = tuple(out[0])
    marks = {w: pos[w] for w in wells[:8]}
    rows = sg.genotype_plate(arrs, ORDER, marks=marks)
    assert "from your marks in 8 wells" in next(iter(rows.values()))["plate_note"]
    for w in marks:
        assert rows[w]["std_scans"] == "/".join(str(x) for x in marks[w])
    assert len(_agree(truth, rows)) <= 2
    assert len(_agree(truth, sg.genotype_plate(arrs, ORDER, marks={}))) > 20   # the vote: 53 wrong


def test_an_extra_homoduplex_is_flagged_not_called():
    """Plate vote: a homoduplex between Homo2 and the heteroduplexes may be
    a new allele or single-stranded DNA; it is flagged, the call stays."""
    rng = np.random.default_rng(5)
    gts = ["hom2"] * 96
    arrs = {f"{r}{c:02d}": _well(rng, gt, extra=0.4 if (r, c) == ("C", 3) else 0.0)
            for (c, r), gt in zip([(c, r) for c in range(1, 13) for r in "ABCDEFGH"], gts)}
    rows = sg.genotype_plate(arrs, ORDER)
    assert rows["C03"]["call"] == "hom2"
    assert "possible new allele" in rows["C03"]["flags"]
    assert sum("possible new allele" in r["flags"] for r in rows.values()) == 1


def test_a_sample_peak_on_no_band_is_no_call():
    """MIT149 P1F14 A11: the standard placed one band along, the sample's
    peak on none of the bands, noise read as a 1/2: no call instead."""
    s = np.zeros(4000)
    s[2616] = 6000.0
    row = {"call": "het", "homo1": 66.0, "homo2": 24.0, "hetero": "30.0/52.0", "flags": ""}
    out = {"A11": row}
    ps = sg.PlateStandard(sample_col=1, is_col=2, gaps=np.array([75.0, 187.0, 95.0]),
                          wells_agree=50, wells_total=96, offset=-14.0)
    sg._misplaced(out, {"A11": [2517, 2588, 2770, 2872]}, {"A11": (s, 1.0, 6000.0)}, ps, 12)
    assert row["call"] == "no-call" and "standard misplaced" in row["reason"]
    row2 = dict(row, call="het", reason="")
    sg._misplaced({"A11": row2}, {"A11": [2588, 2631, 2770, 2872]}, {"A11": (s, 1.0, 6000.0)}, ps, 12)
    assert row2["call"] == "het"                 # on HOM2 (2631 - 14): a band
