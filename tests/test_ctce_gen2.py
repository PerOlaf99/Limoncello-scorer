"""Gen-2 CTCE engine: the internal standard as a ruler (synthetic plates)."""
import numpy as np
import pytest

import ctce_gen2 as G

OPTICS = {"application": "Genotyping", "chemistry": "GT DyeSet2 (ET-ROX;FAM;NED;HEX)",
          "laser_mode": "Green And Blue", "beamsplitters": ["540DRLP", "570DRLP"],
          "dyes": ["ET-ROX", "FAM", "NED", "HEX"], "bases": ["", "", "", ""],
          "filters": ["610DF20", "520DF20", "580DF20", "555DF20"]}

BANDS = [2200.0, 2260.0, 2440.0, 2550.0]   # standard, at capillary speed 1
DYE = -11.0                                 # the sample runs this far ahead of its band
N = 3600


def _g(x, c, h, w):
    return h * np.exp(-0.5 * ((x - c) / w) ** 2)


def _well(species, rng, b, c, novel=None, primer=True):
    """species: share of [mut homo (S1), wt (S2), het1 (S3), het2 (S4)];
    capillary: x = c + b * u."""
    x = np.arange(N, dtype=float)
    pos = lambda u: c + b * u                                       # noqa: E731
    sample = np.zeros(N)
    total = 400000.0
    for share, u in zip(species, BANDS):
        if share > 0:
            area = total * share
            h = area / (5 * np.sqrt(2 * np.pi))
            sample += _g(x, pos(u + DYE), h, 5) + _g(x, pos(u + DYE) + 16, 0.25 * h, 5)  # + stutter
    if novel is not None:                                # a variant the standard lacks
        u, share = novel
        sample += _g(x, pos(u + DYE), total * share / (5 * np.sqrt(2 * np.pi)), 5)
    if primer:
        sample += _g(x, pos(2120) + rng.normal(0, 15), 8000, 14)    # wide, does not melt
    std = sum(_g(x, pos(u), 2500, 4) + _g(x, pos(u) + 15, 900, 4) for u in BANDS)
    A = np.zeros((N, 4))
    A[:, 1] = sample + 0.02 * std
    A[:, 0] = 0.2 * sample
    A[:, 2] = std + 0.005 * sample
    A[:, 3] = 0.5 * std + 0.01 * sample
    A += rng.normal(0, 8, A.shape)
    raw = A[:, 1].copy()
    return dict(raw=raw, A=A, ys=A[:, 1].copy(), col=1, optics=OPTICS, path="")


GENOTYPES = {
    "wt": [0, 1, 0, 0],
    "hom": [1, 0, 0, 0],
    "het": [0.25, 0.25, 0.25, 0.25],
    "low": [0.01, 0.81, 0.09, 0.09],          # 10 % mutant allele by mass action
}


def _plate(seed=1, layout=None, novel_wells=()):
    rng = np.random.default_rng(seed)
    layout = layout or (["wt"] * 40 + ["het"] * 30 + ["hom"] * 10 + ["low"] * 16)
    T = {}
    for i, gt in enumerate(layout):
        w = f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}"
        b = rng.uniform(0.94, 1.08)
        c = rng.uniform(-60, 60) + 2200 * (1 - b)        # stretch about the bands
        nov = (2330.0, 0.3) if w in novel_wells else None
        T[w] = _well(GENOTYPES[gt], rng, b, c, novel=nov)
        T[w]["_gt"] = gt
    return T


@pytest.fixture(scope="module")
def plate():
    T = _plate(novel_wells=("H05",))
    pm = G.plate_model(T, [3, 4])
    tots = [t["_g2"]["total"] for t in T.values() if t["_g2"].get("ok")]
    calls = {w: G.well_call(t["_g2"], pm, float(np.median(tots))) for w, t in T.items()}
    return T, pm, calls


def test_mapping_is_piecewise_linear_and_invertible():
    m = G.Mapping(np.array([100.0, 200.0, 400.0]), np.array([1000.0, 1100.0, 1300.0]))
    xs = np.array([50.0, 150.0, 300.0, 500.0])
    assert np.allclose(m(xs), [950, 1050, 1200, 1400])
    assert np.allclose(m.inverse(m(xs)), xs)


def test_ruler_finds_the_bands_and_the_dye_offset(plate):
    T, pm, _ = plate
    assert len(pm.bands) == 4
    gaps = np.diff(pm.bands)
    assert np.allclose(gaps / gaps.sum(), np.diff(BANDS) / np.ptp(BANDS), atol=0.02)
    assert pm.dye_shift == pytest.approx(DYE, abs=2.5)
    assert len(pm.maps) >= 90


def test_species_coelute_and_roles_follow_the_plate(plate):
    T, pm, _ = plate
    named = [sp for sp in pm.species if sp["band"] is not None]
    assert [sp["band"] for sp in named] == [1, 2, 3, 4]
    kinds = {sp["band"]: sp["kind"] for sp in named}
    assert kinds == {1: "homo", 2: "wt", 3: "hetero", 4: "hetero"}


def test_calls_and_fractions(plate):
    T, pm, calls = plate
    want = {"wt": "wild type", "hom": "homozygous mutant", "het": "mutant", "low": "mutant"}
    wrong = [(w, T[w]["_gt"], calls[w]["call"]) for w in T
             if w != "H05" and calls[w]["call"] != want[T[w]["_gt"]]]
    assert not wrong
    het = [calls[w]["fraction"] for w in T if T[w]["_gt"] == "het"]
    low = [calls[w]["fraction"] for w in T if T[w]["_gt"] == "low" and w != "H05"]
    assert np.median(het) == pytest.approx(0.5, abs=0.05)
    assert np.median(low) == pytest.approx(0.10, abs=0.04)


def test_a_variant_the_standard_lacks_is_novel(plate):
    T, pm, calls = plate
    # one well is too few to make a plate species; a plate with several is
    T2 = _plate(seed=2, novel_wells=("A01", "A02", "A03", "A04", "B01"))
    pm2 = G.plate_model(T2, [3, 4])
    nov = [sp for sp in pm2.species if sp["band"] is None]
    # its place between the flanking bands, as the papers measure it
    want = (2330.0 - BANDS[1]) / (BANDS[2] - BANDS[1])
    assert len(nov) == 1 and nov[0]["name"].startswith("novel S2+")
    assert float(nov[0]["name"].split("+")[1]) == pytest.approx(want, abs=0.03)
    tots = [t["_g2"]["total"] for t in T2.values() if t["_g2"].get("ok")]
    c = G.well_call(T2["A01"]["_g2"], pm2, float(np.median(tots)))
    assert c["call"] == "novel variant"


def test_stutter_and_primer_are_not_species(plate):
    T, pm, _ = plate
    # four duplexes only: no species for the stutter behind each, none for the
    # wide primer peak, none for the single well with a novel variant
    assert len(pm.species) == 4
    us = [sp["u"] for sp in pm.species]
    assert all(np.diff(us) > 30)


def test_no_standard_on_the_card_means_no_call(monkeypatch):
    import optics_card as OC
    monkeypatch.setattr(OC, "load", lambda folder, recompute=False: {"measured": {"laser": "blue only"}})
    chs, why = G.standard_from_card("x")
    assert chs is None and "blue only" in why
    monkeypatch.setattr(OC, "load", lambda folder, recompute=False:
                        {"measured": {"laser": "green and blue", "standard_channel": 4}})
    assert G.standard_from_card("x")[0] == [3, 4]


def test_review_view_names_peaks_by_the_ruler_not_by_height():
    T = _plate(seed=3)
    pm, res, why = G.review_run("x", channels=[3, 4], T=T)
    assert pm is not None and not why and len(res) == len(T)
    het = next(w for w in T if T[w]["_gt"] == "het")
    r = res[het]
    kinds = sorted(p["kind"] for p in r["peaks"])
    assert kinds == ["hetero", "hetero", "homo", "wt"]
    tr = r["_trace"]
    # a tick per band, where the co-eluting sample peaks are
    assert [t["name"] for t in tr["ticks"]] == ["S1", "S2", "S3", "S4"]
    for p in r["peaks"]:
        assert min(abs(t["scan"] - p["scan"]) for t in tr["ticks"]) <= G.COELUTE + 3
    # clicks: the same peaks are named by where they sit, whatever their
    # heights; a click between bands is a novel peak
    scans = [p["scan"] for p in r["peaks"]]
    s2, s3 = tr["ticks"][1]["scan"], tr["ticks"][2]["scan"]
    mid = int((s2 + s3) / 2)
    named = G.peaks_from_scans(pm, tr, scans)
    assert [p["role"] for p in named] == [p["role"] for p in sorted(r["peaks"], key=lambda q: q["scan"])]
    assert G.mutant_fraction(named) == pytest.approx(r["fraction"], abs=0.02)
    extra = [p for p in G.peaks_from_scans(pm, tr, scans + [mid]) if p["scan"] not in scans]
    assert len(extra) == 1 and extra[0]["kind"] == "novel" and extra[0]["role"].startswith("novel S2+")
    # the operator can force a role
    forced = G.peaks_from_scans(pm, tr, [scans[0]], fixed={scans[0]: pm.wt})
    assert forced[0]["kind"] == "wt"


def test_review_run_refuses_a_run_without_standard(monkeypatch):
    monkeypatch.setattr(G, "standard_from_card", lambda folder: (None, "no internal standard: blue only"))
    pm, res, why = G.review_run("x")
    assert pm is None and res == {} and "blue only" in why


def test_std_in_the_run_name_overrides_a_missed_standard(monkeypatch):
    import optics_card as OC
    monkeypatch.setattr(OC, "load", lambda folder, recompute=False:
                        {"measured": {"laser": "green and blue", "standard_channel": None}})
    assert G.standard_from_card("Testis5_3D_S14_P2F1_STD_220115Run01")[0] == [3, 4]
    assert G.standard_from_card("Testis5_3D_S1_P2F1_140115Run01")[0] is None
    monkeypatch.setattr(OC, "load", lambda folder, recompute=False: {"measured": {"laser": "blue only"}})
    assert G.standard_from_card("X_STD_Run01")[0] is None        # no green laser: nothing to see


def test_the_operators_marks_lead_the_ruler():
    """A tall primer/ssDNA cluster ahead of the standard misleads the ruler
    (one band lost); eight wells' marked bands put all four in every well."""
    rng = np.random.default_rng(3)
    T, truth = {}, {}
    x = np.arange(N, dtype=float)
    for i in range(96):
        w = f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}"
        b = rng.uniform(0.94, 1.08)
        c = rng.uniform(-60, 60) + 2200 * (1 - b)
        t = _well(GENOTYPES[["wt", "het", "low"][i % 3]], rng, b, c)
        dec = sum(_g(x, c + b * u, 6000, 4) for u in (1700, 1730, 1760, 1790, 1820, 1850))
        t["A"][:, 2] += dec
        t["A"][:, 3] += 0.5 * dec
        T[w] = t
        truth[w] = [int(round(c + b * u)) for u in BANDS]

    def right(pm):
        return sum(len(pm.bands) == 4 and np.allclose(m.inverse(pm.bands), truth[w], atol=4)
                   for w, m in pm.maps.items())
    plain = G.plate_model({w: dict(t) for w, t in T.items()}, [3, 4])
    marks = {w: truth[w] for w in list(T)[:8]}
    pm = G.plate_model({w: dict(t) for w, t in T.items()}, [3, 4], marks=marks)
    assert right(plain) == 0 and len(plain.bands) == 3
    assert len(pm.bands) == 4 and right(pm) >= 94
    assert pm.dye_shift == pytest.approx(DYE, abs=2.5)
    assert any("from your standard marks in 8 wells" in n for n in pm.notes)


def test_ruler_marks_leave_out_ladder_bands(tmp_path, monkeypatch):
    import mark_library, std_marks
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path)
    mark_library.save_run("R", {
        "A01": {"std": [[2200, "S1"], [2260, "S2"], [2440, "S3"], [2550, "S4"]]},
        "A02": {"std": [[2205, ""], [2266, ""], [2446, ""], [2557, ""]]},
        "A03": {"std": [[1500, "100"], [1800, "150"]]},
        "A04": {"std": [[2210, "S1"], [2270, "S2"]]}})
    assert std_marks.ruler_bands("R") == {"A01": (2200, 2260, 2440, 2550), "A02": (2205, 2266, 2446, 2557)}


def test_a_variant_the_standard_lacks_counts_in_your_fraction():
    """MIT149 B06 (areas from Per's peak table): a new variant dominates.  Its
    homoduplex (behind the standard's HOM3, a new HOM4) is picked by mass
    action -- hets^2 ~ 4 x reference homo x variant homo -- not by position;
    the operator can say otherwise."""
    def peaks():
        return [dict(scan=2843, kind="wt", area=11318.0),
                dict(scan=2979, kind="novel", variant="hetero", variant_said=False, area=155222.0),
                dict(scan=3132, kind="hetero", area=37239.0),
                dict(scan=3146, kind="novel", variant="hetero", variant_said=False, area=19392.0),
                dict(scan=3205, kind="novel", variant="homo", variant_said=False, area=48620.0)]
    q = peaks()
    G._variant_by_mass_action(q)
    assert {p["scan"]: p["variant"] for p in q if "variant" in p} == {2979: "homo", 3146: "hetero", 3205: "hetero"}
    tot = sum(p["area"] for p in q)
    assert G.mutant_fraction(q) == pytest.approx((155222 + 0.5 * (37239 + 19392 + 48620)) / tot)
    het = 37239 + 19392 + 48620
    assert G.mass_action_fraction(q) == pytest.approx(het / (2 * 11318) / (1 + het / (2 * 11318)))
    q = peaks()
    q[4].update(variant="homo", variant_said=True)       # the operator says 3205 is the homoduplex
    G._variant_by_mass_action(q)
    assert q[4]["variant"] == "homo" and q[1]["variant"] == "hetero"


def test_dragging_across_a_peak_marks_its_top():
    import types
    import ctce_review
    ys = np.zeros(500)
    ys[200], ys[260] = 50.0, 80.0
    view = types.SimpleNamespace(correcting=True, clicks=[], gen2=True, DRAG_MIN=4,
                                 result=lambda: {"_trace": {"ys": ys}}, _press=None)
    view._refresh_correction = lambda: None
    ax = object()
    ev = lambda x: types.SimpleNamespace(button=1, inaxes=ax, xdata=x)   # noqa: E731
    view._press = (ax, 230.0)
    ctce_review.ReviewWindow._plot_release(view, ev(280.0))           # a drag over 230-280
    assert view.clicks == [260]
    view._press = (ax, 201.0)
    ctce_review.ReviewWindow._plot_release(view, ev(201.5))           # a click snaps
    assert view.clicks == [260, 200]



def test_mass_action_fraction_needs_no_variant_homoduplex():
    """B06: the reference homoduplex small, a variant's heteroduplexes big,
    its own homoduplex unseen -- p_mut / p_ref = hets / (2 x reference)."""
    peaks = [dict(kind="wt", area=2315.0), dict(kind="novel", variant="hetero", area=31475.0),
             dict(kind="hetero", area=9813.0), dict(kind="novel", variant="hetero", area=5058.0),
             dict(kind="novel", variant="hetero", area=10559.0)]
    r = 56905.0 / (2 * 2315.0)
    assert G.mass_action_fraction(peaks) == pytest.approx(r / (1 + r))     # 92 %
    assert G.mass_action_fraction(peaks[:1]) is None


def test_add_or_edit_peaks_starts_from_the_peaks_as_they_stand():
    import types
    import ctce_review
    engine = [dict(scan=100, species=1, kind="wt"), dict(scan=180, species=3, kind="hetero"),
              dict(scan=150, species=-1, kind="novel", variant="homo", variant_said=False),
              dict(scan=210, species=-1, kind="novel", variant="hetero", variant_said=True),
              dict(scan=240, species=-1, kind="novel", variant="hetero", vid=4),
              dict(scan=300, species=-1, kind="other", artefact="spike")]
    view = types.SimpleNamespace(gen2=True, well="B06", result=lambda: {"peaks": engine})
    view.review_of = lambda w: None
    scans, fixed = ctce_review.ReviewWindow._current_peaks(view)
    assert scans == [100, 180, 150, 210, 240]                    # not the artefact
    assert fixed == {100: 1, 180: 3, 210: -3, 240: "V4:hetero"}  # names kept; 150 left to the engine
    saved = dict(verdict="wrong", peaks=[dict(scan=120), dict(scan=260)], fixed_roles=[[260, -2]])
    view.review_of = lambda w: saved                             # corrected before: from those
    assert ctce_review.ReviewWindow._current_peaks(view) == ([120, 260], {260: -2})


def test_remove_peaks_takes_out_the_nearest_and_undo_puts_it_back():
    import types
    import ctce_review
    R = ctce_review.ReviewWindow
    view = types.SimpleNamespace(correcting=True, removing=True, clicks=[100, 180, 240],
                                 fixed={180: 3}, _removed=[], REMOVE_REACH=15, gen2=True,
                                 result=lambda: {"_trace": {"ys": np.zeros(400)}}, _press=None)
    view._refresh_correction = lambda: None
    view.remove_click = lambda x: (view.clicks.remove(x), view.fixed.pop(x, None))
    ax = object()
    ev = lambda x: types.SimpleNamespace(button=1, inaxes=ax, xdata=x)   # noqa: E731
    view._press = (ax, 185.0)
    R._plot_release(view, ev(185.0))
    assert view.clicks == [100, 240] and 180 not in view.fixed
    view._press = (ax, 300.0)
    R._plot_release(view, ev(300.0))                  # nothing within reach: nothing removed
    assert view.clicks == [100, 240]
    R.undo_click(view)
    assert sorted(view.clicks) == [100, 180, 240] and view.fixed == {180: 3}
