"""ctce_engine: naming, measuring and the mass-action fraction; the
exported model; the review window's verdict store."""
import math

import numpy as np
import pytest

import ctce_duplex as D
import ctce_engine as E


def _pk(scan, height, area=None):
    return dict(scan=scan, height=height, net_height=height, area=area or height)


def _mass(pA, pB, layout, c=1e6):
    """Peaks with the areas mass action gives (hidden homoduplexes under wt)."""
    P = {"wt": 1 - pA - pB, "A": pA, "B": pB}
    shown = {D.parse_role(r)[0] for _, r in layout}
    out = []
    for scan, role in layout:
        d, s = D.parse_role(role)
        a, b = d.split("/")
        area = c * P[a] * P[b] * (2 if s == 3 else 1)
        if d == "wt/wt":
            area += c * sum(P[x] ** 2 for x in "AB" if P[x] and f"{x}/{x}" not in shown)
        out.append(dict(scan=scan, height=area / 4, net_height=area / 4, area=area, truth=role))
    return out


CASES = {
    "one mutant, 3 peaks": (0.05, 0, [(100, "wt/wt"), (160, "wt/A:1"), (180, "wt/A:2")]),
    "one mutant, 4 peaks": (0.3, 0, [(90, "A/A"), (100, "wt/wt"), (160, "wt/A:1"), (180, "wt/A:2")]),
    "destabilising homo after wt": (0.3, 0, [(100, "wt/wt"), (115, "A/A"), (160, "wt/A:1"),
                                             (180, "wt/A:2")]),
    "two mutants, 5 peaks": (0.06, 0.03, [(100, "wt/wt"), (150, "wt/A:1"), (165, "wt/B:1"),
                                          (175, "wt/A:2"), (190, "wt/B:2")]),
    "two mutants, 9 peaks": (0.3, 0.2, [(85, "B/B"), (92, "A/A"), (100, "wt/wt"), (150, "wt/A:1"),
                                        (160, "wt/B:1"), (170, "wt/A:2"), (180, "wt/B:2"),
                                        (200, "A/B:1"), (215, "A/B:2")]),
}


@pytest.mark.parametrize("name", list(CASES))
def test_peaks_are_named_by_mass_action(name):
    pA, pB, layout = CASES[name]
    ps, f = D.name_peaks(_mass(pA, pB, layout))
    assert [p["role"] for p in ps] == [p["truth"] for p in ps]
    assert f["fractions"]["A"] == pytest.approx(pA, abs=1e-4)
    assert f["fractions"].get("B", 0.0) == pytest.approx(pB, abs=1e-4)


def test_one_peak_is_wild_type_and_operator_roles_are_kept():
    assert [p["role"] for p in D.name_peaks([_pk(100, 50)])[0]] == ["wt/wt"]
    pk = _mass(0.06, 0.03, CASES["two mutants, 5 peaks"][2])
    # the operator says the 150/175 pair is B: the fit must follow
    ps, f = D.name_peaks(pk, fixed={150: "wt/B:1"})
    by = {p["scan"]: p["role"] for p in ps}
    assert by[150] == "wt/B:1" and by[175] == "wt/B:2" and by[165] == "wt/A:1"
    assert f["fractions"]["B"] == pytest.approx(0.06, abs=1e-4)


@pytest.mark.parametrize("p", [0.02, 0.1, 0.3])
def test_mutant_fraction_inverts_mass_action(p):
    wt, homo, het = (1 - p) ** 2, p ** 2, p * (1 - p)
    resolved = [D.set_role(dict(area=wt), "wt/wt", 0), D.set_role(dict(area=homo), "A/A", 0),
                D.set_role(dict(area=het), "wt/A", 1), D.set_role(dict(area=het), "wt/A", 2)]
    assert E.mutant_fraction(resolved) == pytest.approx(p, rel=1e-4)
    hidden = [D.set_role(dict(area=wt + homo), "wt/wt", 0), D.set_role(dict(area=het), "wt/A", 1),
              D.set_role(dict(area=het), "wt/A", 2)]
    assert E.mutant_fraction(hidden) == pytest.approx(p, rel=1e-4)


def test_checks_flag_unequal_heteroduplexes_and_mass_action():
    def pk(role, area):
        d, s = D.parse_role(role)
        return D.set_role(dict(area=area, height=area, net_height=area), d, s)
    good = [pk("wt/wt", 0.81), pk("A/A", 0.01), pk("wt/A:1", 0.09), pk("wt/A:2", 0.09)]
    assert D.checks(good) == []
    bad = [pk("wt/wt", 0.81), pk("A/A", 0.2), pk("wt/A:1", 0.09), pk("wt/A:2", 0.02)]
    msgs = " ".join(D.checks(bad))
    assert "unequal" in msgs and "mass action" in msgs


def _trace(peaks, n=1200):
    x = np.arange(n, dtype=float)
    ys = np.zeros(n)
    for c, h in peaks:
        ys += h * np.exp(-0.5 * ((x - c) / 2.5) ** 2)
    A = np.zeros((n, 4))
    A[:, 2] = ys
    return dict(ys=ys, raw=ys.copy(), A=A, m=400, H=float(ys[400]), sat=False,
                Amain=float(ys[390:411].sum()))


def test_measure_and_snap_on_a_synthetic_trace():
    t = _trace([(400, 10000), (480, 300), (520, 300)])
    assert E.snap(t, 483) == 480
    a, b = E.measure_peak(t, 480), E.measure_peak(t, 520)
    assert a["area"] == pytest.approx(b["area"], rel=0.02)
    assert a["area"] == pytest.approx(300 * 2.5 * math.sqrt(2 * math.pi), rel=0.25)
    assert E.measure_peak(t, 401)["main"]
    peaks = E.peaks_from_scans(t, [399, 482, 519, 521])     # double click on het 2
    assert [p["role"] for p in peaks] == ["wt/wt", "wt/A:1", "wt/A:2"]


def test_exported_model_matches_scikit_learn(tmp_path):
    sk = pytest.importorskip("sklearn.ensemble")
    rng = np.random.default_rng(0)
    X = rng.normal(size=(400, len(E.FEATURES)))
    y = (X[:, 0] + 0.5 * X[:, 3] > 0.3).astype(int)
    clf = sk.HistGradientBoostingClassifier(max_iter=40).fit(X, y)
    E.export_model(clf, E.FEATURES, tmp_path / "m.npz")
    m = E.TreeModel(tmp_path / "m.npz")
    assert np.allclose(m.predict(X), clf.predict_proba(X)[:, 1])


def test_shipped_model_loads():
    m = E.default_model()
    assert m is not None and m.features == E.FEATURES


# --------------------------------------------------------------------------- #
# colour: ladder, spikes and another dye are marked, not taken as sample
# --------------------------------------------------------------------------- #
def _g(x, c, h, w):
    return h * np.exp(-0.5 * ((x - c) / w) ** 2)


def _colour_run(n_wells=16, ladder=False):
    """Wells whose sample (Ch2) puts 15 % / 1 % / 2 % into Ch1 / Ch3 / Ch4."""
    x = np.arange(3000, dtype=float)
    fam = np.array([0.15, 1.0, 0.01, 0.02])
    T = {}
    for i in range(n_wells):
        s = _g(x, 1000, 30000, 5) + _g(x, 1200, 4000, 5)
        A = np.outer(s, fam)
        if ladder:                                   # ET-ROX: Ch1, with 25 % in Ch2
            for c in (600, 800, 1500, 1700):
                lp = _g(x, c, 6000, 4)
                A[:, 0] += lp
                A[:, 1] += 0.25 * lp
        A[:, 3] += _g(x, 2000, 20000, 6)             # a standard in Ch4 ...
        A[:, 1] += 0.02 * _g(x, 2000, 20000, 6)      # ... leaking 2 % into Ch2
        A[:, 3] += _g(x, 1400, 20000, 6)             # a standard peak under a sample peak
        A[:, 1] += _g(x, 1400, 3000, 5)
        A[1600:1602, 1] += 3000                      # a 2-scan spike, far too much Ch4
        A[1600:1602, 3] += 6000
        T[f"A{i + 1:02d}"] = dict(A=A, raw=A[:, 1].copy() + 100, ys=A[:, 1].copy(), m=1000)
    return T


def test_colour_marks_spike_and_standard_bleed_but_keeps_sample():
    T = _colour_run()
    st = dict(fam=E.fam_colour(T), bleed_in=E.dye_bleed(T), ladder=E.find_ladder(T, E.fam_colour(T)))
    assert st["fam"][2] == pytest.approx(0.01, abs=0.005) and st["fam"][3] == pytest.approx(0.02, abs=0.01)
    assert st["bleed_in"][3] == pytest.approx(0.02, abs=0.01)
    assert not st["ladder"]
    t = T["A01"]
    assert E.classify_peak(t, st, 1200) is None            # a plain sample peak
    assert E.classify_peak(t, st, 1600) == "spike"
    assert E.classify_peak(t, st, 2000) == "dye Ch4"       # the standard's own bleed
    assert E.classify_peak(t, st, 1400) is None            # sample sitting on the standard


def test_ladder_found_and_marked():
    T = _colour_run(ladder=True)
    fam = E.fam_colour(T)
    st = dict(fam=fam, bleed_in=E.dye_bleed(T), ladder=E.find_ladder(T, fam))
    assert st["ladder"]
    assert E.classify_peak(T["A01"], st, 801) == "ladder"
    assert E.classify_peak(T["A01"], st, 1200) is None


# --------------------------------------------------------------------------- #
# retraining on review verdicts
# --------------------------------------------------------------------------- #
def test_review_labels_and_rows():
    import ctce_retrain as RT
    feats = {k: 0.1 for k in E.FEATURES}
    het = [dict(duplex="wt/wt"), dict(duplex="wt/A")]
    wt = [dict(duplex="wt/wt")]
    runs = [{"run": "R1", "wells": {
        "A01": {"ctce_review": dict(verdict="correct", engine=dict(peaks=het, features=feats, call="mutant"))},
        "A02": {"ctce_review": dict(verdict="wrong", peaks=wt, engine=dict(peaks=het, features=feats, call="mutant"))},
        "A03": {"ctce_review": dict(verdict="bad_pcr", engine=dict(peaks=wt, features=feats))},
        "A04": {"ctce_review": dict(verdict="correct", engine=dict(peaks=wt, features={}, call="wild type"))},
        "A05": {"marks": [1, 2]}}}]
    rows = RT.reviewed_rows(runs)
    assert [(r["well"], r["y"]) for r in rows] == [("A01", 1), ("A02", 0)]
    assert len(rows[0]["x"]) == len(E.FEATURES)
    assert RT.label_of(dict(verdict="unsure")) is None


def test_no_product_on_a_mostly_empty_plate():
    # 80 empty wells (~100 counts) and 16 with product: the median is taken over
    # the wells with product, so the empty ones are no product
    hs = [100.0] * 80 + [30000.0] * 16
    med = E._product_median(hs)
    assert med == 30000.0
    assert E.is_no_product(100.0, med) and E.is_no_product(2000.0, med)
    assert not E.is_no_product(5000.0, med)
    # a weak but even plate keeps its wells
    weak = [800.0] * 96
    assert not E.is_no_product(800.0, E._product_median(weak))
    assert E.is_no_product(250.0, E._product_median(weak))       # under the floor


def test_a_click_snaps_to_the_nearest_peak_not_the_tallest():
    x = np.arange(200, dtype=float)
    ys = 8000 * np.exp(-0.5 * ((x - 100) / 2) ** 2) + 6600 * np.exp(-0.5 * ((x - 107) / 2) ** 2)
    t = dict(ys=ys, m=10, sat=False)
    assert E.snap(t, 106) == 107 and E.snap(t, 109) == 107      # the smaller peak 7 scans away
    assert E.snap(t, 101) == 100
    assert E.nearest_apex(np.zeros(50), 20, 6) in range(14, 27)   # flat: somewhere in reach


def test_a_mutant_homoduplex_beside_the_wild_type_is_not_a_merged_pair():
    def pk(s, a):
        return dict(scan=s, height=a / 4, net_height=a / 4, area=a)
    for het in (55, 15, 5):        # heteroduplexes as mass action says, and much weaker
        ps, _ = D.name_peaks([pk(1000, 100), pk(1012, 30), pk(1100, het), pk(1115, het)])
        assert [D.label(p, True) for p in ps] == ["wild type", "homo A", "het wt·A 1", "het wt·A 2"]
    # two heteroduplex pairs, no homoduplex: both pairs (the E12 case)
    ps, _ = D.name_peaks([pk(3024, 234919), pk(3146, 24695), pk(3161, 19517), pk(3168, 16000), pk(3179, 18000)])
    assert [D.label(p, True) for p in ps][1:] == ["het wt·A 1", "het wt·A 2", "het wt·B 1", "het wt·B 2"]


def test_low_product_is_never_called_mutant():
    assert E._call(0.95, False, 3000.0) == "low product"
    assert E._call(0.95, False, 20000.0) == "mutant"
    assert E._call(0.95, True, 100.0) == "no product"
    assert E._call(0.1, False, None) == "wild type"
