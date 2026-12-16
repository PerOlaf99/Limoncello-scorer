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
