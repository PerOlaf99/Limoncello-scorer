"""The variant list of a fragment (ctce_variants)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ctce_pattern as P            # noqa: E402
import ctce_variants as V           # noqa: E402
import mark_library                 # noqa: E402
from test_ctce_pattern import (N, OFF7, P1, ROLES7, _g, _shares7, OPTICS)   # noqa: E402


@pytest.fixture(autouse=True)
def lib(tmp_path, monkeypatch):
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path)


def test_fragment_name_and_numbering():
    assert V.fragment_of("070619_MIT149_P1F14_STDRun01") == "P1F14"
    assert V.fragment_of("090309Run01") == "090309Run01"
    ruler = ",".join(ROLES7)
    a = V.add("070619_MIT149_P1F14_STDRun01", ruler, 3, hom_r=0.17, het_r=[0.41, 0.51], wells=["C03"])
    assert a == 4                                       # after the standard's three alleles
    b = V.add("080101_MIT150_P1F14_STDRun01", ruler, 3, hom_r=0.65, wells=["B06"])
    assert b == 5                                       # one list for the fragment, every plate
    V.add("080101_MIT150_P1F14_STDRun01", ruler, 3, hom_r=None, het_r=[0.9], wells=["B07"], vid=5)
    vs = V.variants("x_P1F14_y", ruler)
    assert [v["id"] for v in vs] == [4, 5] and vs[1]["het_r"] == [0.9]
    assert V.variants("x_P1F14_y", "HOM,HOM,HET,HET") == []      # another standard: other places
    assert V.match(vs, 0.415) == (4, "hetero") and V.match(vs, 0.3) is None


def _well(pb, pa, pc, rng, c_off=(215.0, 255.0, 325.0)):
    """A three-allele standard's plate, plus a fourth variant C the standard
    lacks: homoduplex between HOM2 and HOM3, heteroduplexes with wt."""
    x = np.arange(N, dtype=float)
    shift = rng.uniform(-150, 150)
    g = np.diff(OFF7) * rng.uniform(0.92, 1.08, len(OFF7) - 1)
    pos = list(P1 + shift + np.concatenate([[0.0], np.cumsum(g)]))
    pw = 1 - pa - pb - pc
    sample = sum(_g(x, x0, 120000.0 * s_ / 2, 4) for s_, x0 in zip(_shares7(pb, pa), pos))
    sample = sample * (pw / max(1 - pa - pb, 1e-9)) ** 2 if pc else sample
    st = lambda o: pos[0] + o * (pos[-1] - pos[0]) / OFF7[-1]        # noqa: E731
    cpos = [st(o) for o in c_off]
    for s_, x0 in zip([pc * pc, pc * pw, pc * pw], cpos):
        sample = sample + _g(x, x0, 120000.0 * s_ / 2, 4)
    std = sum(_g(x, x0, 30000.0 * s_, 4) for s_, x0 in zip(_shares7(0.15, 0.35), pos))
    A = np.zeros((N, 4))
    A[:, 1] = sample + 0.01 * std
    A[:, 0] = 0.18 * sample + 0.2 * std
    A[:, 3] = std + 0.023 * sample
    A[:, 2] = 0.1 * A[:, 3]
    A += np.random.default_rng(int(shift * 100) % 1000).normal(0, 8, A.shape)
    return dict(raw=A[:, 1].copy(), A=A, ys=A[:, 1].copy(), col=1, optics=OPTICS, path="",
                _pos=[int(round(v)) for v in pos], _c=[int(round(v)) for v in cpos])


def test_a_listed_variant_is_counted_and_found():
    rng = np.random.default_rng(5)
    T, gt = {}, {}
    for i in range(96):
        w = f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}"
        gt[w] = [(0, 0, 0), (0, 0.2, 0), (0, 0, 0.3), (0, 0, 0)][i % 4]
        T[w] = _well(*gt[w], rng)
    marks = {w: tuple(T[w]["_pos"]) for w in list(T)[:8]}
    pm, data = P.plate_model(T, [3, 4], marks=marks, roles=ROLES7)
    pm.run = "R_P9F9_Run01"
    res = P.well_results(T, pm, data)
    found = pm.found_variants
    assert len(found) == 1 and found[0]["id"] == 4              # proposed, not counted yet
    c_wells = [w for w in T if gt[w][2]]
    assert all(res[w]["fraction"] < 0.2 for w in c_wells)
    v = found[0]
    V.add(pm.run, V.ruler_of(pm), 3, hom_r=v["hom_r"], het_r=v["het_r"], wells=v["wells"], source="engine")
    res = P.well_results(T, pm, data)
    assert pm.found_variants == []
    for w in c_wells:
        assert res[w]["call"] == "mutant" and res[w]["fraction"] == pytest.approx(0.3, abs=0.06), (w, res[w]["notes"])
        assert any(n.startswith("Variants: V4") for n in res[w]["notes"])
    for w in T:
        if gt[w] == (0, 0, 0):
            assert res[w]["call"] == "wild type", (w, res[w]["notes"])


def test_a_peak_named_as_a_listed_variant():
    import ctce_gen2 as G
    rng = np.random.default_rng(5)
    T = {f"{'ABCDEFGH'[i // 12]}{i % 12 + 1:02d}": _well(0, 0, 0.3 if i % 2 else 0, rng) for i in range(96)}
    marks = {w: tuple(T[w]["_pos"]) for w in list(T)[:8]}
    pm, data = P.plate_model(T, [3, 4], marks=marks, roles=ROLES7)
    pm.run = "R_P9F9_Run01"
    res = P.well_results(T, pm, data)
    w = "A02"
    tr = res[w]["_trace"]
    x = int(round(T[w]["_c"][0] + data["off"]))
    q = G.peaks_from_scans(pm, tr, [x], fixed={x: "V4:homo"})[0]
    assert q["role"] == "V4 homo" and q["vid"] == 4 and q["variant"] == "homo" and 0 < q["r"] < 1



def test_a_fragment_named_by_the_operator():
    """Other labs' run names carry no P#F#: the operator names the fragment."""
    assert V.fragment_of("2027-03-01_plate7_Run01") == "2027-03-01_plate7_Run01"
    V.set_fragment(["2027-03-01_plate7_Run01", "/data/2027-03-02_plate8_Run01"], "BRCA1-ex11")
    assert V.fragment_of("2027-03-01_plate7_Run01") == "BRCA1-ex11"
    assert V.fragment_of("2027-03-02_plate8_Run01") == "BRCA1-ex11" and V.named_fragment("2027-03-02_plate8_Run01")
    a = V.add("2027-03-01_plate7_Run01", "HOM,HOM,HET,HET", 2, hom_r=0.3)
    assert [v["id"] for v in V.variants("2027-03-02_plate8_Run01", "HOM,HOM,HET,HET")] == [a] == [3]
    V.set_fragment(["070619_MIT149_P1F14_STDRun01"], "other")
    V.set_fragment(["070619_MIT149_P1F14_STDRun01"], "")
    assert V.fragment_of("070619_MIT149_P1F14_STDRun01") == "P1F14"
