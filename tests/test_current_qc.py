"""The bad-current flag: dead, dropping or spiking capillaries, not the CTCE pattern."""
import numpy as np

import current_qc as CQ


def _plate(n=5000, seed=1):
    """96 capillaries sharing a CTCE current pattern: temperature cycling, a slow fall."""
    rng = np.random.default_rng(seed)
    x = np.arange(n)
    shared = 70 - 8 * (x / n) + 4 * np.sin(2 * np.pi * x / 180) * (x < 2600)
    wells = [f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1, 13)]
    return {w: np.round(shared * rng.normal(1.0, 0.02) + rng.normal(0, 0.4, n)) for w in wells}, x


def test_the_shared_ctce_pattern_is_not_bad_current():
    C, _ = _plate()
    C["B02"] = C["B02"] * 0.88                              # steadily a little low: a capillary, not a fault
    q = CQ.assess(C)
    assert q["bad"] == []


def test_dead_dropping_and_spiking_capillaries_are_flagged():
    C, x = _plate()
    C["A05"] = np.full_like(C["A05"], 5.0)                  # dead
    C["D04"] = C["D04"] * np.where(x > 2000, 0.55, 1.0)     # drops mid-run
    sp = C["H12"].copy()
    for k in range(800, 3800, 300):                         # drops out to near zero and back
        sp[k:k + 4] = 3.0
    C["H12"] = sp
    q = CQ.assess(C)
    assert q["bad"] == ["A05", "D04", "H12"]
    assert q["wells"]["A05"]["kinds"] == ["dead"]
    assert "drop" in q["wells"]["D04"]["kinds"]
    assert "spikes" in q["wells"]["H12"]["kinds"]
    assert "spikes" in CQ.well_warning(q["wells"]["H12"])
    assert "3 capillaries" in CQ.run_warning(q)


def test_too_few_wells_or_scans_gives_no_verdict():
    C, _ = _plate()
    assert CQ.assess(dict(list(C.items())[:5]))["bad"] == []
    assert CQ.assess({w: c[:400] for w, c in C.items()})["plate"] is None
