"""The check for a run continued after a stop (SCSI drop-out)."""
import numpy as np

import run_restart as R


def _plate_trace(first_dna, n=6400, seed=0):
    rng = np.random.default_rng(seed)
    x = np.arange(n, dtype=float)
    y = 200 + rng.normal(0, 15, n)
    y[:30] += 30000                                  # start-up spike
    for k, (dx, h) in enumerate([(0, 8000), (60, 3000), (300, 40000), (360, 9000)]):
        y += h * np.exp(-0.5 * ((x - first_dna - 40 - dx) / 4) ** 2)
    return y


def test_first_dna_is_found_after_the_startup_spike():
    assert abs(R._first(_plate_trace(1750)) - 1750) < 60


def test_fresh_and_continued_runs():
    fresh = R.check(measured=dict(scan=R._first(_plate_trace(1750)), voltage=9.0))
    assert not fresh["restart"] and fresh["note"] == ""
    # stopped at scan ~1100 and continued: the DNA arrives ~1100 scans early
    cont = R.check(measured=dict(scan=R._first(_plate_trace(650)), voltage=9.0))
    assert cont["restart"] and "continued after a stop" in cont["note"]


def test_the_norm_scales_with_run_voltage():
    # 12 kV runs reach the detector sooner: scan 1300 is fresh there, early at 6 kV
    assert not R.check(measured=dict(scan=1300, voltage=12.0))["restart"]
    assert R.check(measured=dict(scan=1300, voltage=6.0))["expected"] == 2550


def test_an_empty_run_is_not_called_a_restart():
    assert not R.check(measured=dict(scan=None, voltage=9.0))["restart"]
