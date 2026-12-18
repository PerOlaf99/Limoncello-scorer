"""OY rs1695 T9 B01: a severe allelic imbalance, close to a homozygote.

- A pick on the sample channel (Ch2) reads the mass-action MF of the sample
  at the marked standard's positions (about 1.8 %, as a hand drag gives),
  not nothing; the four standard rows keep the standard's own MF.
- The 2nd-derivative start/end of its main peak sits on the peak's own
  lift-off (2149), not on baseline ripple 6 scans out (2143).
- CTCE review shows the small HOM2/HET1 (1.7 %, 0.5 % of the well, standing
  far clear of the noise) instead of only the main peak, and keeps its call.
"""
from pathlib import Path

import numpy as np
import pytest

from analyzer_core import acgt_index_for_channel, load_trace
import genotyping as g

RUN = next((p for p in (Path.home() / "OY_rs1695_T9_270910Run01",
                        Path("/media") / Path.home().name / "78B0C7DE1FA7081C" / "OY_rs1695_T9_270910Run01")
            if (p / "B01.rsd").is_file()), None)
needs_run = pytest.mark.skipif(RUN is None, reason="OY_rs1695_T9_270910Run01 not on this machine")

STD = [(2165, "HOM1"), (2250, "HOM2"), (2468, "HET1"), (2558, "HET2")]


def _picker():
    p = RUN / "B01.rsd"
    doc = load_trace(p, base_order="ACTG")
    pk = g.PeakPicker(doc, p, base_order="ACTG")
    is_col = acgt_index_for_channel("ACTG", 3)
    for x, _n in STD:
        pk.add_std_mark(x, is_col)
    pk.std = list(STD)
    return pk, acgt_index_for_channel("ACTG", 2)


@needs_run
def test_sample_pick_reads_a_low_mass_action_mf():
    pk, col = _picker()
    rec = pk.pick(2154, only_col=col)
    ma = pk.mass_action(rec)
    assert ma is not None
    assert 0.01 < ma["mf"] < 0.03                 # a hand drag: ~1.8 %
    assert ma["offset"] == -11
    found = {n: x for n, (x, _a) in ma["sample"].items()}
    assert abs(found["HOM2"] - 2239) <= 2 and abs(found["HET1"] - 2457) <= 2


@needs_run
def test_standard_rows_keep_their_own_mf():
    pk, col = _picker()
    pk.pick(2154, only_col=col)
    std_rows = [r for r in pk.records if pk.duplex_of(r)]
    assert std_rows and all(pk.mass_action(r)["mf"] > 0.4 for r in std_rows)


@needs_run
def test_onset_is_the_lift_off_not_baseline_ripple():
    pk, col = _picker()
    rec = pk.pick(2154, only_col=col)
    assert 2148 <= rec["onset"] <= 2150
    assert 2162 <= rec["end"] <= 2166


def test_onset_threshold_follows_the_peak_not_the_trace_noise():
    """A tall peak on a baseline with ripple: the ripple ahead of the peak
    clears 3x the trace-wide d2 noise but not 2 % of the peak's curvature."""
    from types import SimpleNamespace
    n = 400
    x = np.arange(n, dtype=float)
    y = 50.0 + 40.0 * np.sin(x / 2.0) + 40000.0 * np.exp(-((x - 200.0) / 4.0) ** 2)
    acgt = np.zeros((n, 4))
    acgt[:, 1] = y
    doc = SimpleNamespace(acgt=acgt, well="A01")
    pk = g.PeakPicker(doc, "A01.rsd")
    on, end = pk._onset_end(1, 200, 185, 215)
    assert on >= 189 and end <= 211           # the old 3x-noise bar: 185 / 215


def test_no_sample_mf_without_a_standard_on_another_channel():
    from types import SimpleNamespace
    n = 300
    x = np.arange(n, dtype=float)
    acgt = np.zeros((n, 4))
    acgt[:, 1] = 1000.0 * np.exp(-((x - 150.0) / 3.0) ** 2) + 10.0
    doc = SimpleNamespace(acgt=acgt, well="A01", n_scans=n)
    pk = g.PeakPicker(doc, "A01.rsd")
    rec = pk.pick(150, only_col=1)
    assert pk.sample_mass_action(rec) is None     # nothing marked
    pk.std = [(150, "HOM1")]                       # marked on the same channel
    assert pk.sample_mass_action(rec) is None


def test_share_floor_lifts_only_with_a_clear_heteroduplex():
    import ctce_gen2 as G
    pm = SimpleNamespace_pm([("homo", 2154), ("wt", None), ("hetero", 2457), ("hetero", None)])
    assert G.share_floor({"x": [2154, None, 2457, None]}, pm) == 0.0
    assert G.share_floor({"x": [2154, 2239, None, None]}, pm) == G.MIN_SHARE


def SimpleNamespace_pm(kinds):
    from types import SimpleNamespace
    return SimpleNamespace(species=[dict(kind=k, name=f"S{i + 1}", band=i + 1)
                                    for i, (k, _x) in enumerate(kinds)])
