"""Ladder recognition on polymer-test lanes: an ET900-R in a channel that a
primer/dye front tens of times taller shares, a migration curve over 60-900 bp
that a quadratic cannot follow, and a test plate whose ladder is in two wells
only (H01 and H12)."""
import numpy as np

import fragment_sizing as fs

N = 9000


def scan_of(bp):
    """A strongly bent 60-900 bp migration curve (long fragments bunch up)."""
    bp = np.asarray(bp, float)
    return 1900.0 + 9.5 * bp - 0.004 * bp * bp


def lane(*, ladder=True, front=True, seed=0, drop=()):
    rng = np.random.default_rng(seed)
    x = np.arange(N)
    y = 20.0 + rng.normal(0.0, 3.0, N)

    def peak(s, h, w=6.0):
        nonlocal y
        y = y + h * np.exp(-0.5 * ((x - s) / w) ** 2)

    if front:     # primer and dye: a saturated spike and its satellites
        for s, h in ((1500, 60000), (1560, 12000), (1630, 5000), (1700, 3000),
                     (1790, 1800), (1850, 1400)):
            peak(s, h, 5.0)
    if ladder:
        lad = fs.load_ladder("et900r")
        for b in lad.lengths:
            if b in drop:
                continue
            peak(scan_of(b), rng.uniform(450, 900) * (1.0 - 0.4 * b / 900))
    return y


def test_et900r_is_found_behind_a_front_far_taller_than_its_bands():
    r = fs.fit_ladder_channel(lane(), "et900r")
    assert r["ok"]
    got = dict((b, s) for s, b in r["anchors"])
    assert len(got) >= 34
    for b in (300, 310, 600, 610, 625):
        assert abs(got[b] - scan_of(b)) < 3, b


def test_the_whole_bent_ladder_is_matched_band_for_band():
    r = fs.fit_ladder_channel(lane(front=False, seed=3), "et900r")
    assert r["ok"] and len(r["anchors"]) == 37
    assert r["quality"]["rms_error_bp"] < 1.0


def test_a_missed_band_does_not_end_the_walk():
    r = fs.fit_ladder_channel(lane(seed=4, drop=(600,)), "et900r")
    assert r["ok"]
    got = {b for _, b in r["anchors"]}
    assert {575, 610, 625, 650} <= got


def test_front_guard_leaves_an_ordinary_lane_alone():
    y = lane(front=False, seed=5)
    plain = fs.detect_peaks(y, min_prominence_frac=0.015, min_height_frac=0.02)
    guarded = fs.detect_peaks(y, min_prominence_frac=0.015, min_height_frac=0.02,
                              front_guard=True)
    assert [p.scan for p in plain] == [p.scan for p in guarded]


class Doc:
    def __init__(self, y, well):
        z = 20.0 + np.random.default_rng(len(well)).normal(0.0, 3.0, (N, 4))
        z[:, 0] = y
        self.channels = z
        self.acgt = z
        self.well = well
        self.base_order = "ACGT"


def test_a_plate_with_the_ladder_in_two_wells_names_the_kit():
    docs = [Doc(lane(ladder=w in ("H01", "H12"), seed=i), w)
            for i, w in enumerate(["H01", "A03", "B05", "C07", "D09", "E11", "F02", "H12"])]
    det = fs.detect_ladder(docs, kits=("et900r", "et550r", "geneflo1000_rox",
                                       "mapmarker1500", "promega_ils600"))
    assert det["ladder"] == "et900r" and det["channel"] == 1


def test_fronts_alone_are_not_a_ladder():
    docs = [Doc(lane(ladder=False, seed=i), f"A{i + 1:02d}") for i in range(8)]
    det = fs.detect_ladder(docs)
    assert det["ladder"] is None


def test_cramming_the_kit_onto_the_last_peaks_is_not_a_short_run():
    """An alignment that reads the last 8 of 28 evenly spaced peaks as the
    kit's first 8 bands would put the other 20 past the end of the trace;
    that is not a run that stopped early, and it must not score well."""
    lengths = [50.0, 75, 100, 125, 150, 200, 250, 300, 350, 400, 450, 475, 500, 550,
               600, 650, 700, 750, 800, 850, 900, 950, 1000, 1100, 1200, 1300, 1400, 1500]
    scans = [int(1500 + 5.0 * b) for b in lengths]
    right = [(i, i) for i in range(len(lengths))]
    crammed = [(20 + t, t) for t in range(8)]
    n = scans[-1] + 100
    assert fs._alignment_score(scans, lengths, right, n) < \
        fs._alignment_score(scans, lengths, crammed, n)
