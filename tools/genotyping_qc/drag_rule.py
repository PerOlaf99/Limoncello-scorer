"""Experiment (not used by the GUI): a "drag-like" area rule.

Walks from the apex down each flank, the way a hand drag is made, and
compares the mutant fraction with Per's B01 drag and with the engine and
the 2nd-derivative rule on other wells.

    python tools/genotyping_qc/drag_rule.py            # B01 against the drag
    python tools/genotyping_qc/drag_rule.py A01 B01 E03 G03

Needs ~/OY_rs1695_T9_270910Run01 and library/OY_rs1695_T9_270910Run01.json.
See docs/CTCE_HANDOFF.md (2026-12-20) for the results and what is open.
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from analyzer_core import load_trace  # noqa: E402
import genotyping as g  # noqa: E402
from genotyping import region_area  # noqa: E402
import snp_genotyping as sg  # noqa: E402

RUN = Path.home() / "OY_rs1695_T9_270910Run01"
LIB = ROOT / "library" / "OY_rs1695_T9_270910Run01.json"
KEY = ROOT / "tests" / "data" / "rs1695_expected.csv"

FALL = 1.0          # keep walking while the trace falls >= FALL x noise / scan
SAT = (8, 30)       # +A satellite window behind the apex (scans)
SAT_REL = 0.6       # ... walked over if under 60 % of the apex

# Per's B01 drag spans (Ch2, raw trace), 2026-12-18: MF 1.93 %
USER_B01 = {"HOM1": (2144, 2196), "HOM2": (2236, 2251),
            "HET1": (2453, 2463), "HET2": (2539, 2554)}


def mf(a):
    homs = sorted([a["HOM1"], a["HOM2"]], reverse=True)
    het = a["HET1"] + a["HET2"]
    return (homs[1] + 0.5 * het) / (sum(homs) + het)


def _falls(y, i, step):
    js = [i + step * k for k in (1, 2, 3) if 0 <= i + step * k < len(y)]
    if not js:
        return -1.0
    return max((y[i] - y[j]) / abs(j - i) for j in js)


def to_base(y, apex, step, sig, limit, floor=None):
    """Walk from the apex while the flank still falls; on the trailing flank
    walk over a +A satellite; stop the trailing flank once back at the
    lift-off level (floor) + 1 noise.  KNOWN FAULT: stops at a notch on a
    split top (A01, E03, G03)."""
    n, thr, i = len(y), FALL * sig, apex

    def back(j):
        return floor is not None and y[j] <= floor + sig

    while (0 <= i + step < n and abs(i + step - apex) <= limit
           and not back(i) and _falls(y, i, step) >= thr):
        i += step
    if step > 0:
        lo, hi = apex + SAT[0], min(n, apex + SAT[1] + 1)
        if i < hi and lo < hi:
            k = lo + int(np.argmax(y[lo:hi]))
            if k > i and y[k] - y[i] > 3 * sig and y[k] < SAT_REL * y[apex]:
                i = k
                while (i + 1 < n and abs(i + 1 - apex) <= limit
                       and not back(i) and _falls(y, i, 1) >= thr):
                    i += 1
    return i


def span(y, x, sig):
    lo = to_base(y, x, -1, sig, 40)
    hi = to_base(y, x, +1, sig, 60, floor=y[lo])
    return lo, hi


def well(w, lib, key):
    res = lib[w]["result"]
    std = sorted((int(x), str(n)) for x, n in lib[w]["std"])
    p = RUN / f"{w}.rsd"
    doc = load_trace(p, base_order="ACTG")
    y = doc.acgt[:, 1].astype(float)
    sig = sg.noise_sigma(y)
    pk = g.PeakPicker(doc, p, base_order="ACTG")
    pk.std = std
    for x, _n in std:
        pk.add_std_mark(x, 3)
    ss = [int(x) for x in str(res["sample_scans"]).split("/") if x]
    rec = pk.pick(max(ss, key=lambda x: y[x]), only_col=1)
    ma = pk.sample_mass_action(rec)
    a, spans = {}, []
    for n, (x, _a) in ma["sample"].items():
        if x is None:
            a[n] = 0.0
            continue
        lo, hi = span(y, x, sig)
        ra = region_area(y, lo, hi)
        a[n] = ra["area"] if ra else 0.0
        spans.append(f"{n} {lo}-{hi}")
    v = {k: float(res.get(k) or 0) for k in ("hom1", "hom2", "het1", "het2")}
    hs = sorted([v["hom1"], v["hom2"]], reverse=True)
    emf = (hs[1] + 0.5 * (v["het1"] + v["het2"])) / sum(v.values())
    print(f"{w} key={key.get(w, '?'):5} engine {100*emf:5.1f}%  "
          f"2nd-deriv {100*ma['mf']:5.1f}%  drag-rule {100*mf(a):5.1f}%   "
          + ", ".join(spans))
    if w == "B01":
        u = {n: region_area(y, *s)["area"] for n, s in USER_B01.items()}
        print(f"    Per's drag {100*mf(u):.2f}%  "
              + ", ".join(f"{n} {s[0]}-{s[1]}" for n, s in USER_B01.items()))


def main(wells):
    lib = json.load(open(LIB))["wells"]
    key = {}
    if KEY.exists():
        for line in KEY.read_text().splitlines()[1:]:
            if line:
                c = line.split(",")
                key[c[0]] = c[1]
    for w in wells or ["B01"]:
        well(w, lib, key)


if __name__ == "__main__":
    main(sys.argv[1:])
