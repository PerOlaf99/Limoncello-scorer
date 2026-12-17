"""Naming CTCE peaks as duplexes, and mutant fractions by mass action.

With n sequences in a sample (wild type + mutants A, B, ...), reannealing
gives every pairing of strands: n homoduplexes (wt/wt, A/A, ...) and, for
each pair of sequences, two heteroduplexes (one per strand combination):
n^2 peaks when all are resolved -- 1, 4, 9.

Mass action, with fractions p_wt, p_A, p_B, ...:

* homoduplex X/X        ~ p_X^2
* each heteroduplex X/Y ~ p_X * p_Y    (both strands alike: equal areas)

so het(X/Y)^2 ~ homo(X) * homo(Y).  At low fractions the mutant
homoduplexes (and the A/B heteroduplexes) are too small to see or hide
under the wild-type peak; the model puts a hidden mutant homoduplex under
the wild type.

A peak's identity is stored as ``duplex`` ("wt/wt", "A/A", "wt/A", "A/B")
and ``strand`` (0 for a homoduplex, 1 / 2 for the earlier / later
heteroduplex of a pair, 3 for both strands of a pair merged in one peak);
``role`` is the two together ("wt/A:1"), and :func:`label` gives the name
shown to the operator.
"""
from __future__ import annotations

import itertools
import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

MUTANTS = "AB"            # up to two mutant sequences: 3 sequences, 9 peaks
SIGMA = 0.3               # log-area scatter of a well-measured peak
PEN_PARAM = 2.0           # per fitted parameter (one per mutant variant)
PEN_MERGED = 1.5          # a heteroduplex pair seen as one peak
PEN_HALF_PAIR = 3.0       # one strand of a heteroduplex pair not seen
PEN_ORDER = 1.0           # an A/B heteroduplex ahead of a wt/X one
PEN_NEAR_WT = 1000.0      # a heteroduplex among the homoduplexes near the wild type, or the reverse: a rule
NEAR_FAR_RATIO = 2.0      # distance jump from the wild type that splits near and far peaks
MISFIT_RMS = 0.45         # log-area rms above which mass action is flagged


def role_of(duplex: str, strand: int) -> str:
    return duplex if strand == 0 else f"{duplex}:{strand}"


def parse_role(role: str) -> Tuple[str, int]:
    if ":" in role:
        d, s = role.split(":")
        return d, int(s)
    return role, 0


def set_role(p, duplex, strand):
    p["duplex"], p["strand"], p["role"] = duplex, strand, role_of(duplex, strand)
    return p


def variants_of(peaks) -> List[str]:
    return sorted({v for p in peaks for v in p.get("duplex", "").split("/")
                   if v and v != "wt"})


def label(p, multi: Optional[bool] = None) -> str:
    """The operator's name for a peak.  With one mutant: wild type, homo,
    het 1, het 2; with more: homo A, het wt·A 1, het A·B 2, ..."""
    d, s = p.get("duplex"), p.get("strand", 0)
    if not d:
        return p.get("role", "")
    a, b = d.split("/")
    if d == "wt/wt":
        return "wild type"
    if s == 0:
        return "homo" if not multi else f"homo {a}"
    tail = {1: " 1", 2: " 2", 3: " (both)"}.get(s, "")
    if not multi:
        return f"het{tail}"
    return f"het {a}·{b}{tail}"


def all_roles(n_mut: int = 2) -> List[str]:
    """Every role a peak can have, for a menu."""
    seqs = ["wt"] + list(MUTANTS[:n_mut])
    out = ["wt/wt"] + [f"{x}/{x}" for x in seqs[1:]]
    for x, y in itertools.combinations(seqs, 2):
        out += [f"{x}/{y}:1", f"{x}/{y}:2"]
    return out


# --------------------------------------------------------------------------- #
# mass-action fit
# --------------------------------------------------------------------------- #
def fit(peaks) -> Dict[str, Any]:
    """Fractions of wt and each mutant from the named peaks' areas.

    Least squares on log areas: area(X/Y) = c * p_X * p_Y (x2 for a merged
    pair); the wild-type peak also holds the mutant homoduplexes that were
    not seen.  Returns fractions {"wt": .., "A": ..}, the log rms, the
    number of observations and of parameters."""
    from scipy.optimize import least_squares
    named = [p for p in peaks if p.get("duplex")]
    vs = variants_of(named)
    seqs = ["wt"] + vs
    idx = {s: i for i, s in enumerate(seqs)}
    if not vs:
        return dict(fractions={"wt": 1.0}, rms=0.0, n_obs=len(named), n_par=0)
    seen_homo = {p["duplex"].split("/")[0] for p in named if p["strand"] == 0}
    hidden = [idx[v] for v in vs if v not in seen_homo]
    floor = 1e-6 * max(max(float(p["area"]) for p in named), 1e-300)
    obs = []
    for p in named:
        a, b = p["duplex"].split("/")
        obs.append((idx[a], idx[b], 2.0 if p["strand"] == 3 else 1.0,
                    math.log(max(float(p["area"]), floor)), p["duplex"] == "wt/wt"))
    tot = sum(max(float(p["area"]), floor) for p in named)

    def model(theta):
        lc, z = theta[0], np.concatenate([[0.0], theta[1:]])
        pr = np.exp(z - z.max())
        pr /= pr.sum()
        out = []
        for i, j, k, _, is_wt in obs:
            m = k * pr[i] * pr[j]
            if is_wt and hidden:
                m += sum(pr[h] ** 2 for h in hidden)
            out.append(lc + math.log(max(m, 1e-300)))
        return np.array(out), pr

    def resid(theta):
        return model(theta)[0] - np.array([o[3] for o in obs])

    best = None
    for z0 in (-2.0, -4.0, -1.0):
        th0 = np.concatenate([[math.log(tot)], np.full(len(vs), z0)])
        r = least_squares(resid, th0, method="lm" if len(obs) > len(th0) else "trf")
        if best is None or r.cost < best.cost:
            best = r
    _, pr = model(best.x)
    res = resid(best.x)
    return dict(fractions={s: float(pr[i]) for s, i in idx.items()},
                rms=float(math.sqrt(np.mean(res ** 2))) if len(res) else 0.0,
                n_obs=len(obs), n_par=1 + len(vs), resid=res.tolist())


def mutant_fraction(peaks) -> Optional[float]:
    """Total mutant fraction (1 - wild type)."""
    if not any(p.get("duplex") == "wt/wt" for p in peaks):
        return None
    if not variants_of(peaks):
        return 0.0
    return 1.0 - fit(peaks)["fractions"]["wt"]


def checks(peaks, fitted=None) -> List[str]:
    """Physics checks on a set of named peaks."""
    out = []
    pairs: Dict[str, Dict[int, Any]] = {}
    for p in peaks:
        if p.get("strand") in (1, 2):
            pairs.setdefault(p["duplex"], {})[p["strand"]] = p
    multi = len(variants_of(peaks)) > 1
    for d, pr in sorted(pairs.items()):
        name = "heteroduplex" if not multi else f"het {d.replace('/', '·')}"
        if len(pr) == 2:
            a, b = pr[1], pr[2]
            ar = min(a["area"], b["area"]) / max(a["area"], b["area"], 1e-9)
            hr = min(a.get("net_height", a["height"]), b.get("net_height", b["height"])) / max(
                a.get("net_height", a["height"]), b.get("net_height", b["height"]), 1e-9)
            if ar < 0.6:
                out.append(f"{name} areas unequal ({ar:.2f})")
            elif hr < 0.6:
                out.append(f"{name} heights unequal ({hr:.2f})")
        else:
            out.append(f"{name}: only one strand found")
    if variants_of(peaks):
        f = fitted or fit(peaks)
        if f["n_obs"] > f["n_par"] and f["rms"] > MISFIT_RMS:
            out.append(f"areas do not fit mass action (off by ×{math.exp(f['rms']):.1f} on average)")
    return out


# --------------------------------------------------------------------------- #
# naming clicked peaks
# --------------------------------------------------------------------------- #
def _pairings(items):
    """All ways to split *items* into pairs (len even)."""
    if not items:
        yield []
        return
    a = items[0]
    for k in range(1, len(items)):
        rest = items[1:k] + items[k + 1:]
        for p in _pairings(rest):
            yield [(a, items[k])] + p


def _het_groups(hets, allow_merged=True):
    """Split later peaks into heteroduplex pairs and merged (one-peak) pairs."""
    hets = list(hets)
    n = len(hets)
    for n_single in range(0, n + 1):
        if (n - n_single) % 2 or not allow_merged and n_single:
            continue
        for singles in itertools.combinations(hets, n_single):
            rest = [i for i in hets if i not in singles]
            for pr in _pairings(rest):
                yield [tuple(sorted(x)) for x in pr] + [(s,) for s in singles]


def hypotheses(n_other: int, max_mut: int = 2):
    """Every naming of the non-wild-type peaks (in scan order): a list of
    (duplex, strand) per peak, with its fixed penalty."""
    for k in range(1, max_mut + 1):
        muts = list(MUTANTS[:k])
        homo_slots = [f"{x}/{x}" for x in muts]
        pair_slots = [f"wt/{x}" for x in muts] + [f"{x}/{y}" for x, y in itertools.combinations(muts, 2)]
        for split in range(0, min(k, n_other) + 1):        # homoduplexes come first
            homos, hets = list(range(split)), list(range(split, n_other))
            if len(hets) > 2 * len(pair_slots):
                continue
            for hs in itertools.permutations(homo_slots, split):
                for groups in _het_groups(hets):
                    if len(groups) > len(pair_slots):
                        continue
                    for slots in itertools.permutations(pair_slots, len(groups)):
                        # every mutant needs its wt/X heteroduplexes
                        if any(f"wt/{x}" not in slots for x in muts):
                            continue
                        names = [None] * n_other
                        pen = PEN_PARAM * k
                        for i, h in zip(homos, hs):
                            names[i] = (h, 0)
                        for g, sl in zip(groups, slots):
                            if len(g) == 2:
                                names[g[0]], names[g[1]] = (sl, 1), (sl, 2)
                            else:
                                names[g[0]] = (sl, 3)
                                pen += PEN_MERGED
                        # A/B heteroduplexes (two mismatches) run after wt/X ones
                        last_wt = max([j for j, nm in enumerate(names) if nm[0].startswith("wt/")],
                                      default=-1)
                        first_ab = min([j for j, nm in enumerate(names) if nm[1] and
                                        not nm[0].startswith("wt/")], default=10 ** 6)
                        if first_ab < last_wt:
                            pen += PEN_ORDER
                        yield names, pen


def name_peaks(peaks: List[Dict[str, Any]], fixed: Optional[Dict[int, str]] = None,
               max_mut: int = 2) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """Name clicked peaks by the explanation that fits mass action best.

    The tallest peak is the wild type (unless *fixed* says otherwise);
    mutant homoduplexes come before the heteroduplexes; 1 or 2 mutants.
    *fixed* maps a peak's scan to a role the operator chose; only
    explanations that agree with it are considered.  Returns (peaks in scan
    order, fit)."""
    fixed = dict(fixed or {})
    ps = sorted(peaks, key=lambda p: p["scan"])
    for p in ps:
        for k in ("duplex", "strand", "role"):
            p.pop(k, None)
    if not ps:
        return ps, dict(fractions={"wt": 1.0}, rms=0.0, n_obs=0, n_par=0)
    wt_fixed = [p for p in ps if fixed.get(p["scan"]) == "wt/wt"]
    wt = wt_fixed[0] if wt_fixed else max(ps, key=lambda p: p["height"])
    set_role(wt, "wt/wt", 0)
    others = [p for p in ps if p is not wt]
    if not others:
        return ps, dict(fractions={"wt": 1.0}, rms=0.0, n_obs=1, n_par=0)
    best = None
    if len(others) <= 9:
        for names, pen in hypotheses(len(others), max_mut):
            if any(fixed.get(p["scan"]) not in (None, role_of(*nm)) for p, nm in zip(others, names)):
                continue
            for p, nm in zip(others, names):
                set_role(p, *nm)
            f = fit(ps)
            score = sum(r * r for r in f["resid"]) / SIGMA ** 2 + pen + _near_wt_penalty(wt, others)
            if best is None or score < best[0]:
                best = (score, [(p["duplex"], p["strand"]) for p in others], f)
    if best is None:                     # nothing agrees with the operator: their roles, rest by order
        for p in others:
            r = fixed.get(p["scan"])
            set_role(p, *(parse_role(r) if r else ("A/A", 0)))
        return ps, fit(ps)
    for p, nm in zip(others, best[1]):
        set_role(p, *nm)
    if not fixed:
        _canonical(ps)
    return ps, fit(ps)


def _near_wt_penalty(wt, others) -> float:
    """Homoduplexes (wild type and mutant) run close together, heteroduplexes
    apart from them.  When the other peaks fall in a group near the wild type
    and a group clearly further away (distance jumps at least NEAR_FAR_RATIO
    times), a near peak named heteroduplex and a far one named homoduplex
    are penalised -- else the fit, with heteroduplexes weaker than mass
    action says, would rather call a mutant homoduplex a second mutant's
    merged pair."""
    if len(others) < 2:
        return 0.0
    d = sorted(abs(p["scan"] - wt["scan"]) for p in others)
    k, ratio = max(((i, d[i] / max(d[i - 1], 1.0)) for i in range(1, len(d))), key=lambda x: x[1])
    if ratio < NEAR_FAR_RATIO:
        return 0.0
    cut = d[k - 1]
    pen = 0.0
    for p in others:
        near = abs(p["scan"] - wt["scan"]) <= cut
        het = p.get("strand") in (1, 2, 3)
        if near == het:
            pen += PEN_NEAR_WT
    return pen


def _canonical(ps):
    """A = the larger mutant (so the same well is named the same way)."""
    vs = variants_of(ps)
    if len(vs) < 2:
        return
    fr = fit(ps)["fractions"]
    if fr.get("B", 0) > fr.get("A", 0):
        swap = {"A": "B", "B": "A", "wt": "wt"}
        for p in ps:
            a, b = p["duplex"].split("/")
            a, b = swap[a], swap[b]
            if a != "wt" and b == "wt":
                a, b = b, a
            if a != "wt" and b != "wt" and a > b:
                a, b = b, a
            set_role(p, f"{a}/{b}", p["strand"])
