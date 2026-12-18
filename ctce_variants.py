"""The variant list of a fragment: every variant seen in it, numbered.

A CTCE standard made from a tumour carries a few of the fragment's variants
(MIT149 P1F14: three -- three homoduplexes, four heteroduplexes); the
samples carry more (P1F14: at least five).  The standard's alleles keep their
numbers, 1..n in the elution order of their homoduplexes; every other
variant gets the next number, 4, 5, ... when it is first named or found, and
keeps it on every plate of the fragment.

A variant is stored as the place of its homoduplex (and its heteroduplexes)
on the standard's ruler: r = 0 at the standard's first band, 1 at its last
(free of capillary speed and temperature).  Places are only comparable
under the same standard, so each entry carries the ruler it was measured on
(the standard's roles, e.g. "HOM,HOM,HET,HET").

How a variant enters the list:

* the operator names a peak in the CTCE review (right-click ▸ new variant:
  homoduplex, or heteroduplex of V4);
* the engine finds it on a plate (:func:`discover`): sample peaks off the
  standard's bands that recur in OTHER_WELLS wells and rise and fall
  together are one variant; its homoduplex is the one under which mass
  action best holds -- hets^2 ~ 4 x reference homo x variant homo (Ekstrøm
  et al. 2007); the operator keeps them (CTCE review ▸ Keep found variants).

Stored in the mark library's folder (``ctce_variants.json``), which is not
in git.
"""
from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

FILE = "ctce_variants.json"
MATCH = 0.03             # ruler units: a peak this close to a variant's place is that variant
FRAGMENT_RE = re.compile(r"(?<![A-Za-z0-9])(P\d+F\d+)", re.I)
TOGETHER = 0.6           # share of wells two species share to be one variant (Jaccard)
MIN_WELLS = 3            # a found variant is seen in at least this many wells
CLEAR = 0.04             # ruler units: a found variant's peaks stand this clear of the standard's bands
FIT = np.log(3.0)        # median |log(hets^2 / (4 ref homo))| over its wells at most this


def _path() -> Path:
    import mark_library
    return Path(mark_library.LIBRARY_DIR) / FILE


def _read() -> Dict[str, Any]:
    try:
        return json.loads(_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _write(d: Dict[str, Any]) -> None:
    p = _path()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".tmp")
    tmp.write_text(json.dumps(d, ensure_ascii=False, indent=1), encoding="utf-8")
    tmp.replace(p)


def fragment_of(run) -> str:
    """The fragment a run is of: its P#F# name (MIT149_P1F14 -> P1F14), or
    one set in the list's "runs" table, else the run's own name."""
    name = Path(str(run)).name
    alias = (_read().get("runs") or {}).get(name)
    if alias:
        return str(alias)
    m = FRAGMENT_RE.search(name)
    return m.group(1).upper() if m else name


def set_fragment(runs, name: str) -> None:
    """Name the fragment of *runs* (run names or folders): their variant
    list is that fragment's.  An empty *name* goes back to the run name's
    P#F# (or the run's own name).  For labs whose run names do not carry
    the fragment as P#F#."""
    d = _read()
    table = d.setdefault("runs", {})
    for run in runs:
        key = Path(str(run)).name
        if name.strip():
            table[key] = name.strip()
        else:
            table.pop(key, None)
    _write(d)


def named_fragment(run) -> bool:
    """Whether the run's fragment was named by the operator."""
    return Path(str(run)).name in (_read().get("runs") or {})


def ruler_of(pm) -> str:
    roles = getattr(pm, "roles", None) or ("HOM", "HOM", "HET", "HET")
    return ",".join(roles)


def variants(run, ruler: str) -> List[Dict[str, Any]]:
    """The fragment's variants measured under *ruler*, by number."""
    frag = (_read().get("fragments") or {}).get(fragment_of(run)) or {}
    return sorted((v for v in frag.get("variants", []) if v.get("ruler") == ruler),
                  key=lambda v: v["id"])


def next_id(run, n_std: int) -> int:
    frag = (_read().get("fragments") or {}).get(fragment_of(run)) or {}
    ids = [v["id"] for v in frag.get("variants", [])]
    return max(ids + [n_std]) + 1


def add(run, ruler: str, n_std: int, hom_r: Optional[float], het_r: Sequence[float] = (),
        source: str = "operator", wells: Sequence[str] = (), vid: Optional[int] = None) -> int:
    """Put a variant on the fragment's list (or, with *vid*, add places and
    wells to one already there).  Returns its number."""
    d = _read()
    frags = d.setdefault("fragments", {})
    frag = frags.setdefault(fragment_of(run), {"variants": []})
    run_name = Path(str(run)).name
    seen = [f"{run_name}:{w}" for w in wells]
    if vid is not None:
        v = next((v for v in frag["variants"] if v["id"] == vid and v.get("ruler") == ruler), None)
        if v is None:
            raise ValueError(f"no variant V{vid} for this fragment under this standard")
        if hom_r is not None:
            v["hom_r"] = round(float(hom_r), 4)
        v["het_r"] = sorted(set(v.get("het_r", [])) | {round(float(x), 4) for x in het_r})
        v["seen"] = sorted(set(v.get("seen", [])) | set(seen))
    else:
        vid = max([v["id"] for v in frag["variants"]] + [n_std]) + 1
        frag["variants"].append(dict(
            id=vid, ruler=ruler, hom_r=None if hom_r is None else round(float(hom_r), 4),
            het_r=sorted(round(float(x), 4) for x in het_r), source=source, seen=sorted(seen)))
    _write(d)
    return vid


def match(vs: List[Dict[str, Any]], r: float, tol: float = MATCH) -> Optional[Tuple[int, str]]:
    """(variant number, "homo" or "hetero") of a peak at ruler place *r*."""
    best = None
    for v in vs:
        for role, xs in (("homo", [v["hom_r"]] if v.get("hom_r") is not None else []),
                         ("hetero", v.get("het_r", []))):
            for x in xs:
                d = abs(r - x)
                if d <= tol and (best is None or d < best[0]):
                    best = (d, v["id"], role)
    return None if best is None else (best[1], best[2])


def discover(others: Dict[str, List[Dict[str, Any]]], ref_h: Dict[str, float],
             known: List[Dict[str, Any]], first_id: int, band_r: Sequence[float] = (0.0, 1.0)
             ) -> List[Dict[str, Any]]:
    """Variants on one plate that the list lacks.  *others*: {well: peaks off
    the standard's bands, each with r (ruler place) and h (height)};
    *ref_h*: {well: height of the reference homoduplex}.  Peaks of several
    wells at one place are one species; species that share most of their
    wells (TOGETHER) are one variant; its homoduplex is the species under
    which hets^2 ~ 4 x reference x homo best holds over its wells.  A found
    variant has a homoduplex and a heteroduplex at least, all standing CLEAR
    of the standard's bands (*band_r*: their ruler places; a band's shoulder
    or stutter recurs in every well and is no variant), and fits mass action
    (FIT).  Returns [{id, hom_r, het_r, wells, fit}] numbered from
    *first_id*: proposals, counted only once the operator keeps them."""
    import ctce_pattern as P
    pool = P._pool(others)
    sp = []
    for s in pool:
        if (not s.get("std", False) and match(known, s["r"]) is None
                and min(abs(s["r"] - b) for b in band_r) > CLEAR):
            wells = {w for w, os_ in others.items() for o in os_ if abs(o["r"] - s["r"]) <= P.OTHER_BW}
            if len(wells) >= MIN_WELLS:
                sp.append(dict(r=s["r"], wells=wells))
    groups: List[List[Dict[str, Any]]] = []
    for s in sorted(sp, key=lambda s: -len(s["wells"])):
        for g in groups:
            ws = set.union(*(x["wells"] for x in g))
            if len(s["wells"] & ws) / len(s["wells"] | ws) >= TOGETHER:
                g.append(s)
                break
        else:
            groups.append([s])

    def h_at(w, r):
        hs = [o["h"] for o in others.get(w, []) if abs(o["r"] - r) <= P.OTHER_BW]
        return max(hs) if hs else 0.0

    out = []
    for g in sorted(groups, key=lambda g: min(x["r"] for x in g)):
        if len(g) < 2:
            continue
        wells = sorted(set.union(*(x["wells"] for x in g)))
        best = None
        for c in g:
            errs = []
            for w in wells:
                ref = ref_h.get(w, 0.0)
                if ref <= 0:
                    continue
                hom = h_at(w, c["r"]) if c is not None else 0.0
                het = sum(h_at(w, x["r"]) for x in g if x is not c)
                eps = 0.01 * max(ref, hom, het, 1.0)
                errs.append(abs(np.log((het + eps) ** 2 / (4 * ref * (hom + eps)))))
            err = float(np.median(errs)) if errs else np.inf
            if best is None or err < best[0]:
                best = (err, c)
        if best[0] > FIT:
            continue
        hom = best[1]
        out.append(dict(id=first_id + len(out), hom_r=round(hom["r"], 4),
                        het_r=sorted(round(x["r"], 4) for x in g if x is not hom), wells=wells,
                        fit=round(float(np.exp(best[0])), 2), source="engine"))
    return out
