"""A scorer's calls (an answer key) beside the engine's, for the CTCE review.

A key is a CSV with one row per well: ``well`` and ``code`` (the scorer's
call), and either ``run`` (the run folder's name) or ``fragment`` with an
optional ``plate`` -- then a run is matched by its name: the fragment
(P2F2, P1F19, ...) and ``Plate1`` / ``plate2`` in it.  Optional columns
shown with the call: ``sample_id`` (``7A`` / ``7B`` mark duplicates of one
sample), ``confidence``, ``note``, ``raw_mark``.

Codes (case ignored): WT; MUT, VERYLOW (a mutant), LOW (a low mutant
fraction); NOPCR (no product); UNCLEAR.  The engine's call agrees when both
are in the same class: wild type, mutant (any fraction, homozygous or
novel), or no product.  An engine "uncertain" neither agrees nor disagrees.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

CODE_TEXT = {"WT": "wild type", "MUT": "mutant", "VERYLOW": "mutant (very low)",
             "LOW": "low mutant fraction", "NOPCR": "no PCR product", "UNCLEAR": "unclear"}
_KEY_CLASS = {"WT": "wt", "MUT": "mut", "VERYLOW": "mut", "LOW": "mut", "NOPCR": "nopcr"}
_ENGINE_CLASS = {"wild type": "wt", "mutant": "mut", "homozygous mutant": "mut",
                 "novel variant": "mut", "no product": "nopcr"}
FRAG_RE = re.compile(r"(?:^|[_\W])(P\d+F\d+)(?=$|[_\W]|run)", re.I)
PLATE_RE = re.compile(r"plate[_ ]?(\d+)", re.I)


def load(path) -> Dict[str, Any]:
    """The key: {"path", "by_run": {run: {well: row}}, "by_frag": {(FRAG, plate): {well: row}}}."""
    by_run: Dict[str, Dict[str, Dict[str, str]]] = {}
    by_frag: Dict[Tuple[str, str], Dict[str, Dict[str, str]]] = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            well, code = (row.get("well") or "").strip().upper(), (row.get("code") or "").strip()
            if not well or not code:
                continue
            m = re.match(r"^([A-H])(\d{1,2})$", well)
            if m:
                well = f"{m[1]}{int(m[2]):02d}"
            if row.get("run"):
                by_run.setdefault(row["run"].strip(), {})[well] = row
            elif row.get("fragment"):
                k = (row["fragment"].strip().upper(), (row.get("plate") or "").strip())
                by_frag.setdefault(k, {})[well] = row
    return dict(path=str(path), by_run=by_run, by_frag=by_frag)


def run_ident(run_name: str) -> Tuple[Optional[str], str]:
    """(fragment, plate) from a run folder's name; plate "" when it has none."""
    m = FRAG_RE.search(run_name)
    p = PLATE_RE.search(run_name)
    return (m[1].upper() if m else None), (p[1] if p else "")


def for_run(key: Optional[Dict[str, Any]], run_name: str) -> Dict[str, Dict[str, str]]:
    """{well: key row} for this run ({} when the key does not cover it)."""
    if not key:
        return {}
    if run_name in key["by_run"]:
        return key["by_run"][run_name]
    frag, plate = run_ident(run_name)
    if frag is None:
        return {}
    for p in ([plate, ""] if plate else ["", "1"]):
        if (frag, p) in key["by_frag"]:
            return key["by_frag"][(frag, p)]
    return {}


def agrees(engine_call: str, code: str) -> Optional[bool]:
    """True / False, or None when either side makes no definite call."""
    e = _ENGINE_CLASS.get((engine_call or "").lower())
    k = _KEY_CLASS.get((code or "").strip().upper())
    if e is None or k is None:
        return None
    return e == k


def text(code: str) -> str:
    return CODE_TEXT.get((code or "").strip().upper(), code or "")


def duplicate_of(refs: Dict[str, Dict[str, str]], well: str) -> Optional[str]:
    """The well holding the same sample's other copy (7A <-> 7B), if any."""
    sid = ((refs.get(well) or {}).get("sample_id") or "").strip()
    m = re.match(r"^(.*\d)([AB])$", sid, re.I)
    if not m:
        return None
    other = m[1] + ("B" if m[2].upper() == "A" else "A")
    return next((w for w, r in refs.items() if (r.get("sample_id") or "").strip().upper() == other.upper()
                 and w != well), None)


def tally(results: Dict[str, Dict[str, Any]], refs: Dict[str, Dict[str, str]]) -> Dict[str, int]:
    """Counts of agree / disagree / open (no definite call on one side)."""
    out = dict(agree=0, disagree=0, open=0)
    for w, r in results.items():
        if w not in refs:
            continue
        a = agrees(r.get("call", ""), refs[w].get("code", ""))
        out["open" if a is None else "agree" if a else "disagree"] += 1
    return out
