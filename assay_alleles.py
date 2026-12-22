"""Which base each band of an SNP assay is: Homo1 = G/G, Homo2 = A/A, ...

The genotyping engines number the alleles by migration order (1 = Homo1,
2 = Homo2, 3, 4 ... further homoduplexes), which says nothing about the bases.
For an assay whose bases are known, the table shows the genotype in bases as
well (1/2 -> G/A).  The bases come from the operator or from MeltScope's
melting prediction: the homoduplex with the higher melting temperature at the
variant elutes first (Ekstrøm 2003 KRAS exon 1; Ekstrøm, Bjørheim & Thilly
2007, 27/27 fragments in order).  A prediction is kept with its source, so a
table can say where its bases came from.

Kept in the library folder, ``library/assays.json``::

    {"assays": {"rs1695": {"1": "G", "2": "A", "source": "MeltScope ...",
                           "het": ["G·T", "A·C"], "primers": [...], ...}},
     "runs": {"<run name>": "rs1695"}}

A run's assay is the one set for it, else the rs number in its name
(OY_rs1695_T3_160910Run02 -> rs1695)."""
from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path
from typing import Dict, Iterable, Optional

import mark_library

_FILE = "assays.json"
RS_RE = re.compile(r"(?<![A-Za-z0-9])(rs\d{2,})", re.I)
BASES = set("ACGT")


def _path() -> Path:
    return mark_library.LIBRARY_DIR / _FILE


def _read() -> Dict:
    try:
        d = json.loads(_path().read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {"assays": {}, "runs": {}}
    if not isinstance(d, dict):
        return {"assays": {}, "runs": {}}
    d.setdefault("assays", {})
    d.setdefault("runs", {})
    return d


def _write(d: Dict) -> None:
    p = _path()
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(d, indent=1, ensure_ascii=False), encoding="utf-8")
    tmp.replace(p)


def assay_of(run) -> str:
    """The assay a run is of: set for it, else the rs number in its name."""
    name = Path(str(run or "")).name
    if not name:
        return ""
    set_ = _read()["runs"].get(name)
    if set_:
        return str(set_)
    m = RS_RE.search(name)
    return m.group(1).lower() if m else ""


def set_run_assay(runs: Iterable, assay: str) -> None:
    """Name the assay of *runs* (empty: back to the rs number in the name)."""
    d = _read()
    for r in runs:
        name = Path(str(r)).name
        if assay.strip():
            d["runs"][name] = assay.strip()
        else:
            d["runs"].pop(name, None)
    _write(d)


def get(assay: str) -> Dict:
    """The stored record of *assay* ({} when none)."""
    return dict(_read()["assays"].get(assay or "", {})) if assay else {}


def set_alleles(assay: str, a1: str, a2: str, source: str = "operator", **extra) -> None:
    """Store the bases of Homo1 and Homo2 for *assay*; empty bases remove it."""
    a1, a2 = (a1 or "").strip().upper(), (a2 or "").strip().upper()
    d = _read()
    if not a1 and not a2:
        d["assays"].pop(assay, None)
    else:
        for a in (a1, a2):
            if not a or not set(a) <= BASES | {"-"}:
                raise ValueError(f"not a base: {a!r} (use A, C, G, T, or - for a deletion)")
        if a1 == a2:
            raise ValueError("Homo1 and Homo2 must be different alleles")
        rec = dict(d["assays"].get(assay, {}))
        rec.update({"1": a1, "2": a2, "source": source})
        rec.update({k: v for k, v in extra.items() if v is not None})
        d["assays"][assay] = rec
    _write(d)


def alleles_of(run) -> Dict[str, str]:
    """{"1": "G", "2": "A"} for the run's assay, {} when unknown."""
    rec = get(assay_of(run))
    return {k: rec[k] for k in ("1", "2") if rec.get(k)} if rec.get("1") and rec.get("2") else {}


def in_bases(genotype: str, run=None, table: Optional[Dict[str, str]] = None) -> str:
    """A genotype in the engines' numbers as bases: "1/2" -> "G/A", "2" ->
    "A/A".  Alleles without a known base (3, 4, ...) keep their number; ""
    when the assay's bases are unknown or there is no call."""
    g = str(genotype or "").strip()
    t = alleles_of(run) if table is None else table
    if not g or not t:
        return ""
    parts = g.split("/")
    if len(parts) == 1:
        parts = parts * 2
    return "/".join(t.get(p, p) for p in parts)


# --------------------------------------------------------------------------- #
# MeltScope's prediction
# --------------------------------------------------------------------------- #
class PredictError(RuntimeError):
    pass


def predict(rsid: str, fwd: str, rev: str, genome: str = "hg38", clamp_side: str = "5",
            timeout: float = 180.0) -> Dict:
    """Ask MeltScope (``python -m varmelt.peaks --json``, run headless with its
    own Python) for the peak order of an assay given by rs number and primers
    (the forward primer without its clamp).  Needs network access for the
    genome sequence.  Raises PredictError with MeltScope's message."""
    import meltscope_link
    how = meltscope_link.find()
    if how is None:
        raise PredictError("MeltScope not found (Auto genotyping ▸ Open MeltScope… sets it up)")
    cmd, src = how
    if cmd[1:3] == ["-m", "varmelt.gui"]:
        cmd = [cmd[0], "-m", "varmelt.peaks"]
    else:                                   # an installed meltscope command
        cmd = [cmd[0], "peaks"]
    cmd += ["--rsid", rsid, "--fwd", fwd, "--rev", rev, "--genome", genome,
            "--clamp-side", str(clamp_side).rstrip("'"), "--json"]
    import os
    env = dict(os.environ)
    if src:
        env["PYTHONPATH"] = src + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    try:
        p = subprocess.run(cmd, cwd=src or None, env=env, capture_output=True, text=True,
                           timeout=timeout, stdin=subprocess.DEVNULL)
    except (OSError, subprocess.TimeoutExpired) as e:
        raise PredictError(f"MeltScope did not answer: {e}") from e
    if p.returncode != 0:
        msg = (p.stderr or p.stdout or "").strip().splitlines()
        raise PredictError(msg[-1] if msg else f"MeltScope exit {p.returncode}")
    try:
        return json.loads(p.stdout)
    except ValueError as e:
        raise PredictError(f"MeltScope's answer is not JSON: {p.stdout[:200]!r}") from e


def from_prediction(pred: Dict) -> Dict:
    """The bases of Homo1/Homo2 and the heteroduplex labels from MeltScope's
    answer: {"1", "2", "het", "warnings", "order"}."""
    sp = pred.get("species") or []
    by = {s.get("name"): s for s in sp}
    h1, h2 = by.get("Homo1") or {}, by.get("Homo2") or {}
    a1, a2 = h1.get("allele"), h2.get("allele")
    if not a1 or not a2:
        raise PredictError("MeltScope's answer has no Homo1/Homo2 alleles")
    het = [by[n].get("label", "") for n in ("Hetero1", "Hetero2") if n in by]
    return {"1": a1, "2": a2, "het": het, "warnings": list(pred.get("warnings") or []),
            "order": [s.get("label", s.get("name", "")) for s in sp]}
