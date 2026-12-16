"""Retrain the CTCE engine on the operator's review verdicts.

Every verdict saved by the review window (:mod:`ctce_review`) sits in the
mark library under the well's ``ctce_review`` key, with the engine's answer
at the time -- including the exact model inputs (``engine.features``).  So a
reviewed well is a training example without re-reading its trace:

    verdict "correct"  -> the engine's peaks were right: mutant if they hold
                          any heteroduplex or mutant homoduplex, else wild type
    verdict "wrong"    -> the operator's clicked peaks decide, the same way
    "bad_pcr", "unsure" -> left out

The reviewed wells are added to the 96-tumour and SIDS training set with a
weight (they are checked by eye, and come from the studies the base set
lacks), the model is refitted, and -- when there are reviews from at least
two runs -- old and new are compared on each reviewed run left out in turn.
The new model is written beside the current one; the engine keeps using
``models/ctce_gen1.npz`` until the operator installs the new file.

    python3 ctce_retrain.py                  # report, write models/ctce_reviewed.npz
    python3 ctce_retrain.py --weight 10 --out OUT.npz
"""

from __future__ import annotations

import argparse
import collections
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

import ctce_engine as E
import mark_library

HERE = Path(__file__).resolve().parent
TRAIN_DIR = HERE / "docs" / "moving_peaks"
OUT = HERE / "models" / "ctce_reviewed.npz"


def is_mutant(peaks) -> bool:
    """A peak list says mutant when any peak is not the wild-type homoduplex."""
    return any((p.get("duplex") or "wt/wt") != "wt/wt" for p in peaks or [])


def label_of(rec: Dict[str, Any]) -> Optional[int]:
    """1 mutant, 0 wild type, None when the verdict gives no label."""
    v = rec.get("verdict")
    if v == "correct":
        eng = rec.get("engine") or {}
        if eng.get("no_product"):
            return None
        return int(is_mutant(eng.get("peaks")))
    if v == "wrong":
        return int(is_mutant(rec.get("peaks")))
    return None


def reviewed_rows(runs=None) -> List[Dict[str, Any]]:
    """One row per labelled review: run, well, label, the stored model inputs,
    and the engine/model version that produced them."""
    runs = mark_library.runs() if runs is None else runs
    out = []
    for entry in runs:
        for well, e in (entry.get("wells") or {}).items():
            rec = (e or {}).get("ctce_review")
            if not isinstance(rec, dict):
                continue
            y = label_of(rec)
            feats = ((rec.get("engine") or {}).get("features") or {})
            if y is None or not all(k in feats for k in E.FEATURES):
                continue
            out.append(dict(run=str(entry.get("run")), well=well, y=y,
                            x=[float(feats.get(k) or 0) for k in E.FEATURES],
                            engine_call=(rec.get("engine") or {}).get("call"),
                            p_old=(rec.get("engine") or {}).get("p_mutant"),
                            version=(rec.get("engine") or {}).get("engine")))
    return out


def base_rows() -> Tuple[np.ndarray, np.ndarray]:
    """The 96-tumour + SIDS training set the shipped model was fitted on."""
    sys.path.insert(0, str(TRAIN_DIR))
    cwd = os.getcwd()
    os.chdir(TRAIN_DIR)
    try:
        import train_all as TA
        assert TA.FEAT == E.FEATURES, "feature lists differ"
        rows = [r for r in TA.load_96t() + TA.load_sids()
                if r["y"] in ("wt", "mut") and r["no_product"] == "0"]
        X, y = TA.xy(rows)
    finally:
        os.chdir(cwd)
    return X, y


def _model():
    from sklearn.ensemble import HistGradientBoostingClassifier
    return HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, class_weight="balanced")


def fit(Xb, yb, rev: List[Dict[str, Any]], weight: float):
    X = np.vstack([Xb] + ([np.array([r["x"] for r in rev])] if rev else []))
    y = np.concatenate([yb, np.array([r["y"] for r in rev], int)])
    w = np.concatenate([np.ones(len(yb)), np.full(len(rev), float(weight))])
    return _model().fit(X, y, sample_weight=w)


def _calls(p):
    return np.where(p >= E.P_MUTANT, 1, np.where(p <= E.P_WILD, 0, -1))


def _summary(y, p) -> str:
    c = _calls(np.asarray(p, float))
    y = np.asarray(y)
    right = int(((c == 1) & (y == 1)).sum() + ((c == 0) & (y == 0)).sum())
    wrong = int(((c == 1) & (y == 0)).sum() + ((c == 0) & (y == 1)).sum())
    unsure = int((c == -1).sum())
    return f"right {right}, wrong {wrong}, uncertain {unsure} of {len(y)}"


def evaluate(Xb, yb, rev, weight) -> List[str]:
    """Leave each reviewed run out: the shipped model vs one refitted with the
    other runs' reviews, on the left-out run."""
    runs = sorted({r["run"] for r in rev})
    lines = []
    if len(runs) < 2:
        return ["(reviews from one run only: no left-out comparison yet)"]
    old_m = E.default_model()
    ys, po, pn = [], [], []
    for run in runs:
        test = [r for r in rev if r["run"] == run]
        train = [r for r in rev if r["run"] != run]
        clf = fit(Xb, yb, train, weight)
        Xt = np.array([r["x"] for r in test])
        p_new = clf.predict_proba(Xt)[:, 1]
        p_old = old_m.predict(Xt) if old_m is not None else np.full(len(test), 0.5)
        y = [r["y"] for r in test]
        lines.append(f"  {run[:44]:44s} old: {_summary(y, p_old)}   new: {_summary(y, p_new)}")
        ys += y
        po += list(p_old)
        pn += list(p_new)
    lines.append(f"  {'all runs':44s} old: {_summary(ys, po)}   new: {_summary(ys, pn)}")
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--weight", type=float, default=5.0, help="weight of a reviewed well (default 5)")
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args(argv)
    rev = reviewed_rows()
    if not rev:
        print("No labelled reviews in the library yet (verdicts correct / wrong).")
        return 1
    print(f"{len(rev)} reviewed wells from {len({r['run'] for r in rev})} runs: "
          f"{sum(r['y'] for r in rev)} mutant, {sum(1 - r['y'] for r in rev)} wild type")
    print("engine call vs your label:", dict(collections.Counter(
        (r["engine_call"], "mutant" if r["y"] else "wild type") for r in rev)))
    Xb, yb = base_rows()
    print("\nLeft-out runs (old = shipped model, new = refitted without that run):")
    for ln in evaluate(Xb, yb, rev, a.weight):
        print(ln)
    clf = fit(Xb, yb, rev, a.weight)
    version = f"{E.ENGINE_VERSION}-reviewed-{len(rev)}"
    E.export_model(clf, E.FEATURES, a.out, version=version)
    print(f"\nWrote {a.out} ({version}).  The engine still uses {E.MODEL_PATH.name}; "
          f"to use the new model, copy it over that file (it is in git, so it can be undone).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
