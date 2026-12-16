"""Train the general engine on both studies and export it for ctce_engine.

  python export_model.py                 -> ../../models/ctce_gen1.npz
  python export_model.py --without P2F6 OUT.npz   (a fragment held out, for testing)
"""
import sys
sys.path.insert(0, "/home/per/Limoncello-scorer")
import numpy as np
import train_all as TA
import ctce_engine as E

hold = None; out = "/home/per/Limoncello-scorer/models/ctce_gen1.npz"
if "--without" in sys.argv:
    i = sys.argv.index("--without"); hold = sys.argv[i + 1]; out = sys.argv[i + 2]
assert TA.FEAT == E.FEATURES, "feature lists differ"
rows = [r for r in TA.load_96t() + TA.load_sids()
        if r["y"] in ("wt", "mut") and r["no_product"] == "0" and r["fragment"] != hold]
X, y = TA.xy(rows)
clf = TA.model().fit(X, y)
E.export_model(clf, E.FEATURES, out, version=E.ENGINE_VERSION + ("" if hold is None else f"-without-{hold}"))
m = E.TreeModel(out)
d = np.abs(m.predict(X[:3000]) - clf.predict_proba(X[:3000])[:, 1]).max()
print(f"{out}: {len(rows)} wells ({y.sum()} mutants); max |numpy - sklearn| = {d:.2e}")
