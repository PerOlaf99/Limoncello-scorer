"""Plates (Run01, Run02… of one plate in one folder) whose runs were made at
different temperatures, by the .rsd's own record; and where the typed
comment disagrees with that record."""
import csv, re, sys, collections
sys.path.insert(0, "/home/per/Limoncello-scorer")
from pathlib import Path
from ctce import plate_of
rows = list(csv.DictReader(open(Path(__file__).with_name("runs.csv"))))
_cy = {r["dir"]: r for r in csv.DictReader(open(Path(__file__).with_name("cyc.csv")))}
for r in rows:
    c = _cy.get(r["dir"], {})
    r["cycling"] = c.get("cycling", "")
    r["cyc_period"] = c.get("cyc_period", "")
def tnum(s):
    try: return float(s)
    except (TypeError, ValueError): return None
PAIR = re.compile(r"(\d{2}(?:[.,]\d)?)\s*°?\s*C?\s*[-–/]?\s*(\d{2}(?:[.,]\d)?)\s*°?\s*C?")
def comment_range(c):
    """The cycling range typed in the comment, e.g. 'CTCE (56C-53C)x20',
    'macro 57-54', '55-52C': high > low by 2-6 C.  PCR and gradient ranges
    (low-high, wide) are skipped."""
    best = None
    for m in PAIR.finditer(c or ""):
        a, b = (float(x.replace(",", ".")) for x in m.groups())
        if not (35 <= b < a <= 75 and 2 <= a - b <= 6):
            continue
        ctx = (c[max(0, m.start() - 15):m.start()]).lower()
        if "pcr" in ctx or "grad" in ctx:
            continue
        near = any(k in ctx for k in ("ctce", "macro", "cycl", "("))
        if best is None or (near and not best[2]):
            best = (a, b, near)
    return best[:2] if best else None
for r in rows:
    r["T"] = tnum(r["T_first"]); r["cr"] = comment_range(r["comment"])
    r["cyc"] = r.get("cycling", "")
g = collections.defaultdict(list)
for r in rows:
    g[(str(Path(r["dir"]).parent), plate_of(r["run"]))].append(r)
def key_ok(r): return r["T"] is not None and r["cyc"] == "cycling"
plates = []
for (par, pl), v in g.items():
    v = sorted(v, key=lambda r: r["run"])
    cy = [r for r in v if key_ok(r)]
    if len(cy) < 2 or len({r["T"] for r in cy}) < 2:
        continue
    plates.append((par, pl, v))
plates.sort(key=lambda t: (t[1][4:6] + t[1][2:4] + t[1][0:2]) if re.match(r"\d{6}", t[1]) else "~" + t[1])
cnt = collections.Counter(r["cyc"] for r in rows)
mism = [r for r in rows if key_ok(r) and r["cr"] and abs(r["cr"][0] - r["T"]) > 0.15]
print("runs", len(rows), "| cycling detection:", dict(cnt))
print("plates with >=2 cycling runs at different .rsd temperatures:", len(plates))
print("cycling runs whose comment's range disagrees with the .rsd:", len(mism),
      "of", sum(1 for r in rows if key_ok(r) and r["cr"]), "with a readable range")
with open(Path(__file__).with_name("plates_two_temps.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["folder", "plate", "run", "rsd_T", "cycling", "comment_range", "comment_disagrees",
                "wells", "scans", "comment", "path"])
    for par, pl, v in plates:
        for r in v:
            cr = f"{r['cr'][0]:g}-{r['cr'][1]:g}" if r["cr"] else ""
            dis = "yes" if r["cr"] and r["T"] is not None and abs(r["cr"][0] - r["T"]) > 0.15 else ""
            w.writerow([Path(par).name, pl, r["run"], r["T_first"], r["cyc"], cr, dis,
                        r["n"], r["n_scans"], r["comment"], r["dir"]])
