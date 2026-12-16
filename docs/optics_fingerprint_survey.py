"""Fingerprint the real optics of every run on a disk (see optics_fingerprint).

One row per distinct run (copies in several folders are counted once: same
run name and same B02/first-well file size).  Writes a CSV with the run's
stated optics, the instrument, PMT voltages and the measured bleed matrix.

    python docs/optics_fingerprint_survey.py ROOT OUT.csv
"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import analyzer_core as ac                       # noqa: E402
import optics_fingerprint as F                   # noqa: E402

root, out = Path(sys.argv[1]), sys.argv[2]
runs, seen = [], set()
for f in sorted(root.rglob("*.rsd")):
    run = f.parent
    if run in seen:
        continue
    seen.add(run)
    runs.append(run)
keys, rows = set(), []
for i, run in enumerate(runs):
    first = next((run / f"{w}.rsd" for w in F.WELLS if (run / f"{w}.rsd").exists()), None)
    if first is None:
        continue
    key = (run.name, first.stat().st_size)
    if key in keys:
        continue
    keys.add(key)
    try:
        d = ac.load_trace(first)
    except Exception:                                  # noqa: BLE001
        continue
    ff, rp = d.footer_fields or {}, d.run_params or {}
    row = dict(run=run.name, folder=str(run.parent),
               app=ff.get("APPLICATION", ""), chem=ff.get("NAME", ""), laser=ff.get("LASER MODE", ""),
               bs="/".join(ff.get(f"BEAMSPLITTER {k}", "") for k in "ABC" if ff.get(f"BEAMSPLITTER {k}")),
               filters=";".join(ff.get("CHANNEL FILTERS") or []), dyes=";".join(ff.get("CHANNEL DYES") or []),
               instrument=rp.get("Instrument ID", ""), machine=ff.get("MACHINE ID", ""),
               pmt=f'{rp.get("PMT Voltage1", "")}/{rp.get("PMT Voltage2", "")}')
    row.update(F.fingerprint_run(run))
    rows.append(row)
    if i % 200 == 0:
        print(i, len(runs), flush=True)
fields = list(rows[0])
for r in rows:
    fields += [k for k in r if k not in fields]
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)
print(len(rows), "distinct runs ->", out)
