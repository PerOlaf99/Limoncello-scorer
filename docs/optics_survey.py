"""Per run: optics settings from the rsd footer and FAM bleed (Ch k / Ch2 at the
unsaturated main Ch2 peak, baseline-corrected).  Writes a CSV."""
import sys, csv, numpy as np
sys.path.insert(0, "/home/per/Limoncello-scorer")
from pathlib import Path
import analyzer_core as ac
roots = [Path("/run/media/per/NVMe Disk")]
runs = sorted({p.parent for p in roots[0].rglob("B02.rsd")})
rows = []
for run in runs:
    wells = sorted(run.glob("[A-H][01][0-9].rsd"))[:96:4]
    ratios, meta = [], None
    for f in wells:
        try:
            d = ac.load_trace(f)
        except Exception:
            continue
        C = getattr(d, "channels", None)
        if C is None or np.shape(C)[1] < 4:
            continue
        C = np.asarray(C, float)
        if meta is None:
            ff = d.footer_fields or {}
            meta = dict(app=ff.get("APPLICATION", ""), chem=ff.get("NAME", ""), laser=ff.get("LASER MODE", ""),
                        bsA=ff.get("BEAMSPLITTER A", ""), bsB=ff.get("BEAMSPLITTER B", ""), bsC=ff.get("BEAMSPLITTER C", ""),
                        filters=";".join(ff.get("CHANNEL FILTERS") or []), dyes=";".join(ff.get("CHANNEL DYES") or []),
                        bases="".join(ff.get("CHANNEL BASES") or []),
                        pmt=f'{(d.run_params or {}).get("PMT Voltage1","")}/{(d.run_params or {}).get("PMT Voltage2","")}')
        B = np.column_stack([C[:, c] - ac.background_baseline(C[:, c], 101) for c in range(4)])
        m = int(np.argmax(B[:, 1]))
        if C[max(0, m-3):m+4, 1].max() >= 60000 or B[m, 1] < 2000:
            continue
        ratios.append([B[m, c] / B[m, 1] for c in range(4)])
    if meta is None:
        continue
    r = np.median(ratios, 0) if len(ratios) >= 3 else [np.nan] * 4
    rows.append(dict(run=run.name, folder=str(run.parent), n=len(ratios), **meta,
                     ch1=round(r[0], 3), ch3=round(r[2], 3), ch4=round(r[3], 3)))
out = sys.argv[1]
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(len(rows), "runs ->", out)
