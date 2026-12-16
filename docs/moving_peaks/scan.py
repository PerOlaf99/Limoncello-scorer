"""Every run folder on the NVMe disk: the temperature recorded in the .rsd
(first and last well), the run start, and the instrument comment."""
import sys, os, csv, re
sys.path.insert(0, "/home/per/Limoncello-scorer")
from pathlib import Path
from multiprocessing import Pool
import analyzer_core as ac
ROOT = Path("/run/media/per/NVMe Disk")
OUT = Path(__file__).with_name(os.environ.get("OUTF", "runs.csv"))

def one(d):
    rsds = sorted(p for p in Path(d).iterdir() if p.suffix.lower() == ".rsd")
    row = dict(dir=d, run=Path(d).name, n=len(rsds))
    for tag, p in (("first", rsds[0]), ("last", rsds[-1])):
        try:
            doc = ac.load_trace(p)
            rp = getattr(doc, "run_params", None) or {}
            row[f"T_{tag}"] = rp.get("Temperature", "")
            if tag == "first":
                row["V"] = rp.get("Run Voltage", "")
                row["start"] = rp.get("Run start time", "")
                f = getattr(doc, "footer_fields", None) or {}
                row["comment"] = " | ".join(l.strip() for l in str(f.get("COMMENT") or "")
                                            .replace("\r", "\n").split("\n") if l.strip())
                row["n_scans"] = doc.n_scans
                if os.environ.get("NOCYC"): raise StopIteration
                cyc, score, per = ac.temperature_cycling(getattr(doc, "current", None))
                row["cycling"] = cyc; row["cyc_period"] = per
        except StopIteration:
            pass
        except Exception as e:                       # noqa: BLE001
            row[f"T_{tag}"] = f"ERR {type(e).__name__}"
    return row

def dirs():
    for dp, dn, fn in os.walk(ROOT):
        if any(f.lower().endswith(".rsd") for f in fn):
            yield dp

if __name__ == "__main__":
    ds = (sorted(dirs()) if not os.environ.get("ONLY") else
          [l.strip() for l in open(os.environ["ONLY"]) if l.strip()])
    print(len(ds), "run folders", flush=True)
    keys = ["dir", "run", "n", "T_first", "T_last", "V", "start", "n_scans", "cycling", "cyc_period", "comment"]
    with Pool(6) as pool, open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, keys, extrasaction="ignore"); w.writeheader()
        for i, r in enumerate(pool.imap_unordered(one, ds, chunksize=4)):
            w.writerow(r)
            if i % 500 == 0: print(i, flush=True)
    print("done")
