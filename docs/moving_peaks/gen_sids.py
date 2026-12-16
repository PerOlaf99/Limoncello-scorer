"""Feature extraction for the SIDS plates (same engine as gen_engine.py)."""
import json, csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gen_engine as GE
if __name__ == "__main__":
    idx = json.load(open("sids_index.json"))
    jobs = []
    for key, dirs in idx.items():
        k, f = key.split("|")
        seen = {}
        for d in dirs: seen.setdefault(Path(d).name, d)
        for d in seen.values(): jobs.append((k, f, d))
    print(len(jobs), "runs", flush=True)
    rows = []
    with ProcessPoolExecutor(5) as ex:
        for (k, f, d), res in zip(jobs, ex.map(GE.plate_features, [d for *_, d in jobs], chunksize=2)):
            for r in res: r["fragment"] = f; r["sids_plate"] = k
            rows += res
    keys = ["sids_plate", "fragment", "plate", "well", "no_product", "main_rel", "H_rel", "sat", "xtalk", "n_sig",
            "zmax_before", "zmax_after", "hmax_before", "hmax_after", "extra_frac",
            "pair_ratio_off", "pair_ratio_h", "pair_min_h", "shape_dev",
            "sym_score", "sym_hr", "sym_ar", "sym_min_h", "sym_min_z", "sym_squeezed", "sym_gap_w", "sym_off_ratio", "offsets"]
    with open("sids_features.csv", "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore"); wr.writeheader()
        for r in rows: wr.writerow(r)
    print(len(rows), "wells written")
