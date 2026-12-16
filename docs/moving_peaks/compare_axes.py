"""Which time axis lines the main peak up best, across wells and between runs?"""
import sys; sys.path.insert(0, "/home/per/Limoncello-scorer"); sys.path.insert(0, ".")
import numpy as np, front as FR, moving as M
from pathlib import Path
runs = {"110214 (53/53 C)": ("/run/media/per/NVMe Disk/Chris_96", "110214_P2F6_96tumorsRun0"),
        "220822 (52/54 C)": ("/run/media/per/NVMe Disk/2019-2023/130421_010323", "220822_P2F6_Luca_SamplesRun0")}
defs = {"scan": lambda v, x: x, "scan - front": lambda v, x: x - v["f"],
        "charge Q": lambda v, x: v["Q"][x], "Q - Q(front)": lambda v, x: v["Q"][x] - v["Q"][v["f"]],
        "Q / Q(front)": lambda v, x: v["Q"][x] / max(v["Q"][v["f"]], 1)}
for plate, (root, pre) in runs.items():
    V = {}
    for n in "12":
        V[n] = {}
        for w in M.WELLS:
            p = Path(root) / (pre + n) / f"{w}.rsd"
            if p.exists():
                A, Q, f, hc = FR.axes(p); V[n][w] = dict(A=A, Q=Q, f=f, hc=hc)
        tops = {w: v["A"][:, 2].max() for w, v in V[n].items()}; hm = np.median(list(tops.values()))
        med = np.median([int(np.argmax(v["A"][:, 2])) for v in V[n].values()])
        for w, v in V[n].items():
            ys = v["A"][:, 2] - np.median(v["A"][:, 2])
            v["m"] = M.main_apex(ys, int(med - 400), int(med + 400))
            v["skip"] = ys[v["m"]] < 0.1 * hm or v["m"] - v["f"] < 200
    ws = [w for w in V["1"] if w in V["2"] and not V["1"][w]["skip"] and not V["2"][w]["skip"]]
    print(f"=== {plate}: {len(ws)} wells; no current in {sum(not V[n][w]['hc'] for n in '12' for w in ws)} traces")
    print("  front scan: Run01 median %d (IQR %d-%d), Run02 median %d (IQR %d-%d)" % (
        np.median([V['1'][w]['f'] for w in ws]), *np.percentile([V['1'][w]['f'] for w in ws], [25, 75]),
        np.median([V['2'][w]['f'] for w in ws]), *np.percentile([V['2'][w]['f'] for w in ws], [25, 75])))
    for name, fn in defs.items():
        a = np.array([fn(V["1"][w], V["1"][w]["m"]) for w in ws], float)
        b = np.array([fn(V["2"][w], V["2"][w]["m"]) for w in ws], float)
        cv = lambda x: 100 * np.std(x) / abs(np.mean(x))
        co = np.polyfit(a, b, 1); res = b - np.polyval(co, a)
        print(f"  {name:13s} main peak spread across wells: Run01 {cv(a):5.2f}%  Run02 {cv(b):5.2f}%  | "
              f"Run02 from Run01: r={np.corrcoef(a, b)[0, 1]:.3f}, residual {100 * np.std(res) / abs(np.mean(b)):.2f}%")
