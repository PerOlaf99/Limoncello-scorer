"""Score the SNP engine on the REV3L #672/#673 runs with an internal standard
against Per's hand calls (scans 2202/2203, answer_keys/rev3l_genotypes.csv).

    PYTHONPATH=. python tools/genotyping_qc/benchmark_rev3l.py

The standard is placed from the REV3L_672 template (ctce_standard), built from
Per's marks on 100309 Run03 and Run04.  Agreement counts wells both called."""
import collections
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from analyzer_core import load_trace  # noqa: E402
import snp_genotyping as sg  # noqa: E402

DATA = Path("/run/media/per/NVMe Disk/Backup MegaBACE/MB2_ALL_DATA_240215/Old Data/DataVr")
KEY = Path("/run/media/per/NVMe Disk/limoncello-data/answer_keys/rev3l_genotypes.csv")
# scan 2203 pages -> runs (the sheets name the run as "100309 Run3" etc.)
PAGES = {"39": "100309Run06", "40": "100309Run03", "41": "100309Run04", "42": "100309Run05"}
OTHER = ("100309Run02", "110309Run05")      # with a standard, no sheet found
CALLED = ("hom1", "hom2", "het")


def main():
    key = collections.defaultdict(dict)
    for r in csv.DictReader(open(KEY)):
        if r["scan"] == "2203" and r["page"] in PAGES:
            key[PAGES[r["page"]]][r["well"]] = r["code"].replace("het12", "het")
    tot = agr = 0
    for run in list(PAGES.values()) + list(OTHER):
        docs = {f.stem: load_trace(f, base_order="ACTG")
                for f in sorted((DATA / run).glob("*.rsd")) if len(f.stem) == 3}
        rows = sg.genotype_plate(docs, base_order="ACTG", run_name=run, template="REV3L_672")
        calls = collections.Counter(r["genotype"] or "no-call" for r in rows.values())
        line = f"{run:14s} {dict(calls)}"
        if run in key:
            both = [(t, rows[w]["call"]) for w, t in key[run].items()
                    if t in CALLED and rows[w]["call"] in CALLED]
            ok = sum(t == e for t, e in both)
            per = sum(t in CALLED for t in key[run].values())
            tot, agr = tot + len(both), agr + ok
            line += f" | Per called {per}, both {len(both)}, agree {ok}"
        print(line)
    print(f"TOTAL agree {agr}/{tot} = {100 * agr / max(tot, 1):.1f}%")


if __name__ == "__main__":
    main()
