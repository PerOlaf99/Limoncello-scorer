"""Score the SNP engine on the REV3L runs with an internal standard against
Per's hand calls (scans 2202/2203, answer_keys/rev3l_genotypes.csv).

    PYTHONPATH=. python tools/genotyping_qc/benchmark_rev3l.py

The standard is placed from the assay's template in ctce_standard: REV3L_672
(Per's marks on 100309 Run03/Run04) and REV3L_668 (his marks on 090309 Run01,
with allele 4 on its ladder).  Genotypes are compared in Per's notation
("2", "1/2", "2/4") over the wells both called; allele 4 is scored apart."""
import collections
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from analyzer_core import load_trace  # noqa: E402
import snp_genotyping as sg  # noqa: E402

DATA = Path("/run/media/per/NVMe Disk/Backup MegaBACE/MB2_ALL_DATA_240215/Old Data/DataVr")
KEY = Path("/run/media/per/NVMe Disk/limoncello-data/answer_keys/rev3l_genotypes.csv")
# (scan, page) of Per's sheet -> (run folder, template)
SHEETS = {
    ("2203", "39"): ("100309Run06", "REV3L_672"), ("2203", "40"): ("100309Run03", "REV3L_672"),
    ("2203", "41"): ("100309Run04", "REV3L_672"), ("2203", "42"): ("100309Run05", "REV3L_672"),
    ("2203", "1"): ("050309Run05", "REV3L_668"), ("2202", "45"): ("050309Run06", "REV3L_668"),
    ("2202", "48"): ("060309Run01", "REV3L_668"), ("2202", "46"): ("060309Run02", "REV3L_668"),
    ("2202", "47"): ("060309Run03", "REV3L_668"), ("2202", "59"): ("060309Run04", "REV3L_668"),
    ("2203", "2"): ("090309Run01", "REV3L_668"), ("2203", "3"): ("090309Run02", "REV3L_668"),
    ("2203", "4"): ("090309Run03", "REV3L_668"), ("2203", "5"): ("090309Run04", "REV3L_668"),
}
GENOTYPE = {"hom1": "1", "hom2": "2", "hom4": "4", "het12": "1/2", "het14": "1/4",
            "het23": "2/3", "het24": "2/4"}


def main():
    key = collections.defaultdict(dict)
    for r in csv.DictReader(open(KEY)):
        k = (r["scan"], r["page"])
        if k in SHEETS and r["code"] in GENOTYPE:
            key[SHEETS[k]][r["well"]] = GENOTYPE[r["code"]]
    tot = collections.defaultdict(collections.Counter)
    for (run, tpl), truth in sorted(key.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        docs = {f.stem: load_trace(f, base_order="ACTG")
                for f in sorted((DATA / run).glob("*.rsd")) if len(f.stem) == 3}
        rows = sg.genotype_plate(docs, base_order="ACTG", run_name=run, template=tpl)
        c = collections.Counter()
        for w, k in truth.items():
            e = rows[w]["genotype"]
            if not e:
                c["engine no-call"] += 1
                continue
            c["agree" if e == k else "differ"] += 1
            if "4" in k:
                c["Per 4"] += 1
                c["Per 4 matched"] += e == k
            elif "4" in e:
                c["false 4"] += 1
        tot[tpl].update(c)
        print(f"{tpl}  {run:12s} {dict(c)}")
    for tpl, c in tot.items():
        n = c["agree"] + c["differ"]
        line = f"TOTAL {tpl}: agree {c['agree']}/{n} = {100 * c['agree'] / n:.1f}%, engine no-call {c['engine no-call']}"
        if c["Per 4"]:
            line += f"; allele 4: {c['Per 4 matched']}/{c['Per 4']} of Per's matched, {c['false 4']} false"
        print(line)


if __name__ == "__main__":
    main()
