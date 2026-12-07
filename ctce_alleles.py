"""Allele fractions for a CTCE plate, without assuming which allele is WT.

LCM spots carry whatever variants the tissue has, and many of them do not
co-migrate with the internal standard's mutant.  So the plate's peaks are
labelled as alleles in the order they appear -- allele 1 runs first -- and
every well gets a fraction per allele.  Which allele is WT is a separate
fact (bulk "fat slice" scan, or normal tissue in the section) and is applied
afterwards with :func:`mutant_fraction`.

Per plate:

1. the internal standard is placed in every well and the wells are aligned
   on it (:mod:`snp_genotyping`); its crosstalk is taken off the sample
   channel (:func:`snp_genotyping.unbleed`);
2. each well's peaks in the product window are found, and a smaller peak
   just behind a much taller one (Taq stutter / +A) is folded into it;
3. peak positions pooled over the plate give the plate's species; species
   ahead of the standard's long homo -> hetero gap are homoduplexes (the
   alleles), those behind it heteroduplexes;
4. per well, each allele's share = its homoduplex height plus half of each
   heteroduplex (a heteroduplex is one strand of each of two alleles; the
   two tallest homoduplexes of the well are taken as its parents), over the
   total.  Heteroduplexes so small they carry no height add nothing.
"""
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np
from scipy.signal import find_peaks

import snp_genotyping as sg

WINDOW = (-0.15, 1.30)     # product window, in standard spans from Homo1
MIN_PROM_NOISE = 5.0       # a peak stands this many noise units clear
MIN_PROM_REL = 0.04        # ... and this share of the well's tallest peak
STUTTER_SCANS = (6, 30)    # a stutter shoulder sits this far behind its parent
STUTTER_REL = 0.4          # ... at most this share of its height
SPECIES_BW = 3.0           # scans: smoothing of the pooled peak positions
SPECIES_MIN_WELLS = 0.05   # share of wells (at least 3) that must show a species
SPECIES_MIN_REL = 0.15     # ... as a peak at least this share of the well's tallest
COUNT_MIN_REL = 0.05       # a species under this share of the well's tallest carries no height
SPECIES_MERGE = 6          # scans: species closer than this are one
MATCH_SCANS = 6            # a well's peak this close to a species is that species


@dataclass
class Species:
    index: int                 # 1, 2, ... in migration order (alleles and heteroduplexes apart)
    position: float            # on the plate's reference axis (scans)
    u: float                   # (position - Homo1) / standard span
    kind: str                  # "homo" (an allele) or "hetero"
    wells: int = 0             # wells showing it

    @property
    def label(self) -> str:
        return f"allele {self.index}" if self.kind == "homo" else f"het {self.index}"


@dataclass
class WellAlleles:
    well: str
    fractions: Dict[int, float] = field(default_factory=dict)   # allele index -> share 0..1
    homo: Dict[int, float] = field(default_factory=dict)        # allele index -> height
    hetero: Dict[int, float] = field(default_factory=dict)      # het index -> height
    unresolved: float = 0.0    # heteroduplex share whose second parent is not seen
    flags: List[str] = field(default_factory=list)


@dataclass
class PlateAlleles:
    note: str
    ref: List[float]
    alleles: List[Species]
    heteros: List[Species]
    wells: Dict[str, WellAlleles]


def _peaks(s: np.ndarray, x: np.ndarray, sig: float):
    top = float(s.max())
    if top <= 0:
        return []
    pk, _ = find_peaks(s, prominence=max(MIN_PROM_NOISE * sig, MIN_PROM_REL * top), distance=4)
    kept = []
    for i in sorted(pk, key=lambda i: x[i]):
        if any(STUTTER_SCANS[0] <= x[i] - qx <= STUTTER_SCANS[1] and s[i] <= STUTTER_REL * qy
               for qx, qy in kept):
            continue
        kept.append((float(x[i]), float(s[i])))
    return kept


def _species(peaks_by_well: Dict[str, list], lo: float, hi: float) -> List[float]:
    grid = np.arange(lo, hi, 1.0)
    dens = np.zeros_like(grid)
    for pk in peaks_by_well.values():
        if not pk:
            continue
        top = max(h for _, h in pk)
        for x, h in pk:
            dens += (h / top) * np.exp(-0.5 * ((grid - x) / SPECIES_BW) ** 2)
    need = max(3, SPECIES_MIN_WELLS * len(peaks_by_well))
    cand, _ = find_peaks(dens, distance=SPECIES_MERGE)
    out = []
    for i in cand:
        support = sum(1 for pk in peaks_by_well.values() if pk and any(
            abs(x - grid[i]) <= MATCH_SCANS and h >= SPECIES_MIN_REL * max(q for _, q in pk) for x, h in pk))
        if support >= need:
            out.append(float(grid[i]))
    return out


def plate_alleles(docs, base_order: str = "ACTG", rows: Optional[dict] = None) -> Optional[PlateAlleles]:
    """Allele fractions for every well of one plate (see the module doc).
    None when no internal standard is found."""
    if rows is None:
        rows = sg.genotype_plate(docs, base_order=base_order)
    if not rows:
        return None
    note = next(iter(rows.values())).get("plate_note", "")
    from plate_overlay import _col_for
    scol, icol = _col_for(note, "sample", base_order), _col_for(note, "standard", base_order)
    std = sg.std_from_rows(rows)
    ref = sg.plate_reference(std)
    if scol is None or icol is None or not ref or len(ref) < 2:
        return None
    arrs = {w: np.asarray(getattr(d, "acgt", d), float) for w, d in docs.items()}
    aligned, ref = sg.align_plate(arrs, rows, "piecewise", ref=ref)
    span = ref[-1] - ref[0]
    lo, hi = ref[0] + WINDOW[0] * span, ref[0] + WINDOW[1] * span
    bands = [int(round(r)) for r in ref]
    peaks, traces = {}, {}
    for w, a in aligned.items():
        s = sg.flatten(a[:, scol])
        y = sg.flatten(a[:, icol])
        s = sg.unbleed(s, y, [b for b in bands if 0 <= b < len(s)])
        x = np.arange(len(s), dtype=float)
        m = (x >= lo) & (x <= hi)
        if m.sum() < 10:
            continue
        sig = sg.noise_sigma(s)
        traces[w] = (x[m], s[m])
        peaks[w] = _peaks(s[m], x[m], sig)
    pos = _species(peaks, lo, hi)
    # the standard's long homo -> hetero gap splits homoduplexes from heteroduplexes
    gap = (ref[1] + ref[2]) / 2 if len(ref) >= 3 else ref[0] + 0.55 * span
    homos = [p for p in pos if p < gap]
    hets = [p for p in pos if p >= gap]
    alleles = [Species(i + 1, p, round((p - ref[0]) / span, 3), "homo") for i, p in enumerate(homos)]
    heteros = [Species(i + 1, p, round((p - ref[0]) / span, 3), "hetero") for i, p in enumerate(hets)]
    out = {}
    for w, pk in peaks.items():
        wa = WellAlleles(w)

        top = max((h for _, h in pk), default=0.0)

        def height(p):
            near = [h for x, h in pk if abs(x - p) <= MATCH_SCANS and h >= COUNT_MIN_REL * top]
            return max(near) if near else 0.0
        for sp in alleles:
            wa.homo[sp.index] = height(sp.position)
            sp.wells += wa.homo[sp.index] > 0
        for sp in heteros:
            wa.hetero[sp.index] = height(sp.position)
            sp.wells += wa.hetero[sp.index] > 0
        share = dict(wa.homo)
        het = sum(wa.hetero.values())
        present = sorted((i for i, h in wa.homo.items() if h > 0), key=lambda i: -wa.homo[i])
        if het > 0:
            parents = present[:2]
            for i in parents:
                share[i] += het / 2
            if len(parents) < 2:
                wa.unresolved = het / 2 * (2 - len(parents))
                wa.flags.append("heteroduplex without a second allele seen")
        total = sum(share.values()) + wa.unresolved
        if total <= 0:
            wa.flags.append("no product")
        else:
            wa.fractions = {i: v / total for i, v in share.items()}
        out[w] = wa
    return PlateAlleles(note, list(ref), alleles, heteros, out)


def mutant_fraction(wa: WellAlleles, wt: int) -> Optional[float]:
    """1 - the share of allele *wt* (the WT allele, known from normal tissue)."""
    if not wa.fractions:
        return None
    return 1.0 - wa.fractions.get(wt, 0.0)


def allele_nearest(pa: PlateAlleles, band: int) -> Optional[int]:
    """The allele nearest the standard's band *band* (0 = Homo1, 1 = Homo2)."""
    if not pa.alleles or band >= len(pa.ref):
        return None
    return min(pa.alleles, key=lambda a: abs(a.position - pa.ref[band])).index

