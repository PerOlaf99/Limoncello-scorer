"""The optics card of a run: what the instrument really did, from the data.

Nobody recorded the physical filters and beamsplitters, the run file states
only what the run settings assumed, and a green laser can be left off.  So
each run gets a card worked out from its own traces:

1. laser use -- blue only, green and blue, green left off (FAM reaches
   Ch3/Ch4 only through the green pass; with the green laser off nothing
   reaches them), or green switched on during the run (Ch3/Ch4 jump from
   the dark level to their normal background at one scan in every
   capillary; the optics are then measured after that scan);
2. filter group -- the cluster of runs with the same physical optics, from
   FAM's PMT-independent ratios (``models/optics_groups.json``, built by
   ``docs/optics_groups.py``); groups have no name until the operator gives
   one;
3. internal standard -- which channel and, by its colour, which dye it looks
   like (TAMRA, ROX, ATTO532), or none visible;
4. ladder -- an ET-ROX ladder in Ch1 (its FAM donor puts 20-35 % of each
   ladder peak into Ch2);
5. the bleed matrix (:mod:`optics_fingerprint`).

What the data says is "measured"; what the operator confirms is stored next
to it and wins.  Cards are kept under the library (``optics/<run>.json``),
so a test that redirects the library redirects them too.
"""

from __future__ import annotations

import datetime as _dt
import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional

import megabace_channels as MC
import optics_fingerprint as OF

CARD_VERSION = 3          # 2: the run-start check (a run continued after a stop); 3: current
GROUPS_PATH = Path(__file__).resolve().parent / "models" / "optics_groups.json"

GREEN_OFF = 0.001        # FAM into Ch3 and Ch4 below this on a green-and-blue run
BLUE_LIKE_CH4 = 0.15     # FAM into Ch4 above this on a green-and-blue run: green pass not used?
LADDER_CH2 = (0.10, 0.60)  # a Ch1 dye putting this much into Ch2: an ET (FAM-donor) dye

FIELDS = ("laser", "filter_group", "standard_channel", "standard_dye", "ladder")
LASER_CHOICES = ("blue only", "green and blue", "green laser off", "green laser on mid-run")
DYE_CHOICES = ("TAMRA", "ROX", "ATTO532", "other", "none")


# --------------------------------------------------------------------------- #
# reading the data
# --------------------------------------------------------------------------- #
def _g(fp, key):
    v = fp.get(key)
    return None if v is None else float(v)


def laser_use(stated_mode: str, fp: Dict[str, Any]) -> Dict[str, Any]:
    """{value, note} for the laser actually used."""
    c3, c4 = _g(fp, "2>3"), _g(fp, "2>4")
    mode = (stated_mode or "").lower()
    if c3 is None or c4 is None:
        return dict(value="green and blue" if "green" in mode else "blue only" if mode else "unknown",
                    note="too little sample signal to check; as stated")
    if "green" in mode:
        if c3 < GREEN_OFF and c4 < GREEN_OFF:
            return dict(value="green laser off",
                        note=f"set to Green And Blue, but nothing reaches Ch3/Ch4 "
                             f"(FAM {100 * c3:.2f} % / {100 * c4:.2f} %)")
        if c4 > BLUE_LIKE_CH4:
            return dict(value="green and blue",
                        note=f"FAM in Ch4 is {100 * c4:.0f} %, as on a blue-only run -- check")
        return dict(value="green and blue", note="")
    if mode:
        return dict(value="blue only", note="")
    return dict(value="unknown", note="the file states no laser mode")


def green_switch_on(folder, n_wells: int = 24, win: int = 100, step: int = 25,
                    ratio: float = 5.0, min_jump: float = 30.0,
                    dark: float = 15.0) -> Optional[Dict[str, Any]]:
    """Scan at which a green laser that was off at the start was switched on.

    With the green laser off, Ch3 and Ch4 sit at the detector's dark level;
    switched on, their background jumps to its normal level -- in every
    capillary at the same scan, because all are scanned together.  Per well:
    the low end (10th percentile) of Ch3+Ch4 in sliding windows; a step where
    the level after is at least *ratio* times the level before and at least
    *min_jump* counts higher, and the background stays raised to the end of
    the run (an internal standard's busy region rises and falls again).  The
    level before must be dark (at most *dark* counts: no excitation at all),
    and Ch2's background must not step with it -- material eluting raises
    every channel at once; a laser switched on raises only Ch3/Ch4.
    Accepted when at least 60 % of the wells step
    within 100 scans of their median.  {scan, wells, before, after} or None.
    """
    import analyzer_core as ac
    import numpy as np
    folder = Path(folder)
    files = [folder / f"{w}.rsd" for w in OF.WELLS if (folder / f"{w}.rsd").exists()]
    files = files[::max(1, len(files) // n_wells)][:n_wells]
    hits, levels = [], []
    for f in files:
        try:
            C = OF._channels(ac.load_trace(f))
        except Exception:                                  # noqa: BLE001
            C = None
        if C is None or len(C) < 8 * win:
            continue
        y = C[:, 2] + C[:, 3]
        starts = np.arange(0, len(y) - win, step)
        lev = np.array([np.percentile(y[s:s + win], 10) for s in starts])
        lev2 = np.array([np.percentile(C[s:s + win, 1], 10) for s in starts])
        k = 500 // step                                    # ~500 scans either side
        best = None
        for i in range(k, len(lev) - k):
            before, after = np.median(lev[i - k:i]), np.median(lev[i:i + k])
            end = np.median(lev[-k:])                     # a laser switched on stays on
            # dark before (no excitation at all), and the sample channel does
            # not step with it (that is material eluting, not a laser)
            s2b, s2a = np.median(lev2[i - k:i]), np.median(lev2[i:i + k])
            if (before <= dark and after - before >= min_jump and after >= ratio * max(before, 1.0)
                    and end - before >= min_jump and end >= 3.0 * max(before, 1.0)
                    and s2a <= 2.0 * max(s2b, 10.0)):
                gain = after / max(before, 1.0)
                if best is None or gain > best[0]:
                    best = (gain, int(starts[i] + win // 2), float(before), float(after))
        if best:
            # locate the step itself: first scan near it where the running
            # median of Ch3+Ch4 has risen clearly above the dark level;
            from scipy.ndimage import median_filter
            lo, hi = max(0, best[1] - 700), min(len(y), best[1] + 700)
            ym = median_filter(y[lo:hi], size=21, mode="nearest")
            # the first rise, not the middle of it: the background after a
            # switch-on can keep climbing through the busy part of the run
            up = np.nonzero(ym > best[2] + max(min_jump, 0.1 * (best[3] - best[2])))[0]
            hits.append(int(lo + up[0]) if len(up) else best[1])
            levels.append(best[2:])
    if len(files) == 0 or len(hits) < 0.6 * len(files):
        return None
    med = float(np.median(hits))
    close = [h for h in hits if abs(h - med) <= 100]
    if len(close) < 0.6 * len(files):
        return None
    lv = np.median(np.array(levels), 0)
    return dict(scan=int(med), wells=len(close), of=len(files),
                before=round(float(lv[0]), 1), after=round(float(lv[1]), 1))


def load_groups(path: Path = GROUPS_PATH) -> List[Dict[str, Any]]:
    try:
        return list(json.loads(Path(path).read_text()).get("groups") or [])
    except (OSError, ValueError):
        return []


def filter_group(laser: str, fp: Dict[str, Any], groups=None) -> Dict[str, Any]:
    """{id, name, distance, n_runs} of the nearest group of runs with the same
    laser use; id None when no group is close (distance in group spreads)."""
    groups = load_groups() if groups is None else groups
    cls = {"blue only": "blue", "green and blue": "green+blue", "green laser on mid-run": "green+blue",
           "green laser off": "green-off"}.get(laser)
    cand = [g for g in groups if g.get("laser") == cls]
    if cls == "green-off" and cand:
        g = cand[0]
        return dict(id=g["id"], name=g.get("name", ""), distance=0.0, n_runs=g.get("n_runs"))
    c1, c3, c4 = _g(fp, "2>1"), _g(fp, "2>3"), _g(fp, "2>4")
    if not cand or None in (c1, c3, c4) or min(c1, c3, c4) <= 0:
        return dict(id=None, name="", distance=None, n_runs=None)
    x = (math.log10(c3 / c1), math.log10(c4))
    best = None
    for g in cand:
        (cx, cy), (sx, sy) = g["centroid"], g["spread"]
        d = math.hypot((x[0] - cx) / sx, (x[1] - cy) / sy)
        if best is None or d < best[0]:
            best = (d, g)
    d, g = best
    if d > 4:
        return dict(id=None, name="", distance=round(d, 1), n_runs=None)
    return dict(id=g["id"], name=g.get("name", ""), distance=round(d, 1), n_runs=g.get("n_runs"))


def standard_dye(channel: int, fp: Dict[str, Any]) -> str:
    """What a standard in *channel* (3 or 4) looks like by its colour, read
    with GT DyeSet2-type filters (580 nm on Ch3, 555 nm on Ch4).  A guess
    until a calibration plate gives measured references."""
    if channel == 3:
        r = _g(fp, "3>4")
        if r is None:
            return "unknown"
        if r < 0.15:
            return "ROX?"
        if 0.2 <= r <= 0.6:
            return "TAMRA?"
        return "unknown"
    if channel == 4:
        r = _g(fp, "4>3")
        if r is None:
            return "unknown"
        if 0.08 <= r <= 0.45:
            return "ATTO532?"
        return "unknown"
    return "unknown"


def standard(laser: str, fp: Dict[str, Any], n_wells: int) -> Dict[str, Any]:
    """{channel, dye, wells, note} of the internal standard seen in Ch3/Ch4."""
    if laser == "green laser off":
        return dict(channel=None, dye="none", wells=0, note="green laser off: no standard can show")
    n3, n4 = int(fp.get("n_3") or 0), int(fp.get("n_4") or 0)
    need = max(OF.MIN_WELLS, n_wells // 4)
    if max(n3, n4) < need:
        return dict(channel=None, dye="none", wells=max(n3, n4), note="no standard visible in Ch3/Ch4")
    ch = 3 if n3 >= n4 else 4
    return dict(channel=ch, dye=standard_dye(ch, fp), wells=max(n3, n4), note="")


def ladder(fp: Dict[str, Any], n_wells: int) -> Dict[str, Any]:
    n1, r = int(fp.get("n_1") or 0), _g(fp, "1>2")
    if n1 < max(OF.MIN_WELLS, n_wells // 4) or r is None:
        return dict(value="none", note="")
    if LADDER_CH2[0] <= r <= LADDER_CH2[1]:
        return dict(value="ET-ROX in Ch1",
                    note=f"each ladder peak puts ~{100 * r:.0f} % of its height into Ch2")
    return dict(value="a dye in Ch1", note=f"{100 * r:.0f} % of it reaches Ch2")


def measure(folder, n_wells: int = 32) -> Dict[str, Any]:
    """The measured card of one run folder."""
    import analyzer_core as ac
    folder = Path(folder)
    first = next((folder / f"{w}.rsd" for w in OF.WELLS if (folder / f"{w}.rsd").exists()), None)
    stated = MC.run_optics(ac.load_trace(first)) if first else {}
    sw = green_switch_on(folder) if "green" in (stated.get("laser_mode") or "").lower() else None
    start = sw["scan"] + 50 if sw else 0
    fp = OF.fingerprint_run(folder, n_wells=n_wells, start=start)
    n = min(n_wells, sum(1 for w in OF.WELLS if (folder / f"{w}.rsd").exists()))
    las = laser_use(stated.get("laser_mode", ""), fp)
    if sw:
        las = dict(value="green laser on mid-run",
                   note=f"green laser switched on at scan ~{sw['scan']} (Ch3+Ch4 background "
                        f"{sw['before']:.0f} -> {sw['after']:.0f} counts in {sw['wells']}/{sw['of']} wells); "
                        f"optics measured after it")
    grp = filter_group(las["value"], fp)
    std = standard(las["value"], fp, n)
    lad = ladder(fp, n)
    import run_restart as RR
    start = RR.check(folder)
    import current_qc as CQ
    cur = CQ.measure(folder)
    warn = []
    if start["restart"]:
        warn.append(start["note"])
    if cur["bad"]:
        warn.append(CQ.run_warning(cur))
    if las["value"] == "green laser off":
        warn.append("green laser off: no internal standard in this run")
    if sw:
        warn.append(f"green laser switched on at scan ~{sw['scan']}: no internal standard before it")
    if las["note"] and las["value"] not in ("green laser off", "green laser on mid-run"):
        warn.append(las["note"])
    if sw and not std["channel"]:
        std["note"] = (f"no standard visible after scan ~{sw['scan']} -- it probably passed the "
                       f"detector before the green laser came on")
    if lad["value"] == "ET-ROX in Ch1":
        warn.append("ladder peaks also show in the sample channel (Ch2)")
    if std["channel"] and std["dye"] == "unknown":
        warn.append(f"standard in Ch{std['channel']}: dye not recognised")
    return dict(version=CARD_VERSION, run=folder.name, folder=str(folder),
                measured_at=_dt.datetime.now().isoformat(timespec="seconds"),
                stated=stated, fingerprint=fp,
                green_switch=sw, start=start, current=cur,
                measured=dict(laser=las["value"], filter_group=grp,
                              standard_channel=std["channel"], standard_dye=std["dye"],
                              ladder=lad["value"]),
                notes=dict(laser=las["note"], standard=std["note"], ladder=lad["note"]),
                warnings=warn, confirmed={})


# --------------------------------------------------------------------------- #
# storage: measured card plus the operator's confirmations
# --------------------------------------------------------------------------- #
def _path(run: str) -> Path:
    import mark_library
    return mark_library.LIBRARY_DIR / "optics" / f"{mark_library._safe_name(run)}.json"


def load(folder, recompute: bool = False) -> Dict[str, Any]:
    """The run's card: from the library when measured before (same version),
    else measured now and stored.  Confirmations are kept on a re-measure."""
    folder = Path(folder)
    p = _path(folder.name)
    old = {}
    try:
        old = json.loads(p.read_text())
    except (OSError, ValueError):
        pass
    if old and not recompute and old.get("version") == CARD_VERSION:
        return old
    card = measure(folder)
    card["confirmed"] = dict(old.get("confirmed") or {})
    _save(card)
    return card


def _save(card: Dict[str, Any]) -> None:
    import mark_library
    p = _path(card["run"])
    try:
        p.parent.mkdir(parents=True, exist_ok=True)
        mark_library._atomic_write(p, card)
    except OSError:
        pass


def confirm(card: Dict[str, Any], **fields) -> Dict[str, Any]:
    """Store the operator's values (``None`` clears one).  ``filter_group``
    takes a name for the measured group, which is also written to the groups
    file so every run in it shows the name."""
    conf = dict(card.get("confirmed") or {})
    for k, v in fields.items():
        if k not in FIELDS:
            raise KeyError(k)
        if v in (None, ""):
            conf.pop(k, None)
        else:
            conf[k] = v
    conf["at"] = _dt.datetime.now().isoformat(timespec="seconds")
    card["confirmed"] = conf
    _save(card)
    gid = (card.get("measured", {}).get("filter_group") or {}).get("id")
    if fields.get("filter_group") and gid is not None:
        name_group(gid, fields["filter_group"])
    return card


def name_group(gid: int, name: str, path: Path = GROUPS_PATH) -> None:
    try:
        data = json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return
    for g in data.get("groups") or []:
        if g.get("id") == gid:
            g["name"] = name
    Path(path).write_text(json.dumps(data, indent=1))


def value(card: Dict[str, Any], field: str) -> Any:
    """The confirmed value when there is one, else the measured one."""
    conf = card.get("confirmed") or {}
    if field in conf:
        return conf[field]
    return (card.get("measured") or {}).get(field)


# --------------------------------------------------------------------------- #
# text
# --------------------------------------------------------------------------- #
def _group_text(g) -> str:
    if isinstance(g, str):
        return g
    if not g or g.get("id") is None:
        return "no known group" + (f" (nearest {g['distance']} spreads away)" if g and g.get("distance") else "")
    name = g.get("name") or "unnamed"
    return f"group {g['id']}: {name} ({g.get('n_runs')} runs)"


def summary(card: Dict[str, Any]) -> str:
    """One line for a panel."""
    std_ch, dye = value(card, "standard_channel"), value(card, "standard_dye")
    std = f"standard Ch{std_ch} {dye}" if std_ch else "no standard"
    mark = " ✓" if card.get("confirmed") else ""
    return (f"{value(card, 'laser')} · {_group_text(value(card, 'filter_group'))} · {std} · "
            f"ladder: {value(card, 'ladder')}{mark}")


def lines(card: Dict[str, Any]) -> List[str]:
    """The full card as text lines."""
    st, fp, conf = card.get("stated") or {}, card.get("fingerprint") or {}, card.get("confirmed") or {}
    m, notes = card.get("measured") or {}, card.get("notes") or {}

    def row(label, field, text):
        c = f"   ✓ confirmed: {conf[field]}" if field in conf else ""
        return f"{label:<20} {text}{c}"

    out = [f"Optics card -- {card.get('run')}", ""]
    out.append("Stated in the file (what the run settings assumed)")
    out.append(f"{'  chemistry':<20} {st.get('chemistry') or '-'} ({st.get('application') or '-'})")
    out.append(f"{'  laser mode':<20} {st.get('laser_mode') or '-'}")
    out.append(f"{'  beamsplitters':<20} {' / '.join(st.get('beamsplitters') or []) or '-'}")
    for i in range(4):
        out.append(f"{'  Ch%d' % (i + 1):<20} {(st.get('dyes') or [''] * 4)[i] or '-'}  "
                   f"{(st.get('filters') or [''] * 4)[i] or ''}")
    out.append("")
    out.append("Measured from the traces")
    out.append(row("  laser", "laser", m.get("laser") + (f" -- {notes['laser']}" if notes.get("laser") else "")))
    out.append(row("  filter group", "filter_group", _group_text(m.get("filter_group"))))
    std = (f"Ch{m['standard_channel']}, looks like {m['standard_dye']}" if m.get("standard_channel")
           else (notes.get("standard") or "none"))
    out.append(row("  internal standard", "standard_channel", std))
    if "standard_dye" in conf:
        out.append(f"{'':<20}    ✓ dye confirmed: {conf['standard_dye']}")
    out.append(row("  ladder", "ladder", m.get("ladder") + (f" -- {notes['ladder']}" if notes.get("ladder") else "")))
    cu = card.get("current") or {}
    if cu.get("plate") is not None:
        out.append(f"{'  run current':<20} plate {cu['plate']:g} µA; "
                   + (f"bad in {len(cu['bad'])}: {' '.join(cu['bad'])}" if cu.get("bad") else "no capillary under 85 %"))
    sr = card.get("start") or {}
    if sr.get("scan") is not None:
        out.append(f"{'  run start':<20} "
                   + ("continued after a stop? " if sr.get("restart") else "fresh run: ")
                   + f"first DNA at scan ~{sr['scan']} (fresh runs at {sr.get('voltage'):g} kV: "
                     f"near {sr.get('expected')})")
    out.append("")
    out.append("Bleed matrix (height in channel k per unit in channel j, lower envelope)")
    out.append("  from \\ into     Ch1     Ch2     Ch3     Ch4   wells")
    for j in range(1, 5):
        cells = []
        for k in range(1, 5):
            v = fp.get(f"{j}>{k}")
            cells.append("   -  " if j == k else ("   ·  " if v is None else f"{v:7.4f}"))
        out.append(f"  Ch{j} dye     " + " ".join(cells) + f"   {fp.get(f'n_{j}', 0):>4}")
    if card.get("warnings"):
        out.append("")
        out += [f"⚠ {w}" for w in card["warnings"]]
    return out
