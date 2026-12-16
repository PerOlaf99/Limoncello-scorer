"""MegaBACE spectral channels: what each physical channel sees, per chemistry.

Work in *physical* channels (Ch1..Ch4, the PMTs), never in base letters.  The
base a channel stands for depends on the chemistry -- with DYEnamic ET
terminators Ch2 is "G", with ET primers it is "C", and on genotyping and CTCE
runs it is no base at all -- so a base letter says nothing stable about where
a signal is.  The run file states its own optics (see :func:`run_optics`).

Our samples are always FAM-labelled and read on **Ch2** (520DF20).  FAM's
emission is broad, so it shows up in every channel; how much depends on the
beamsplitters and filters, which the user can change, and on the PMT
voltages.  Measure the bleed per run, do not assume it.

Tables from the MegaBACE 500 and 1000 Planning Guide (tables 3-1..3-5) and
the MegaBACE 4000 User's Guide (appendix D):

=========================  ========  =========  ===========  ===========  =========================
Chemistry                  Ch1       Ch2        Ch3          Ch4          Beamsplitters
=========================  ========  =========  ===========  ===========  =========================
DYEnamic ET terminators    T R6G     G R110     C ROX        A TAMRA      A 540DRLP, B 595DRLP,
                           555DF20   520DF20    610LP        585DF20      C 570DRXR
ET primers                 A R6G     C R110     T ROX        G TAMRA      as above
SNuPe                      A R6G     G R110     C ROX        T TAMRA      as above
Genotyping filter set 2    ET-ROX    FAM        NED / TAMRA  HEX / VIC    A 540DRLP, B 570DRLP
                           610DF20   520DF20    580DF20      555DF20
Genotyping filter set 1    ET-ROX    FAM        HEX          TET          A 540DRLP, B 555DRLP
                           610DF20   520DF20    565DF20      545DF20
=========================  ========  =========  ===========  ===========  =========================

Lasers (MegaBACE 1000): a 488 nm argon-ion (blue) laser and, on dual-laser
instruments, a 532 nm solid-state (green) laser.  Laser mode "Blue": all
four dyes excited at 488 nm (sequencing; the ET dyes take their energy from a
FAM-type donor).  "Green And Blue": the blue line excites dyes 1-2 (Ch1, Ch2)
on the forward scan and the green line dyes 3-4 (Ch3, Ch4) on the return
scan.  "Green": all four at 532 nm.

Assay roles in our genotyping/CTCE runs: Ch1 = ET-ROX size ladder (energy
transfer: FAM donor, ROX acceptor, so it is excited by the blue laser);
Ch2 = FAM sample; an internal standard labelled TAMRA or ATTO532 is read
in Ch3 and/or Ch4 (green laser).
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional

SAMPLE_CHANNEL = 2            # physical channel of the FAM-labelled sample

# chemistry -> per-channel (label, filter); beamsplitters
CHEMISTRIES: Dict[str, Dict[str, Any]] = {
    "DYEnamic ET terminators": dict(
        channels=[("T: ET-R6G", "555DF20"), ("G: ET-R110", "520DF20"),
                  ("C: ET-ROX", "610LP"), ("A: ET-TAMRA", "585DF20")],
        bases="TGCA", beamsplitters=("540DRLP", "595DRLP", "570DRXR"), laser="Blue"),
    "ET primers": dict(
        channels=[("A: ET-R6G", "555DF20"), ("C: ET-R110", "520DF20"),
                  ("T: ET-ROX", "610LP"), ("G: ET-TAMRA", "585DF20")],
        bases="ACTG", beamsplitters=("540DRLP", "595DRLP", "570DRXR"), laser="Blue"),
    "SNuPe": dict(
        channels=[("A: R6G", "555DF20"), ("G: R110", "520DF20"),
                  ("C: ROX", "610LP"), ("T: TAMRA", "585DF20")],
        bases="AGCT", beamsplitters=("540DRLP", "595DRLP", "570DRXR"), laser="Blue"),
    "Genotyping filter set 2": dict(
        channels=[("ET-ROX", "610DF20"), ("FAM", "520DF20"),
                  ("NED / TAMRA", "580DF20"), ("HEX / VIC", "555DF20")],
        bases="", beamsplitters=("540DRLP", "570DRLP"), laser="Green And Blue"),
    "Genotyping filter set 1": dict(
        channels=[("ET-ROX", "610DF20"), ("FAM", "520DF20"),
                  ("HEX", "565DF20"), ("TET", "545DF20")],
        bases="", beamsplitters=("540DRLP", "555DRLP"), laser="Green And Blue"),
}

# dyes read with the green laser: an internal standard in one of these
_GREEN_DYES = ("TAMRA", "ATTO", "NED", "HEX", "VIC", "TET", "JOE")


def run_optics(doc) -> Dict[str, Any]:
    """The optics a trace file states for itself: application, chemistry
    name, laser mode, beamsplitters, and per physical channel its dye, base
    and filter (lists indexed Ch1..Ch4; "" where the file says nothing)."""
    ff = dict(getattr(doc, "footer_fields", None) or {})

    def four(key):
        v = list(ff.get(key) or [])
        return [str(x).strip() for x in (v + [""] * 4)[:4]]

    dyes = four("CHANNEL DYES")
    if not any(dyes):
        dyes = [str(x).strip() for x in (list(getattr(doc, "dyes", None) or []) + [""] * 4)[:4]]
    return dict(
        application=str(ff.get("APPLICATION", "")).strip(),
        chemistry=str(ff.get("NAME", "")).strip(),
        laser_mode=str(ff.get("LASER MODE", "")).strip(),
        beamsplitters=[str(ff.get(f"BEAMSPLITTER {k}", "")).strip() for k in "ABC"
                       if ff.get(f"BEAMSPLITTER {k}")],
        dyes=dyes, bases=four("CHANNEL BASES"), filters=four("CHANNEL FILTERS"))


def channel_label(optics: Dict[str, Any], channel: int) -> str:
    """'Ch2 FAM 520DF20' -- the dye (and filter) the file names; for a
    sequencing chemistry also the base, 'Ch2 G (ET-R110)'.  Never a base on
    its own: on genotyping and CTCE runs the base letters mean nothing."""
    i = channel - 1
    dye = optics["dyes"][i] if 0 <= i < 4 else ""
    base = optics["bases"][i] if 0 <= i < 4 else ""
    filt = optics["filters"][i] if 0 <= i < 4 else ""
    if base and dye:
        txt = f"Ch{channel} {base} ({dye})"
    elif dye:
        txt = f"Ch{channel} {dye}"
    else:
        txt = f"Ch{channel}"
    return f"{txt} {filt}".strip() if filt else txt


def standard_channels(optics: Optional[Dict[str, Any]] = None,
                      library_cols: Optional[List[int]] = None) -> List[int]:
    """Physical channels that may carry an internal standard (and so must not
    be read as plain FAM bleed): the channels the library's standard marks
    sit on when known, else -- on a green-and-blue run -- Ch3 and Ch4.
    *library_cols* are physical channels (1-based)."""
    if library_cols:
        return sorted({int(c) for c in library_cols if 1 <= int(c) <= 4 and int(c) != SAMPLE_CHANNEL})
    if optics and "green" in optics.get("laser_mode", "").lower():
        return [3, 4]
    if optics:
        return [i + 1 for i, d in enumerate(optics.get("dyes", []))
                if i + 1 != SAMPLE_CHANNEL and any(g in d.upper() for g in _GREEN_DYES)
                and "ET-" not in d.upper()]
    return []


def ladder_channels(optics: Optional[Dict[str, Any]] = None) -> List[int]:
    """Channels named ET-ROX on a genotyping run (the size ladder)."""
    if not optics or optics.get("application", "").lower() != "genotyping":
        return []
    return [i + 1 for i, d in enumerate(optics.get("dyes", [])) if d.upper() == "ET-ROX"]
