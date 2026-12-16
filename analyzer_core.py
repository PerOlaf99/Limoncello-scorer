"""
Core data loading and processing for the Limoncello CE Analyzer.
Wraps best_basecaller configs and optional Cimarron-style DSP stages.
"""
from __future__ import annotations

import os
import inspect
import re
import struct
import sys
import warnings
from pathlib import Path
from dataclasses import dataclass, field
from typing import Optional, List, Dict, Any, Tuple

import numpy as np

# ---------------------------------------------------------------------------
# Locate the bundled basecaller package
# ---------------------------------------------------------------------------
# The caller is vendored at the repository root (``cimarron_basecaller/`` +
# ``configs.py``).  Keep an env-var override for users who keep the caller
# elsewhere (``BEST_BASECALLER_RELEASE``), and fall back to the historical
# release layout (a sibling ``BEST_BASECALLER_RELEASE/`` folder inside the
# distributed zip).  No developer-specific absolute paths remain.
_ROOT = Path(__file__).resolve().parent
_PKG_SEARCH = []
_env = os.environ.get("BEST_BASECALLER_RELEASE")
if _env:
    _PKG_SEARCH.append(Path(_env).expanduser())
_PKG_SEARCH += [
    _ROOT,                                  # vendored at the repo root
    _ROOT / "BEST_BASECALLER_RELEASE",      # bundled release folder
    _ROOT.parent / "BEST_BASECALLER_RELEASE",  # sibling of the app folder
]
for _p in _PKG_SEARCH:
    if (_p / "cimarron_basecaller").is_dir():
        if str(_p) not in sys.path:
            sys.path.insert(0, str(_p))
        break

BASECALLER_AVAILABLE = False

try:
    from cimarron_basecaller.rsd_io import read_rsd, to_acgt_trace
except ImportError:
    read_rsd = to_acgt_trace = None  # type: ignore

try:
    from cimarron_basecaller.scf_io import read_scf
except ImportError:
    read_scf = None  # type: ignore

try:
    from cimarron_basecaller.spacing_caller import track_bases
except ImportError:
    track_bases = None  # type: ignore

try:
    from configs import CONFIGS as BB_CONFIGS
except ImportError:
    BB_CONFIGS = {}

BASECALLER_AVAILABLE = track_bases is not None


# ---------------------------------------------------------------------------
# Analysis parameter set (Sequence Analyzer "knobs")
# ---------------------------------------------------------------------------
@dataclass
class AnalysisSettings:
    """Mirrors typical CE Sequence Analyzer / basecall settings."""

# Basecaller version (see BASECALLER_VERSIONS)
    basecaller: str = "mb1000_accuracy"

    # Channel / dye
    base_order: str = "ACTG"  # channel -> base, MegaBACE default (Ch1=A,Ch2=C,Ch3=T,Ch4=G)

    # Baseline
    baseline_method: str = "percentile"  # percentile | none
    baseline_window: int = 151

    # Smoothing
    smooth_enable: bool = True
    smooth_window: int = 5  # odd Savitzky-Golay style window if used later

    # Spectral separation
    spectral_enable: bool = True
    position_adaptive_spectral: bool = True

    # Mobility
    mobility_enable: bool = True

    # Band filter / deconv
    use_gaussian_reconstruction: bool = True
    gaussian_recon_segment_size: int = 384
    gaussian_recon_noise_reg: float = 0.05
    use_multipass_wiener: bool = False

    # Spacing tracker
    use_combined_channel_score: bool = True
    channel_peak_bonus: float = 0.7
    pullback_weight: float = 0.008
    ema_alpha: float = 0.08
    window_frac_lo: float = 0.70
    window_frac_hi: float = 1.30
    local_norm_window: int = 1800
    pullback_profile_enable: bool = True
    pullback_frac: float = 0.33
    pullback_start: float = 0.008
    pullback_end: float = 0.001

    # Display / signal region
    signal_start: int = 0
    signal_end: int = 0  # 0 = full

    # View
    view_mode: str = "processed"  # raw | baseline | processed | called
    # Baseline correction of what is shown (and measured by a drag): the
    # slow background broader than this many scans is taken off every trace
    baseline_correct: bool = False
    baseline_correct_window: int = 101
    # Smoothing of what is shown (and measured by a drag), before the
    # baseline is taken off; see SMOOTH_METHODS
    display_smooth: bool = False
    display_smooth_method: str = "Savitzky-Golay"
    display_smooth_window: int = 7

    # AnalysisSettings fields that map 1:1 onto real track_bases kwargs.
    # (Every name here is accepted by the vendored cimarron_basecaller; knobs
    # that no longer exist in the caller -- multi-pass Wiener, a separate
    # hard-zone deconvolution, a `pullback_profile` tuple -- are intentionally
    # absent.)
    _KNOB_MAP = {
        "use_gaussian_reconstruction": "use_gaussian_reconstruction",
        "gaussian_recon_segment_size": "gaussian_recon_segment_size",
        "gaussian_recon_noise_reg": "gaussian_recon_noise_reg",
        "use_combined_channel_score": "use_combined_channel_score",
        "channel_peak_bonus": "channel_peak_bonus",
        "pullback_weight": "pullback_weight",
        "ema_alpha": "ema_alpha",
        "local_norm_window": "local_norm_window",
        "baseline_window": "baseline_window",
    }

    def to_track_kwargs(self) -> Dict[str, Any]:
        """Map settings -> ``track_bases`` kwargs.

        For a named preset in :data:`configs.CONFIGS` the preset is
        authoritative and only knobs the user has actually changed from their
        defaults override it.  A name that is *not* a preset (or when the
        caller/config module is missing) falls back to the scalar UI knobs.
        The returned dict contains only keywords the vendored
        ``cimarron_basecaller.track_bases`` accepts.
        """
        defaults = AnalysisSettings()
        if self.basecaller in BB_CONFIGS:
            kw: Dict[str, Any] = dict(BB_CONFIGS[self.basecaller])
        else:
            if BB_CONFIGS and self.basecaller not in ("raw_peaks", ""):
                warnings.warn(
                    f"Unknown basecaller preset {self.basecaller!r}; falling "
                    "back to the scalar UI knobs.", RuntimeWarning,
                    stacklevel=2)
            kw = dict(
                use_gaussian_reconstruction=self.use_gaussian_reconstruction,
                gaussian_recon_segment_size=self.gaussian_recon_segment_size,
                gaussian_recon_noise_reg=self.gaussian_recon_noise_reg,
                use_combined_channel_score=self.use_combined_channel_score,
                channel_peak_bonus=self.channel_peak_bonus,
                pullback_weight=self.pullback_weight,
                ema_alpha=self.ema_alpha,
                window_frac=(self.window_frac_lo, self.window_frac_hi),
                local_norm_window=self.local_norm_window,
                baseline_window=self.baseline_window,
            )
        kw.pop("base_order", None)  # app passes base_order explicitly

        for name, tkw in self._KNOB_MAP.items():
            if getattr(self, name) != getattr(defaults, name):
                kw[tkw] = getattr(self, name)
        if (self.window_frac_lo, self.window_frac_hi) != (
                defaults.window_frac_lo, defaults.window_frac_hi):
            kw["window_frac"] = (self.window_frac_lo, self.window_frac_hi)
        # position-adaptive spectral separation is only meaningful when
        # separation itself is enabled.
        if self.position_adaptive_spectral != defaults.position_adaptive_spectral:
            kw["position_adaptive_spectral"] = (
                self.position_adaptive_spectral and self.spectral_enable)
        return kw


BASECALLER_VERSIONS = {
    "pos_bonus07": "Best dual-aware (recommended; = mb1000 accuracy)",
    "pos_profile": "Max matched_bp (longer tail; = mb1000 length)",
    "hz_soften": "Mild mid-zone less deconv",
    "raw_peaks": "Minimal processing + envelope peaks",
    "mb1000_accuracy": "MB1000 · longest error-free run, high %ID (deep Q-trim)",
    "mb1000_length": "MB1000 · longest read at ID ≥95% (mid hard-zone)",
    "mb4000_accuracy": "MB4000 · = mb1000 accuracy (no MB4000 colour matrix bundled yet)",
    "mb4000_length": "MB4000 · = mb1000 length (no MB4000 colour matrix bundled yet)",
}


@dataclass
class TraceDocument:
    """One loaded well / file."""

    path: Path
    well: str
    raw: np.ndarray  # (n, 4) instrument order before map
    base_order: str
    acgt: np.ndarray  # (n, 4) A,C,G,T
    current: Optional[np.ndarray] = None  # raw current (µA x 10 for RSD)
    sequence: str = ""
    peak_positions: List[int] = field(default_factory=list)
    qualities: List[float] = field(default_factory=list)
    # the base caller's own processed trace (n, 4; A,C,G,T): colour-separated,
    # mobility-corrected, normalised and sharpened -- what the calls are made on
    processed: Optional[np.ndarray] = None
    settings_used: Optional[AnalysisSettings] = None
    source: str = "rsd"  # rsd | abi | scf | text
    meta: str = ""       # free-form instrument/source info for exports
    footer_fields: dict = field(default_factory=dict)  # decoded RSD run fields
    run_params: dict = field(default_factory=dict)  # run conditions from Text/ export
    # Every detector channel in PHYSICAL order (Ch1..ChN), however many the
    # instrument has -- four on a MegaBACE, five on a LIZ-capable ABI or a
    # five-dye instrument.  ``acgt`` stays the 4-column A,C,G,T view the base
    # caller and genotyping use; ``channels`` is what fragment sizing and the
    # viewer's extra channels read.  None: only ``acgt`` is known.
    channels: Optional[np.ndarray] = None
    dyes: List[str] = field(default_factory=list)   # dye per physical channel

    @property
    def n_channels(self) -> int:
        return n_channels(self)

    @property
    def n_scans(self) -> int:
        return int(self.acgt.shape[0])

    @property
    def current_ua(self) -> Optional[np.ndarray]:
        """RSD 'current' column is stored in tenths of µA -> divide by 10.
        Spurious tail samples are clamped to robust percentiles."""
        if self.current is None:
            return None
        c = np.asarray(self.current, dtype=float) / 10.0
        if c.size:
            lo = float(np.nanpercentile(c, 0.5))
            hi = float(np.nanpercentile(c, 99.9))
            c = np.clip(c, lo, hi)
        return c


def parse_rsd_footer(footer_raw) -> dict:
    """Decode a MegaBACE RSD footer into ``{label: value}``.

    The footer is a run of length-prefixed, NUL-terminated text fields in the
    order the instrument wrote them, e.g. ``R CODE``, ``PLATE ID``,
    ``SAMPLE NAME``, ``WELL ID``, ``BASE CALLER``, ``MACHINE ID`` and one
    ``BASE``/``DYE``/``FILTER`` group per channel.  Each field is stored as

        <label> NUL 0x05 <len> <value...>

    where ``0x05`` is the "string" type tag and ``<len>`` counts the value
    bytes (which include their own trailing NUL).

    Returns an empty dict for anything that is not a recognisable footer --
    a file with no footer is normal, so this never raises.
    """
    if not footer_raw:
        return {}
    if isinstance(footer_raw, str):
        footer_raw = footer_raw.encode("latin-1", "replace")
    b = bytes(footer_raw)
    out: dict = {}
    i = 0
    while i < len(b):
        end = b.find(b"\x00", i)
        if end < 0:
            break
        # A field is only valid if the byte after its NUL is the string tag
        # 0x05 and a length byte follows; anything else is padding between
        # fields, so resume one byte along instead of giving up.
        if b[end + 1: end + 2] != b"\x05" or end + 3 > len(b):
            i = end + 1
            continue
        n = b[end + 2]
        value = b[end + 3: end + 3 + n]
        label = b[i:end].decode("latin-1").strip()
        # Between fields the writer leaves type/length bytes (e.g. 0x01, 0x12)
        # that end up glued to the front of the next label; drop them so
        # "PLATE ID" is a key rather than "\x05\tPLATE ID".
        label = label.lstrip("".join(chr(c) for c in range(0x20))).strip()
        if label:
            text = value.decode("latin-1").rstrip("\x00").strip()
            out[label] = text
            # BASE / DYE / FILTER come once per channel, in channel order;
            # keep all four instead of only the last one.
            if label in ("BASE", "DYE", "FILTER"):
                out.setdefault(f"CHANNEL {label}S", []).append(text)
        i = end + 3 + n
    return out


def declared_dye_order(fields) -> str:
    """The dye order a trace file declares for itself, e.g. "TGCA", or "".

    Sequencing runs name the base on each of the four channels in their
    footer; genotyping runs leave BASE empty (only the dyes are named), so
    they declare nothing and the user's setting applies.
    """
    bases = (fields or {}).get("CHANNEL BASES") or []
    order = "".join(b.strip().upper()[:1] for b in bases[:4])
    return order if len(bases) >= 4 and sorted(order) == list("ACGT") else ""


# Field labels for the run-settings block recovered from the RSD binary, in
# the order the values appear. The 0x01/0x02 byte plus two floats sit between
# the settings and the PMT pair; that gap is why the PMT values are not simply
# the next two floats after the temperature.
_RSD_RUN_FIELDS = (
    ("Run Voltage", "kV", 1.0, 25.0),      # float 0
    ("Run time", "s", 20.0, 400.0),        # float 1
    ("Injection time", "s", 1.0, 400.0),   # float 2
    ("Injection voltage", "kV", 1.0, 40.0),  # float 3
    ("Temperature", "C", 10.0, 100.0),     # float 4
)
_RSD_PMT_RANGE = (100.0, 2000.0)


def parse_rsd_run_settings(footer_raw) -> dict:
    """Recover Run Voltage / time / Temperature / PMT from the RSD binary.

    The TLV footer ends at some offset and the remainder of the file is a
    fixed-layout binary block. Its first five floats are, in order, the run
    voltage, run time, injection time, injection voltage and temperature;
    four bytes and two small floats later come the two PMT voltages.

    The layout is *found*, not assumed: a candidate is accepted only when all
    five settings fall in the range an electrophoresis run can actually take
    (a capillary run is a few kV, tens of seconds, tens of degrees C) and the
    two later floats are plausible PMT settings. Scanning with bounds is what
    makes this safe -- trace data can contain any bit pattern, so an
    unvalidated "read 5 floats at a fixed offset" would eventually report a
    voltage of 3400 V on some well.

    Returns ``{}`` when no plausible block is found. That is a real case:
    a handful of wells have an unusual trailing structure, and the caller
    shows nothing rather than guessing.
    """
    if not footer_raw:
        return {}
    if isinstance(footer_raw, str):
        footer_raw = footer_raw.encode("latin-1", "replace")
    b = bytes(footer_raw)
    # The block spans base..base+31, so the last candidate base is len-32
    # (inclusive). Anything shorter cannot hold a full block.
    if len(b) < 32:
        return {}
    lo_pmt, hi_pmt = _RSD_PMT_RANGE
    for base in range(0, len(b) - 31):
        try:
            vals = struct.unpack_from("<5f", b, base)
        except struct.error:
            break
        ok = True
        for v, (_label, _unit, lo, hi) in zip(vals, _RSD_RUN_FIELDS):
            # Reject NaN/inf and out-of-range values. Comparing with a chain
            # of bounds also rejects NaN, since every NaN comparison is False.
            if not (lo <= v <= hi):
                ok = False
                break
        if not ok:
            continue
        pmt = struct.unpack_from("<2f", b, base + 24)
        if not (lo_pmt <= pmt[0] <= hi_pmt and lo_pmt <= pmt[1] <= hi_pmt):
            continue
        out = {}
        for (label, unit, _lo, _hi), v in zip(_RSD_RUN_FIELDS, vals):
            out[label] = f"{v:g}"
        out["PMT Voltage1"] = f"{pmt[0]:g}"
        out["PMT Voltage2"] = f"{pmt[1]:g}"
        return out
    return {}


def rsd_footer_summary(fields: dict) -> str:
    """One short, readable line describing an RSD run for ``TraceDocument.meta``.

    The raw footer bytes used to be shown verbatim in Comments -> Run info,
    which surfaced ``b'\\x00\\x00\\x00\\x00'`` for the header and a truncated
    ``b'R CODE\\x00\\x05\\x17...'`` for the footer instead of anything a user
    could read.  Prefer the fields that identify the run and its chemistry.
    """
    if not fields:
        return "RSD"
    order = ("R CODE", "PLATE ID", "SAMPLE NAME", "WELL ID", "MACHINE ID",
             "APPLICATION", "BASE CALLER", "NAME", "COMMENT")
    parts = [f"{k}={fields[k]}" for k in order if fields.get(k)]
    # Keep it to one line: the full set is available in Run info.
    return "RSD | " + ", ".join(parts[:5])


# ---------------------------------------------------------------------------
# MegaBACE "raw scan" text export (optional extras)
# ---------------------------------------------------------------------------
# The settings a user expects in "Run info" -- Run Voltage, Run time,
# Injection time/voltage, Temperature, PMT Voltage1/2 -- are read straight out
# of the .rsd by :func:`parse_rsd_run_settings`, so no export is needed for
# them. The instrument's tab-separated text export is still consulted when
# present, because it carries a few things the binary does not (plate name,
# instrument ID, base order, run start/stop). It is written next to the traces
# in a per-run ``Text/`` folder (e.g. ``Text/A01.txt``):
#
#     Run Info for the file : D:\Data\<plate>\A01.rsd
#     Sample name : A01
#     Run Voltage : 9
#     Temperature : 53
#     PMT Voltage1: 750          <- note: no space before the colon
#     Scan<TAB>Channel1<TAB>Channel2<TAB>Channel3<TAB>Channel4<TAB>Current
#     0<TAB>...
#
# Two details that a naive "split on ':'" parser gets wrong:
#   * the colon separator is inconsistently spaced ("Run Voltage :" vs
#     "PMT Voltage1:"), and values such as the Windows source path contain
#     their own colons -- split on the FIRST colon only;
#   * free-text fields (notably "Comment") continue onto following lines
#     that have no colon at all, e.g. the CTCE cycle program.
#
# These exports are optional -- most OY/ runs here have none -- so every reader
# below is best-effort and callers must cope with an empty result.

# Fields the user looks for first, in display order.
RUN_CONDITION_FIELDS = (
    "Run Voltage", "Run time", "Injection time", "Injection voltage",
    "Temperature", "PMT Voltage1", "PMT Voltage2",
)

# Header row that ends the metadata block.
_EXPORT_COL_HEADER = "channel1"

_run_export_cache: Dict[Tuple[str, int, int], dict] = {}


def _decode_export_bytes(raw: bytes) -> str:
    """Decode a text export, tolerating UTF-16/UTF-8/latin-1 and stray NULs.

    The encoding has to be *detected*, not guessed by try-order: Python's
    ``utf-16`` codec does not raise when the byte stream lacks a BOM, it just
    decodes as little-endian and yields silent garbage.  So decide from the
    BOM first, then from the NUL-byte pattern, and only fall back to
    single-byte decoders.
    """
    if raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
        enc = "utf-16" if raw[:2] == b"\xff\xfe" else "utf-16-be"
        return raw.decode(enc, errors="replace")
    head = raw[:4096]
    if head:
        # Real UTF-16 (BOM stripped or not) puts a NUL in every other byte.
        even_nul = head[0::2].count(0)
        odd_nul = head[1::2].count(0)
        pairs = len(head) // 2
        if pairs and (even_nul + odd_nul) / (2.0 * pairs) > 0.3:
            return raw.decode("utf-16-le" if odd_nul >= even_nul else "utf-16-be",
                              errors="replace")
    for enc in ("utf-8-sig", "cp1252", "latin-1"):
        try:
            text = raw.decode(enc)
        except UnicodeDecodeError:
            continue
        return text.replace("\x00", "")
    return raw.decode("latin-1", errors="replace")


def _split_export_key(line: str):
    """Return (key, value) if *line* starts a new field, else None."""
    if ":" not in line:
        return None
    key, _, value = line.partition(":")
    key = key.strip()
    # Guard against treating a continuation line that happens to contain a
    # colon as a new key: real keys are short words, never paths.
    if not key or len(key) > 40:
        return None
    if any(ch in key for ch in ("\\", "/")):
        return None
    return key, value.strip()


def parse_run_export(path) -> dict:
    """Parse the metadata block of a MegaBACE raw-scan text export.

    Returns a dict of the ``Key : Value`` pairs found above the channel
    header row.  Multi-line values (e.g. "Comment") are joined with newlines.
    Returns ``{}`` if the file is missing or has no recognisable header --
    callers must not assume any particular key is present.
    """
    path = Path(path)
    try:
        st = path.stat()
    except OSError:
        return {}
    ck = (str(path), int(st.st_mtime), int(st.st_size))
    if ck in _run_export_cache:
        return _run_export_cache[ck]
    try:
        with open(path, "rb") as fh:
            head = fh.read(8192)
    except OSError:
        return {}
    text = _decode_export_bytes(head)
    fields: Dict[str, str] = {}
    last: Optional[str] = None
    for raw_line in text.splitlines():
        line = raw_line.strip().strip("﻿")
        if not line:
            continue
        if _EXPORT_COL_HEADER in line.lower() and line.lower().startswith("scan"):
            break  # start of the numeric table; metadata ends here
        kv = _split_export_key(line)
        if kv is not None:
            key, value = kv
            if key in fields and value:
                fields[key] = f"{fields[key]}\n{value}".strip()
            else:
                fields[key] = value
            last = key
        elif last is not None:
            # Continuation of the previous (free-text) field.
            fields[last] = f"{fields[last]}\n{line}".strip()
    _run_export_cache[ck] = fields
    return fields


def find_run_export(run_dir, well: str) -> Optional[Path]:
    """Locate the text export for *well* inside run folder *run_dir*.

    The instrument writes them as ``<run_dir>/Text/<well>.txt``; a couple of
    alternative spellings/extensions are accepted so hand-copied exports are
    still picked up.  Returns ``None`` when the run has no export -- which is
    the normal case for the OY/ runs.
    """
    if not run_dir or not well:
        return None
    run_dir = Path(run_dir)
    if not run_dir.is_dir():
        return None
    names = [f"{well}.txt", f"{well}.csv", f"{well}.TXT", f"{well.lower()}.txt"]
    for sub in ("Text", "text", "TXT", "txt"):
        for name in names:
            cand = run_dir / sub / name
            if cand.is_file():
                return cand
    for name in names:
        cand = run_dir / name
        if cand.is_file():
            return cand
    return None


def load_run_params(path, well: str = "") -> dict:
    """Run conditions for the well at *path*, from its sibling text export.

    ``path`` is the trace file itself (e.g. ``A01.rsd``); the export is looked
    up beside it.  Returns ``{}`` when there is no export or no metadata.
    """
    path = Path(path)
    export = find_run_export(path.parent, well or path.stem)
    if export is None:
        return {}
    fields = parse_run_export(export)
    if fields:
        fields = dict(fields)
        fields.setdefault("_export", export.name)
    return fields


def run_params_summary(params: dict) -> List[Tuple[str, str]]:
    """Ordered ``(label, value)`` pairs for displaying run conditions.

    The seven headline fields come first, in the order a user reads them;
    everything else follows in file order.  Empty values are dropped.
    """
    if not params:
        return []
    lookup = {k.strip().lower(): v for k, v in params.items()}
    out: List[Tuple[str, str]] = []
    seen = set()
    for key in RUN_CONDITION_FIELDS:
        val = lookup.get(key.lower(), "")
        if val:
            out.append((key, val))
            seen.add(key.lower())
    for key, val in params.items():
        if key.startswith("_") or not val or key.strip().lower() in seen:
            continue
        out.append((key, val))
    return out


RFD_EXTS = (".rsd", ".RSD")
SCF_EXTS = (".scf", ".SCF")
ABI_EXTS = (".abi", ".ab1", ".fsa", ".FSA")
TEXT_EXTS = (".txt", ".tsv", ".csv", ".dat")
SUPPORTED_EXTS = RFD_EXTS + SCF_EXTS + ABI_EXTS + TEXT_EXTS
# Only instrument trace formats are auto-discovered in folders; text/CSV
# exports (Text/, *.txt, reports) are intentionally NOT listed.
DISCOVER_EXTS = RFD_EXTS + SCF_EXTS + ABI_EXTS

# Instrument-folder convention for which wells to show per data type (informational)
SOURCE_LABELS = {
    "rsd": "RSD (raw + current)",
    "scf": "SCF (std.)",
    "abi": "ABI / ThermoFisher (.ab1)",
    "text": "Text / CSV trace",
}


def _isnum(token: str) -> bool:
    try:
        float(token)
        return True
    except ValueError:
        return False


# Instrument logs that are numeric tables but not traces
TEXT_IGNORE_STEMS = ("cderr", "totalerr", "rferr", "runerr", "matrixerr")


def is_likely_trace_file(path: Path) -> bool:
    """Light filter so logs/reports (CDErr.txt, TotalErr.txt, *_report.txt)
    never pollute the file list. Known instrument log names are excluded
    outright; any other text file must contain at least one all-numeric row
    (the same rule the loader enforces on the full file)."""
    ext = path.suffix.lower()
    if ext not in {e.lower() for e in TEXT_EXTS}:
        return True
    if path.stem.lower().lstrip("_ ").startswith(TEXT_IGNORE_STEMS):
        return False
    try:
        with open(path, "r", errors="ignore") as f:
            for i, ln in enumerate(f):
                if i > 255:
                    break
                toks = ln.replace(",", " ").split()
                if toks and all(_isnum(t) for t in toks):
                    return True
            return False
    except OSError:
        return False


def discover_files(folders: List[Path]) -> List[Path]:
    files: List[Path] = []
    for folder in folders:
        if not folder.is_dir():
            continue
        for ext in DISCOVER_EXTS:
            files.extend(sorted(folder.glob(f"*{ext}")))
    # unique, preserve sorted order per folder
    seen = set()
    out = []
    for f in files:
        k = str(f.resolve())
        if k not in seen:
            seen.add(k)
            out.append(f)
    return out


def find_run_folders(root: Path, max_depth: int = 6) -> List[Path]:
    """Return the data folders under ``root`` (each directly containing trace
    files). A folder that directly holds trace files is itself a run folder;
    otherwise its subfolders are scanned (bounded by ``max_depth``). Adding a
    big project folder like an OY run collection therefore loads every run."""
    ext_lower = {e.lower() for e in DISCOVER_EXTS}
    out: List[Path] = []

    def walk(d: Path, depth: int):
        if depth > max_depth:
            return
        try:
            entries = sorted(d.iterdir(), key=lambda p: p.name)
        except OSError:
            return
        has_data = any(e.is_file() and e.suffix.lower() in ext_lower
                       for e in entries)
        if has_data:
            out.append(d)
            return  # data folder — don't descend further
        for e in entries:
            if e.is_dir() and not e.name.startswith("."):
                walk(e, depth + 1)

    walk(root, 0)
    return out


def discover_rsd(folders: List[Path]) -> List[Path]:
    """Legacy alias — RSD only."""
    files: List[Path] = []
    for folder in folders:
        if not folder.is_dir():
            continue
        for ext in RFD_EXTS:
            files.extend(sorted(folder.glob(f"*{ext}")))
    seen = set()
    out = []
    for f in files:
        k = str(f.resolve())
        if k not in seen:
            seen.add(k)
            out.append(f)
    return out


def acgt_index_for_channel(base_order: str, channel: int) -> int:
    """Column of a ``TraceDocument.acgt`` array holding a 1-based *channel*.

    ``acgt`` is always in A,C,G,T order, but the physical channel order is the
    plate's dye order -- "ACTG" on a MegaBACE, so Ch1=A, Ch2=C, Ch3=T, Ch4=G.
    Getting this backwards silently swaps the sample and standard channels, so
    route every channel lookup through here.  Kept here (headless) so the GUI,
    the scorer and the fragment sizer share one implementation.
    """
    order = (base_order or "ACTG").upper()
    if len(order) != 4 or set(order) != set("ACGT"):
        raise ValueError(f"Unexpected base_order {base_order!r}")
    if not 1 <= channel <= 4:
        raise ValueError(f"Channel must be 1..4, got {channel!r}")
    return "ACGT".index(order[channel - 1])


def n_channels(doc) -> int:
    """How many detector channels *doc* carries (4 unless it says more)."""
    ch = getattr(doc, "channels", None)
    if ch is not None and np.ndim(ch) == 2:
        return int(np.shape(ch)[1])
    acgt = getattr(doc, "acgt", None)
    return int(np.shape(acgt)[1]) if acgt is not None and np.ndim(acgt) == 2 else 4


def physical_channel(doc, channel: int, base_order: Optional[str] = None) -> np.ndarray:
    """The trace of physical *channel* (1-based) of *doc*.

    Read straight from ``doc.channels`` when the loader kept them, so it is
    the instrument's own channel whatever dye order is in use; otherwise from
    ``doc.acgt`` through the dye order (*base_order*, else the document's).
    """
    n = n_channels(doc)
    if not 1 <= int(channel) <= n:
        raise ValueError(f"Channel must be 1..{n}, got {channel!r}")
    ch = getattr(doc, "channels", None)
    if ch is not None and np.ndim(ch) == 2:
        return np.asarray(ch, float)[:, int(channel) - 1]
    order = base_order or getattr(doc, "base_order", None) or "ACGT"
    return np.asarray(doc.acgt, float)[:, acgt_index_for_channel(order, int(channel))]


def channel_dye(doc, channel: int) -> str:
    """The dye name the file gives for physical *channel*, or ""."""
    dyes = list(getattr(doc, "dyes", None) or [])
    return str(dyes[channel - 1]).strip() if 0 < channel <= len(dyes) else ""



def _reorder(ch: np.ndarray, base_order: str) -> np.ndarray:
    """Reorder columns from instrument order string -> A,C,G,T."""
    order = base_order.upper()
    if sorted(order) != ["A", "C", "G", "T"]:
        raise ValueError(f"Unexpected base_order {base_order!r}")
    base_to_col = {b: i for i, b in enumerate(order)}
    out = np.empty_like(ch)
    for target, base in enumerate("ACGT"):
        out[:, target] = ch[:, base_to_col[base]]
    return out


# ---------------------------------------------------------------------------
# ABIF (.ab1 / .abi from Applied Biosystems / ThermoFisher) reader
# ---------------------------------------------------------------------------
def _abif_entries(raw: bytes) -> Dict[str, Tuple[int, int, int, int, int]]:
    """Parse an ABIF directory.  Standard ABI layout first, then the
    alternate .abd variant (numElements at 16:20), whichever yields records."""
    candidates = [
        (18, 26),  # standard ABIF: the "tdir" entry's numElements at 18
        (6, 26),   # older reading of the same header (kept as a fallback)
        (16, 26),  # alternate .abd variant
    ]
    for num_off, dir_off in candidates:
        try:
            doff = struct.unpack(">I", raw[dir_off:dir_off + 4])[0]
            nelem = struct.unpack(">I", raw[num_off:num_off + 4])[0]
        except Exception:
            continue
        entries: Dict[str, Tuple[int, int, int, int, int]] = {}
        for i in range(min(nelem, 500)):
            off = doff + i * 28
            if off + 28 > len(raw):
                break
            name = raw[off:off + 4].decode("ascii", "replace")
            try:
                num, etype, esize, ne, dsize, d_off, _ = struct.unpack(
                    ">IHHIIII", raw[off + 4:off + 28]
                )
            except Exception:
                break
            # tag names are four printable characters; some are not Python
            # identifiers ("Dye#", "phAR"), so do not stop at those
            if not re.fullmatch(r"[A-Za-z0-9_#]{4}", name):
                break
            if 0 < dsize <= 4:
                # four bytes or fewer live in the entry's own dataOffset field
                entries[f"{name}{num}"] = (etype, esize, ne, dsize, off + 20)
            elif 0 <= d_off and d_off + dsize <= len(raw) and dsize > 0:
                entries[f"{name}{num}"] = (etype, esize, ne, dsize, d_off)
        if any(k.startswith("DATA") for k in entries):
            return entries
    return {}


def _abif_payload(raw: bytes, rec: Tuple[int, int, int, int, int]) -> np.ndarray:
    etype, esize, ne, dsize, doff = rec
    dtype = {2: ">i1", 4: ">i2", 5: ">i4", 6: ">i8", 7: ">f4", 8: ">f8"}.get(etype)
    buf = raw[doff:doff + dsize]
    if dtype is None:
        return np.frombuffer(buf, dtype=">i2").astype(np.float64)
    return np.frombuffer(buf, dtype=dtype).astype(np.float64)


def _abif_text(raw: bytes, rec) -> str:
    """An ABIF text item: pString (type 18, length byte first), cString (19)
    or a char array (2)."""
    etype, _esize, _ne, dsize, doff = rec
    buf = bytes(raw[doff:doff + dsize])
    if etype == 18 and buf:
        buf = buf[1:1 + buf[0]]
    return buf.split(b"\0")[0].decode("latin-1", "replace").strip()


def _abif_channels(raw: bytes, entries, analyzed: bool):
    """The dye channels of an ABIF file, physical order, any count.

    Raw data are DATA1-4 with the fifth dye in DATA105; analyzed (baseline-
    corrected, spectrally separated) data are DATA9-12 with the fifth in
    DATA205.  DATA5-8 are not dyes (voltage, current, power, temperature).
    Returns (array or None, "analyzed"/"raw")."""
    sets = [("analyzed", [9, 10, 11, 12, 205]), ("raw", [1, 2, 3, 4, 105])]
    if not analyzed:
        sets.reverse()
    for label, nums in sets:
        cols = [_abif_payload(raw, entries[f"DATA{n}"]) for n in nums
                if f"DATA{n}" in entries]
        if len(cols) >= 4:
            n = min(len(c) for c in cols)
            return np.column_stack([c[:n] for c in cols]), label
    return None, ""


def load_ab1(path: Path, base_order: str = "ACGT") -> TraceDocument:
    """ABIF: a sequencing ``.ab1`` or a fragment-analysis ``.fsa``.

    ``acgt`` keeps the four dye channels mapped through the dye order (for the
    base caller); ``channels`` keeps every dye channel in instrument order --
    five on a LIZ-capable instrument -- with ``dyes`` naming them.  A ``.fsa``
    uses the analyzed (spectrally separated) data when the file has them, the
    way fragment-analysis software sizes; an ``.ab1`` keeps the raw channels.
    """
    raw = path.read_bytes()
    if raw[:4] != b"ABIF":
        raise ValueError(f"{path.name}: not an ABIF file")
    entries = _abif_entries(raw)
    if not any(k.startswith("DATA") for k in entries):
        raise ValueError(f"{path.name}: no ABIF DATA records found")

    is_fsa = path.suffix.lower() == ".fsa"
    chans, which = _abif_channels(raw, entries, analyzed=is_fsa)
    if chans is None:
        raise ValueError(f"{path.name}: fewer than four dye channels")
    ch = chans[:, :4]

    # FWO_1 holds the run's dye/base-order string (channel c -> base).
    order = base_order.upper()
    for key in ("FWO_1", "FWO_2"):
        rec = entries.get(key)
        if rec:
            s = bytes(raw[rec[4]:rec[4] + rec[3]]).decode("ascii", "replace").strip()
            if len(s) == 4 and sorted(s.upper()) == ["A", "C", "G", "T"]:
                order = s.upper()
                break

    dyes = []
    for k in range(1, chans.shape[1] + 1):
        rec = entries.get(f"DyeN{k}")
        dyes.append(_abif_text(raw, rec) if rec else "")

    # Peak locations + called bases (PBAS/PLOC).
    seq, peaks = "", []
    for pk_key, pb_key in (("PLOC_1", "PBAS_1"), ("PLOC_2", "PBAS_2")):
        if pk_key in entries and pb_key in entries:
            p = _abif_payload(raw, entries[pk_key]).astype(np.int64)
            pr = entries[pb_key]
            seq = bytes(raw[pr[4]:pr[4] + pr[3]]).decode("ascii", "replace")
            peaks = list(p)
            break

    well = path.stem
    if is_fsa and "TUBE1" in entries:
        # the instrument's own well id ("A1" -> "A01"), as for .rsd
        tube = _abif_text(raw, entries["TUBE1"]).upper()
        m = re.fullmatch(r"([A-P])0*(\d{1,2})", tube)
        if m:
            well = f"{m.group(1)}{int(m.group(2)):02d}"

    acgt = _reorder(ch, order)
    kind = ".fsa (fragment analysis)" if is_fsa else ".ab1"
    dye_txt = ", ".join(d or "?" for d in dyes) if any(dyes) else "unnamed"
    return TraceDocument(
        path=path,
        well=well,
        raw=acgt.copy(),
        base_order=order,
        acgt=acgt,
        sequence=seq,
        peak_positions=peaks,
        source="abi",
        meta=(f"ABIF {kind} (ABI/ThermoFisher), {chans.shape[1]} dye channels "
              f"({dye_txt}), {which} data, dye-order {order}"),
        channels=chans,
        dyes=dyes,
    )


def load_scf_trace(path: Path, base_order: str = "ACGT") -> TraceDocument:
    if read_scf is None:
        raise RuntimeError("scf_io (best_basecaller) not available for SCF files")
    scf = read_scf(str(path))
    tr = np.asarray(scf.trace, dtype=float)
    peaks = list(np.asarray(scf.peak_indices, dtype=np.int64)) if scf.peak_indices is not None and len(scf.peak_indices) else []
    seq = ""
    if getattr(scf, "bases", None):
        seq = "".join(ch for ch in scf.bases if ch in "ACGTN")
    return TraceDocument(
        path=path,
        well=path.stem,
        raw=tr.copy(),
        base_order="ACGT",
        acgt=tr,
        sequence=seq,
        peak_positions=peaks,
        source="scf",
        meta="SCF (standard / Agilent-style)",
    )


def load_text_trace(path: Path, base_order: str = "ACGT") -> TraceDocument:
    """Generic numeric trace: 4 cols = A,C,G,T; >=5 cols = scan + channels;
    >=6 cols = scan + channels + current (µA)."""
    txt = path.read_text(encoding="utf-8", errors="replace")
    rows: List[List[float]] = []
    header_lines: List[str] = []
    for ln in txt.splitlines():
        if not ln.strip():
            continue
        stripped = ln.lstrip()
        if stripped.startswith(("#", ";", "//")):
            header_lines.append(ln.strip())
            continue
        nums: List[float] = []
        for tok in ln.replace(",", " ").split():
            try:
                nums.append(float(tok))
            except ValueError:
                continue
        if nums:
            rows.append(nums)
    if not rows:
        raise ValueError(f"{path.name}: no numeric rows found")
    w = max(len(r) for r in rows)
    arr = np.array([r + [0.0] * (w - len(r)) for r in rows], dtype=float)
    if arr.shape[1] >= 6:
        ch = arr[:, 1:5]
        cur = arr[:, 5]
    elif arr.shape[1] == 5:
        ch = arr[:, 1:5]
        cur = None
    elif arr.shape[1] == 4:
        ch = arr[:, :4]
        cur = None
    else:
        raise ValueError(f"{path.name}: need >=4 numeric columns, got {arr.shape[1]}")
    order = base_order.upper()
    acgt = _reorder(ch, order)
    meta = "; ".join(header_lines[:3])
    return TraceDocument(
        path=path,
        well=path.stem,
        raw=ch.copy(),
        base_order=order,
        acgt=acgt,
        current=None if cur is None else np.asarray(cur, float),
        source="text",
        meta=meta or "Text/CSV trace",
    )


def load_trace(path: Path, base_order: str = "TGCA") -> TraceDocument:
    """Load any supported trace format into a TraceDocument.

    base_order default is the RSD dye order ('TGCA'); non-RSD
    formats carry their own order where applicable."""
    suffix = path.suffix.lower()
    try:
        if suffix in {e.lower() for e in RFD_EXTS}:
            return load_rsd(path, base_order)
        if suffix in {e.lower() for e in SCF_EXTS}:
            return load_scf_trace(path)
        if suffix in {e.lower() for e in ABI_EXTS}:
            return load_ab1(path, base_order)
        if suffix in {e.lower() for e in TEXT_EXTS}:
            return load_text_trace(path, base_order)
    except ValueError:
        raise
    raise ValueError(f"{path.name}: unsupported format {suffix}")


def load_rsd(path: Path, base_order: str = "TGCA") -> TraceDocument:
    if read_rsd is None or to_acgt_trace is None:
        raise RuntimeError(
            "cimarron_basecaller not found. Place BEST_BASECALLER_RELEASE next to this app."
        )
    rsd = read_rsd(str(path))
    # rsd may be dict or object
    if isinstance(rsd, dict):
        ch = np.column_stack([rsd[f"ch{i}"] for i in range(1, 5)]) if "ch1" in rsd else rsd.get("channels")
        cur = rsd.get("current")
        acgt, order = to_acgt_trace(ch, base_order=base_order)
        return TraceDocument(
            path=path,
            well=path.stem,
            raw=np.asarray(ch, float),
            base_order=order,
            acgt=np.asarray(acgt, float),
            current=None if cur is None else np.asarray(cur, float),
            source="rsd",
            meta="RSD",
            channels=np.asarray(ch, float),
        )

    try:
        acgt, order = to_acgt_trace(rsd, base_order=base_order)
    except Exception:
        acgt, order = to_acgt_trace(rsd.trace, base_order=base_order)
    cur = getattr(rsd, "current_raw", None)
    if cur is None:
        cur = getattr(rsd, "current", None)
    footer_raw = getattr(rsd, "footer_raw", b"")
    fields = parse_rsd_footer(footer_raw)
    meta = rsd_footer_summary(fields)
    # The instrument's own SAMPLE NAME / WELL ID are more trustworthy than the
    # filename (a plate can be renamed or re-exported), so prefer them.
    well = fields.get("WELL ID") or fields.get("SAMPLE NAME") or path.stem
    # Run voltage/time/temperature/PMT are *in* the .rsd, in the binary block
    # after the text footer. A sibling text export is used only to fill in
    # extras the binary does not carry (plate name, instrument ID, base order).
    run_params = parse_rsd_run_settings(footer_raw)
    export = load_run_params(path, well)
    for k, v in export.items():
        if not k.startswith("_"):
            run_params.setdefault(k, v)
    return TraceDocument(
        path=path,
        well=well,
        raw=acgt.copy(),
        base_order=order,
        acgt=acgt,
        current=None if cur is None else np.asarray(cur, float),
        source="rsd",
        meta=meta,
        footer_fields=fields,
        run_params=run_params,
        channels=_rsd_physical(rsd),
        dyes=[str(d).strip() for d in (fields.get("CHANNEL DYES") or [])][:4],
    )


def _rsd_physical(rsd) -> Optional[np.ndarray]:
    """The .rsd trace in its own channel order (Ch1..Ch4), or None."""
    tr = getattr(rsd, "trace", None)
    if tr is None:
        return None
    tr = np.asarray(tr, float)
    return tr if tr.ndim == 2 else None


def run_basecall(doc: TraceDocument, settings: AnalysisSettings) -> TraceDocument:
    """Run selected basecaller; updates sequence + peak_positions."""
    if track_bases is None:
        raise RuntimeError(
            "The basecaller is not available. It normally ships with this app "
            "(cimarron_basecaller/ at the repository root); set the "
            "BEST_BASECALLER_RELEASE environment variable to its folder, or "
            "run `python sequence_analyzer.py --check`.")

    order = "ACGT"
    kw = settings.to_track_kwargs()
    # mobility / spectral off if disabled
    if not settings.mobility_enable:
        kw["mobility_shifts"] = [0, 0, 0, 0]
    if not settings.spectral_enable:
        kw["position_adaptive_spectral"] = False
        kw["spectral_separation_matrix"] = np.eye(4)

    if settings.basecaller == "raw_peaks":
        # minimal: local maxima on envelope
        env = doc.acgt.max(axis=1)
        peaks = []
        for i in range(2, len(env) - 2):
            if env[i] >= env[i - 1] and env[i] > env[i + 1] and env[i] > 0.05 * env.max():
                if not peaks or i - peaks[-1] >= 5:
                    peaks.append(i)
        seq = "".join(order[int(np.argmax(doc.acgt[p]))] for p in peaks)
        doc.sequence = seq
        doc.peak_positions = peaks
        doc.qualities = [float(env[p]) for p in peaks]
        doc.settings_used = settings
        return doc

    # Keep only keywords track_bases actually accepts, so a stale knob can
    # never crash a whole run.
    try:
        accepted = set(inspect.signature(track_bases).parameters)
        kw = {k: v for k, v in kw.items() if k in accepted}
    except (TypeError, ValueError):                     # pragma: no cover
        pass
    try:
        out: dict = {}
        if "trace_out" in kw or _accepts(track_bases, "trace_out"):
            kw["trace_out"] = out
        seq, quals, bands = track_bases(doc.acgt, base_order=order, **kw)
    except TypeError as exc:                            # pragma: no cover
        raise RuntimeError(
            f"basecaller rejected the settings ({exc}); choose a preset under "
            "Base calling -> Base-call settings.") from exc
    doc.sequence = seq
    doc.peak_positions = [int(b.position) for b in bands]
    doc.qualities = list(quals) if quals is not None else []
    proc = out.get("processed")
    doc.processed = proc if proc is not None and np.shape(proc) == np.shape(doc.acgt) else None
    doc.settings_used = settings
    return doc


def _accepts(fn, name: str) -> bool:
    try:
        return name in inspect.signature(fn).parameters
    except (TypeError, ValueError):                     # pragma: no cover
        return False


CYCLING_YES, CYCLING_CHECK = 0.30, 0.15


def temperature_cycling(current) -> tuple:
    """Was the capillary temperature cycled (CTCE) during this run?

    The electrophoresis current follows the capillary temperature, so a run
    whose temperature cycles shows a regular ripple in its current (period
    of a few hundred scans) while the cycles last -- often only the first
    part of the run -- on top of the slow decline every run has.  A run at
    one temperature (sequencing, CDCE) declines in plain steps.

    Returns (verdict, score, period_scans): verdict "cycling" (score >=
    CYCLING_YES), "constant" (< CYCLING_CHECK) or "check" in between; score
    is the autocorrelation of the de-trended current at its best lag
    (40-400 scans), required at twice that lag too, over the first third,
    half or whole of the run.  Measured on the NVMe catalogue (2026-11-19):
    95 % of 80 runs commented CTCE score >= 0.30, none of 80 constant-
    temperature runs does (19 % land in "check")."""
    from scipy.ndimage import median_filter, uniform_filter1d
    if current is None:
        return "unknown", 0.0, None
    c = np.asarray(current, float).ravel()
    if c.size < 600:
        return "unknown", 0.0, None
    c = median_filter(c[:-5], 5)
    r = c - uniform_filter1d(c, 301, mode="nearest")
    n, best = len(r), (0.0, None)
    for b in (n // 3, n // 2, n):
        seg = r[:b] - r[:b].mean()
        v = float((seg ** 2).sum())
        if v <= 0 or len(seg) < 900:
            continue
        acf = np.correlate(seg, seg, "full")[len(seg) - 1:] / v
        lags = np.arange(len(acf))
        k = int(np.argmax(np.where((lags >= 40) & (lags <= 400), acf, -1.0)))
        sc = float(min(acf[k], acf[min(2 * k, len(acf) - 1)]))
        if sc > best[0]:
            best = (sc, k)
    sc, per = best
    verdict = "cycling" if sc >= CYCLING_YES else "constant" if sc < CYCLING_CHECK else "check"
    return verdict, round(sc, 3), per


BASELINE_CORRECT_WINDOW = 101


def background_baseline(y: np.ndarray, width: int = BASELINE_CORRECT_WINDOW) -> np.ndarray:
    """The slow background under a trace: a morphological opening *width*
    scans wide (a running minimum, then a running maximum, so anything
    narrower than *width* -- a peak with its stutter and tail -- is cut off
    and anything broader stays), smoothed over half that, never above the
    trace.  Objective: what is background depends only on *width*, not on
    where an operator places a drag.  Works on (n,) or (n, k) arrays, column
    by column."""
    from scipy.ndimage import maximum_filter1d, minimum_filter1d, uniform_filter1d
    y = np.asarray(y, float)
    width = max(3, int(width))
    base = uniform_filter1d(maximum_filter1d(minimum_filter1d(y, width, axis=0), width, axis=0),
                            max(1, width // 2), axis=0)
    return np.minimum(base, y)


def baseline_correct(y: np.ndarray, width: int = BASELINE_CORRECT_WINDOW) -> np.ndarray:
    """*y* with its slow background (:func:`background_baseline`) taken off."""
    y = np.asarray(y, float)
    if y.size == 0:
        return y
    return y - background_baseline(y, width)


# Smoothing of the shown traces: name -> what it does (menu tooltip text)
SMOOTH_METHODS = {
    "Savitzky-Golay": "fits a curve over the window: noise goes, peak heights and widths stay",
    "Moving average": "plain mean over the window: smooth, but tall narrow peaks drop",
    "Gaussian": "bell-weighted mean (window = about 4 sigma): soft, few ripples",
    "Median": "middle value of the window: removes spikes, keeps edges",
}
SMOOTH_WINDOWS = (3, 5, 7, 9, 11, 15, 21, 31)


def smooth_display(y: np.ndarray, method: str = "Savitzky-Golay", window: int = 7) -> np.ndarray:
    """*y* ((n,) or (n, k), smoothed along the scans) with the chosen
    :data:`SMOOTH_METHODS` filter over *window* scans (made odd, at least 3).
    For the eye and for drags only: base calling and genotyping read the
    unsmoothed trace."""
    y = np.asarray(y, float)
    if y.size == 0 or y.shape[0] < 3:
        return y
    w = max(3, int(window)) | 1
    w = min(w, y.shape[0] if y.shape[0] % 2 else y.shape[0] - 1)
    if w < 3:
        return y
    if method == "Moving average":
        from scipy.ndimage import uniform_filter1d
        return uniform_filter1d(y, w, axis=0, mode="nearest")
    if method == "Gaussian":
        from scipy.ndimage import gaussian_filter1d
        return gaussian_filter1d(y, w / 4.0, axis=0, mode="nearest", truncate=2.0)
    if method == "Median":
        from scipy.ndimage import median_filter
        size = (w,) + (1,) * (y.ndim - 1)
        return median_filter(y, size=size, mode="nearest")
    from scipy.signal import savgol_filter
    return savgol_filter(y, w, min(3, w - 1), axis=0, mode="interp")


def _with_baseline(arr: np.ndarray, settings: AnalysisSettings) -> np.ndarray:
    if getattr(settings, "display_smooth", False) and np.size(arr):
        arr = smooth_display(arr, getattr(settings, "display_smooth_method", "Savitzky-Golay"),
                             getattr(settings, "display_smooth_window", 7))
    if getattr(settings, "baseline_correct", False) and np.size(arr):
        return baseline_correct(arr, getattr(settings, "baseline_correct_window",
                                             BASELINE_CORRECT_WINDOW))
    return arr


def display_trace(doc: TraceDocument, settings: AnalysisSettings) -> np.ndarray:
    """See :func:`_display_trace`; with ``settings.baseline_correct`` the slow
    background is taken off what is returned."""
    return _with_baseline(_display_trace(doc, settings), settings)


def _display_trace(doc: TraceDocument, settings: AnalysisSettings) -> np.ndarray:
    """Return the (n, 4) array to plot for the selected view mode.

    * ``raw``      -- the detector signal as loaded (instrument order mapped to
      A,C,G,T, no correction).
    * ``baseline`` -- raw after the caller's own smoothing + robust baseline
      subtraction (the first real stage of the pipeline).
    * ``processed``/``called`` -- the colour-separated A,C,G,T channels the
      caller works on; base letters/peaks/quality are drawn on top by the
      viewer.
    """
    if settings.view_mode == "raw":
        return doc.raw
    if settings.view_mode == "baseline":
        try:
            from cimarron_basecaller.spacing_caller import smooth_trace
            from cimarron_basecaller.simple_caller import robust_baseline_subtract
            return robust_baseline_subtract(
                smooth_trace(doc.acgt, settings.smooth_window),
                window=settings.baseline_window)
        except Exception:                               # pragma: no cover
            return doc.acgt
    if settings.view_mode == "called" and getattr(doc, "processed", None) is not None:
        return doc.processed          # the caller's own trace, like a MegaBACE .esd picture
    return doc.acgt


def display_extra_channels(doc: TraceDocument, settings: AnalysisSettings) -> np.ndarray:
    """See :func:`_display_extra_channels` (baseline-corrected when asked)."""
    return _with_baseline(_display_extra_channels(doc, settings), settings)


def _display_extra_channels(doc: TraceDocument, settings: AnalysisSettings) -> np.ndarray:
    """Physical channels beyond the four A,C,G,T ones (Ch5.., e.g. LIZ), as an
    (n, k) array treated like :func:`display_trace` for the view mode; (n, 0)
    when the document has none."""
    ch = getattr(doc, "channels", None)
    if ch is None or np.ndim(ch) != 2 or np.shape(ch)[1] <= 4:
        return np.zeros((doc.n_scans, 0))
    extra = np.asarray(ch, float)[:, 4:]
    if settings.view_mode == "baseline":
        try:
            from cimarron_basecaller.spacing_caller import smooth_trace
            from cimarron_basecaller.simple_caller import robust_baseline_subtract
            return robust_baseline_subtract(
                smooth_trace(extra, settings.smooth_window),
                window=settings.baseline_window)
        except Exception:                               # pragma: no cover
            return extra
    return extra


# ---------------------------------------------------------------------------
# Environment self-test
# ---------------------------------------------------------------------------
def environment_report(verbose: bool = True) -> int:
    """Print which pieces of the app are available; return 0 if it can call.

    Shared by ``scorer.py check`` and ``sequence_analyzer.py --check`` so both
    CLIs report the same thing.  Never requires tkinter/matplotlib, so it also
    works on a headless build box.
    """
    def line(label: str, value: str) -> None:
        if verbose:
            print(f"  {label:<20}: {value}")

    if verbose:
        print("Limoncello environment check")
    line("python", sys.version.split()[0])
    try:
        import numpy
        import scipy
        line("numpy/scipy", f"{numpy.__version__} / {scipy.__version__}")
    except ImportError as exc:                           # pragma: no cover
        line("numpy/scipy", f"MISSING ({exc})")
    line("app folder", str(_ROOT))
    line("basecaller", "OK" if BASECALLER_AVAILABLE else "MISSING")
    if BB_CONFIGS:
        line("presets", ", ".join(sorted(BB_CONFIGS)))
    line("versions", ", ".join(BASECALLER_VERSIONS) if BASECALLER_VERSIONS else "(none)")

    optional = {}
    for mod, label in (("tkinter", "GUI (tkinter)"),
                       ("matplotlib", "plots (matplotlib)"),
                       ("openpyxl", "Excel .xlsx export"),
                       ("PIL", "background pictures"),
                       ("Bio", "SCF reading")):
        try:
            __import__(mod)
            optional[label] = "yes"
        except ImportError:
            optional[label] = "no"
    for label, state in optional.items():
        line(label, state)

    if not BASECALLER_AVAILABLE:
        if verbose:
            print("\nThe basecaller is required to call traces. It normally "
                  "ships with this repo (cimarron_basecaller/); set "
                  "BEST_BASECALLER_RELEASE if you keep it elsewhere.")
        return 1
    return 0
