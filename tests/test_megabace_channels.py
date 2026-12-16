"""megabace_channels: the run's optics from its file, channel labels, and the
engine reading the sample from physical Ch2 whatever the chemistry."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import analyzer_core
import ctce_engine as E
import megabace_channels as MC


def _footer(label: str, value: str) -> bytes:
    val = value.encode("latin-1") + b"\x00"
    return label.encode("latin-1") + b"\x00\x05" + bytes([len(val)]) + val


def _gt_footer():
    raw = _footer("APPLICATION", "Genotyping") + _footer("LASER MODE", "Green And Blue")
    raw += _footer("BEAMSPLITTER A", "540DRLP") + _footer("BEAMSPLITTER B", "570DRLP")
    for dye, filt in (("ET-ROX", "610DF20"), ("FAM", "520DF20"), ("NED", "580DF20"), ("HEX", "555DF20")):
        raw += _footer("BASE", "") + _footer("DYE", dye) + _footer("FILTER", filt)
    return raw


def _seq_footer():
    raw = _footer("APPLICATION", "Sequencing") + _footer("LASER MODE", "Blue")
    for b, dye, filt in (("T", "ET-R6G", "555DF20"), ("G", "ET-R110", "520DF20"),
                         ("C", "ET-ROX", "610LP"), ("A", "ET-TAMRA", "585DF20")):
        raw += _footer("BASE", b) + _footer("DYE", dye) + _footer("FILTER", filt)
    return raw


def test_footer_keeps_a_filter_per_channel():
    f = analyzer_core.parse_rsd_footer(_gt_footer())
    assert f["CHANNEL FILTERS"] == ["610DF20", "520DF20", "580DF20", "555DF20"]
    assert f["CHANNEL DYES"] == ["ET-ROX", "FAM", "NED", "HEX"]


def test_genotyping_run_labels_and_roles():
    doc = SimpleNamespace(footer_fields=analyzer_core.parse_rsd_footer(_gt_footer()))
    o = MC.run_optics(doc)
    assert MC.channel_label(o, 2) == "Ch2 FAM 520DF20"
    assert MC.standard_channels(o) == [3, 4]          # green laser: TAMRA / ATTO532
    assert MC.ladder_channels(o) == [1]               # ET-ROX
    assert MC.standard_channels(o, library_cols=[4, 2]) == [4]   # library marks win; never Ch2


def test_sequencing_run_has_no_standard_or_ladder():
    doc = SimpleNamespace(footer_fields=analyzer_core.parse_rsd_footer(_seq_footer()))
    o = MC.run_optics(doc)
    assert MC.channel_label(o, 2) == "Ch2 G (ET-R110) 520DF20"
    assert MC.standard_channels(o) == [] and MC.ladder_channels(o) == []


def test_chemistry_table_puts_fam_filter_on_ch2():
    for name, c in MC.CHEMISTRIES.items():
        assert c["channels"][1][1] == "520DF20", name


def test_engine_reads_physical_channels_not_bases():
    ch = np.arange(40, dtype=float).reshape(10, 4)
    doc = SimpleNamespace(channels=ch, acgt=ch[:, ::-1])
    A = E.physical_channels(doc)
    assert np.array_equal(A, ch)
    assert E.SIG == 1 and E.SAMPLE_CHANNEL == 2


def test_repair_channel_avoids_standard_when_another_fits():
    rng = np.random.default_rng(0)
    T = {}
    x = np.arange(600)
    peak = np.exp(-0.5 * ((x - 300) / 4) ** 2)
    for i in range(20):
        h = 20000 * (1 + 0.3 * rng.random())
        k4 = 0.04 * (1 + 0.2 * rng.standard_normal())      # Ch4 tracks less well
        A = np.column_stack([0.05 * h * peak, h * peak, 0.02 * h * peak, k4 * h * peak])
        T[f"A{i + 1:02d}"] = dict(raw=A[:, 1].copy(), A=A, ys=A[:, 1].copy(), col=1)
    assert E.prepare_run(T, avoid=set())["xc"] in (0, 2)  # best trackers: Ch1, Ch3
    assert E.prepare_run(T, avoid={1, 3})["xc"] == 3      # standard/ladder avoided: Ch4


RUNS = {
    "ET terminators": "/run/media/per/NVMe Disk/Chris_96/110214_P2F6_96tumorsRun01",
    "genotyping": "/run/media/per/NVMe Disk/MIT/070619_MIT192_P1F16_STDRun01",
}


@pytest.mark.parametrize("kind", list(RUNS))
def test_real_runs_sample_is_physical_ch2(kind):
    f = Path(RUNS[kind]) / "B02.rsd"
    if not f.exists():
        pytest.skip("run data not mounted")
    doc = analyzer_core.load_trace(f)
    t = E.load_trace_arrays(f)
    assert np.array_equal(t["raw"], np.asarray(doc.channels, float)[:, 1])
    assert t["optics"]["filters"][1] == "520DF20"


def test_fingerprint_recovers_bleed_despite_a_second_dye():
    import optics_fingerprint as OF
    x = np.arange(3000, dtype=float)
    fam = sum(h * np.exp(-0.5 * ((x - c) / 5) ** 2) for c, h in ((800, 20000), (1500, 30000), (2200, 15000)))
    std = 8000 * np.exp(-0.5 * ((x - 1510) / 5) ** 2)        # standard next to a sample peak, Ch4
    C = np.column_stack([0.15 * fam, fam, 0.01 * fam, 0.02 * fam + std]) + 100
    v = OF.well_envelope(C, 1)
    assert v[0] == pytest.approx(0.15, abs=0.01)
    assert v[2] == pytest.approx(0.01, abs=0.003)
    assert v[3] == pytest.approx(0.02, abs=0.005)            # the standard does not pull it up
