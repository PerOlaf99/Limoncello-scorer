"""optics_card: laser use, standard and ladder from the measured bleed, the
green laser switched on mid-run, and the operator's confirmations."""
from types import SimpleNamespace

import numpy as np
import pytest

import analyzer_core
import mark_library
import optics_card as OC


@pytest.fixture(autouse=True)
def _scratch_library(tmp_path, monkeypatch):
    monkeypatch.setattr(mark_library, "LIBRARY_DIR", tmp_path / "library")


def test_green_laser_off_and_blue_only():
    fp = {"2>3": 0.0002, "2>4": 0.0004}
    assert OC.laser_use("Green And Blue", fp)["value"] == "green laser off"
    assert OC.laser_use("Green And Blue", {"2>3": 0.004, "2>4": 0.008})["value"] == "green and blue"
    assert "check" in OC.laser_use("Green And Blue", {"2>3": 0.03, "2>4": 0.28})["note"]
    assert OC.laser_use("Blue", {"2>3": 0.03, "2>4": 0.28})["value"] == "blue only"


def test_standard_dye_by_colour():
    assert OC.standard_dye(3, {"3>4": 0.05}) == "ROX?"
    assert OC.standard_dye(3, {"3>4": 0.4}) == "TAMRA?"
    assert OC.standard_dye(4, {"4>3": 0.2}) == "ATTO532?"
    assert OC.standard_dye(4, {"4>3": 0.9}) == "unknown"
    off = OC.standard("green laser off", {"n_3": 30}, 32)
    assert off["channel"] is None and "green laser off" in off["note"]
    assert OC.standard("green and blue", {"n_3": 20, "n_4": 3, "3>4": 0.4}, 32)["channel"] == 3


def test_ladder_from_its_fam_donor():
    assert OC.ladder({"n_1": 20, "1>2": 0.25}, 32)["value"] == "ET-ROX in Ch1"
    assert OC.ladder({"n_1": 20, "1>2": 0.01}, 32)["value"] == "a dye in Ch1"
    assert OC.ladder({"n_1": 2, "1>2": 0.25}, 32)["value"] == "none"


def _fake_run(tmp_path, monkeypatch, switch_at=None, n=4000):
    run = tmp_path / "RUN01"
    run.mkdir()
    rng = np.random.default_rng(1)
    docs = {}
    for w in ("A01", "A02", "B01", "B02", "C01", "C02", "D01", "D02"):
        (run / f"{w}.rsd").write_bytes(b"")
        C = np.zeros((n, 4)) + rng.normal(0, 1, (n, 4))
        C[:, 0] += 300
        C[:, 1] += 400
        C[:, 2] += 3
        C[:, 3] += 5
        if switch_at is not None:
            C[switch_at:, 2] += 120
            C[switch_at:, 3] += 200
        docs[str(run / f"{w}.rsd")] = SimpleNamespace(channels=C)
    monkeypatch.setattr(analyzer_core, "load_trace", lambda p: docs[str(p)])
    return run


def test_green_switched_on_mid_run(tmp_path, monkeypatch):
    run = _fake_run(tmp_path, monkeypatch, switch_at=2100)
    sw = OC.green_switch_on(run)
    assert sw is not None and abs(sw["scan"] - 2100) <= 60


def test_no_switch_when_background_steady(tmp_path, monkeypatch):
    run = _fake_run(tmp_path, monkeypatch, switch_at=None)
    assert OC.green_switch_on(run) is None


def test_confirmation_overrides_measurement_and_survives():
    card = dict(run="RUN01", version=OC.CARD_VERSION,
                measured=dict(laser="green and blue", filter_group={"id": None},
                              standard_channel=4, standard_dye="ATTO532?", ladder="none"),
                confirmed={})
    OC.confirm(card, standard_dye="TAMRA", standard_channel=3)
    assert OC.value(card, "standard_dye") == "TAMRA"
    assert OC.value(card, "laser") == "green and blue"
    saved = OC._path("RUN01")
    assert saved.exists() and str(mark_library.LIBRARY_DIR) in str(saved)
    OC.confirm(card, standard_dye=None)
    assert OC.value(card, "standard_dye") == "ATTO532?"
    with pytest.raises(KeyError):
        OC.confirm(card, colour="blue")


def test_card_text_lists_bleed_matrix():
    card = dict(run="R", stated={}, fingerprint={"2>1": 0.15, "n_2": 30},
                measured=dict(laser="blue only", filter_group={"id": 1, "name": "x", "n_runs": 3},
                              standard_channel=None, standard_dye="none", ladder="none"),
                notes={}, warnings=["w"], confirmed={})
    text = "\n".join(OC.lines(card))
    assert "0.1500" in text and "group 1: x" in text and "⚠ w" in text
    assert "blue only" in OC.summary(card)
