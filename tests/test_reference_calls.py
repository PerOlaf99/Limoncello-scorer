"""A scorer's calls beside the engine's (reference_calls)."""
import reference_calls as RC

KEY = """page,fragment,plate,well,code,sample_id,raw_mark,note
1,P2F2,1,A01,WT,7A,,
1,P2F2,1,A2,WT,7B,,
1,P2F2,1,A03,MUT,8A,x,
1,P2F2,1,A04,NOPCR,8B,-,
1,P2F2,2,A01,LOW,9A,,
1,P5F6,,A01,MUT,1A,,
"""


def _key(tmp_path, text=KEY):
    p = tmp_path / "key.csv"
    p.write_text(text, encoding="utf-8")
    return RC.load(p)


def test_runs_are_matched_by_fragment_and_plate(tmp_path):
    k = _key(tmp_path)
    assert RC.run_ident("090215_Lavage_P2F2_plate2Run01") == ("P2F2", "2")
    assert RC.run_ident("120315_Lavage_P5F6Run01") == ("P5F6", "")
    assert RC.for_run(k, "090215_Lavage_P2F2_Plate1Run01")["A01"]["code"] == "WT"
    assert RC.for_run(k, "090215_Lavage_P2F2_plate2Run01")["A01"]["code"] == "LOW"
    assert RC.for_run(k, "120315_Lavage_P5F6Run01")["A01"]["code"] == "MUT"
    assert RC.for_run(k, "130315_Lavage_P7F12Run01") == {}
    assert RC.for_run(None, "anything") == {}
    assert "A02" in RC.for_run(k, "090215_Lavage_P2F2_Plate1Run01")        # A2 -> A02


def test_a_run_column_wins_over_the_name(tmp_path):
    k = _key(tmp_path, "run,well,code\nmy_run,B03,MUT\n")
    assert RC.for_run(k, "my_run")["B03"]["code"] == "MUT"


def test_agreement_by_class():
    assert RC.agrees("wild type", "WT") is True
    assert RC.agrees("mutant", "LOW") is True
    assert RC.agrees("homozygous mutant", "MUT") is True
    assert RC.agrees("no product", "NOPCR") is True
    assert RC.agrees("mutant", "WT") is False
    assert RC.agrees("wild type", "NOPCR") is False
    assert RC.agrees("uncertain", "WT") is None
    assert RC.agrees("wild type", "UNCLEAR") is None


def test_duplicates_and_tally(tmp_path):
    refs = RC.for_run(_key(tmp_path), "090215_Lavage_P2F2_Plate1Run01")
    assert RC.duplicate_of(refs, "A01") == "A02" and RC.duplicate_of(refs, "A04") == "A03"
    res = {"A01": dict(call="wild type"), "A02": dict(call="mutant"),
           "A03": dict(call="uncertain"), "A04": dict(call="no product"), "H12": dict(call="mutant")}
    assert RC.tally(res, refs) == dict(agree=2, disagree=1, open=1)
