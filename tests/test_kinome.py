"""AFK parsing, accession detection and motif/family agreement on SYNTHETIC data shaped like the API reply
(the real data are CC BY-NC 4.0 and are not stored in this repository)."""
import importlib.util
import json
import pathlib

here = pathlib.Path(__file__).parent
spec = importlib.util.spec_from_file_location("kinome", here.parent / "src" / "kinome.py")
kinome = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kinome)

sites = kinome.parse_sites(json.load(open(here / "data" / "synthetic_kinome.json")))


def test_parse_site():
    s = sites[100]
    assert (s["aa"], s["etd"], s["tier"]) == ("T", 3.0, "very high")
    assert [k[0] for k in s["kinases"][:3]] == ["AKT1", "AKT2", "SGK1"]
    assert len(s["kinases"]) == 10
    assert kinome.top1_text(s) == "AKT1 (P=0.50)"


def test_motif_agreement():
    assert kinome.motif_agrees(["AKT"], sites[100])
    assert kinome.motif_agrees(["CDK"], sites[100])
    assert not kinome.motif_agrees(["PKC", "ATM/ATR"], sites[100])


def test_uniprot_from_text():
    assert kinome.uniprot_from_text("AlphaFold Q9NVE7") == "Q9NVE7"
    assert kinome.uniprot_from_text("x", "AF-P12931-F1-model_v6.cif") == "P12931"
    assert kinome.uniprot_from_text("1lfg", "/tmp/1lfg.cif") is None


def test_annotate_and_health_rows():
    class R:                                                              # hashable stand-in for a ChimeraX residue
        def __init__(self, number, name):
            self.number, self.name = number, name
    res = [R(100, "THR"), R(100, "SER"), R(7, "THR"), R(200, "SER")]
    rows = kinome.annotate(res, sites, {res[0]: ["AKT"]})
    assert [r["residue"] for r in rows] == [res[0], res[3]]              # type and number must both match
    assert rows[0]["agrees"] is True and rows[1]["agrees"] is None       # no motif hit -> None
    assert res[0].chopchop_kinome_etd == 3.0 and res[2].chopchop_kinome_etd is None
    kinome.annotate(res, {})                                              # second fetch clears old values
    assert res[0].chopchop_kinome_etd is None
    assert kinome.top1_text({"kinases": []}) == "-"
    class S:                                                              # hashable stand-in for a structure
        def __init__(self, name, filename):
            self.name, self.filename, self.deleted = name, filename, False
    m = S("x", "AF-P12345-F1-model_v6.cif")
    kinome._org_cache.pop("P12345", None)
    assert [r[0] for r in kinome.health_rows(m)] == ["UniProt ID", "Organism"]    # no network: organism not looked up
    kinome._org_cache["P12345"] = ("Homo sapiens", 9606)
    assert kinome.health_rows(m)[-1][1] == "covered (human data)"
    assert kinome.health_rows(S("1abc", "")) == []
