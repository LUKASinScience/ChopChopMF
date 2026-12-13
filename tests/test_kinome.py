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
