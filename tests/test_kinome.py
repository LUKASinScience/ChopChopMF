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


class _R:                                                                 # hashable stand-in for a residue
    def __init__(self, number, name, chain_id="A"):
        self.number, self.name, self.chain_id = number, name, chain_id


def test_user_table_and_matching():
    text = "UniProt;Site;log2FC\nQ11111;S100;1,5\nQ11111;pT200;-0.5\nQ22222;S5;3\nQ11111;Y7;2\nQ11111;300;x\nQ11111;nonsense;1\n"
    user, other = kinome.parse_user_table(text, "Q11111")
    assert user == {100: ("S", 1.5), 200: ("T", -0.5), 7: ("Y", 2.0), 300: (None, None)} and other == 1
    res = [_R(100, "SER"), _R(200, "SER"), _R(300, "THR")]                # 200 is a Ser, the table says Thr
    hit, missed = kinome.match_user_sites(res, user)
    assert hit == {res[0]: 1.5, res[2]: None} and missed == [(7, "Y"), (200, "T")]
    for bad in ("", "a,b\n1,2\n"):
        try:
            kinome.parse_user_table(bad)
            assert False
        except ValueError:
            pass


def test_known_sites_and_shortlist():
    entry = {"features": [
        {"type": "Modified residue", "description": "Phosphothreonine; by AKT1", "location": {"start": {"value": 100}},
         "evidences": [{"evidenceCode": "ECO:0000269"}]},
        {"type": "Modified residue", "description": "Phosphoserine", "location": {"start": {"value": 200}}, "evidences": [{"evidenceCode": "ECO:0000250"}]},
        {"type": "Modified residue", "description": "N6-acetyllysine", "location": {"start": {"value": 5}}, "evidences": []}]}
    known = kinome.known_phosphosites(entry)
    assert set(known) == {100, 200} and kinome.known_text(known[100]) == "Phosphothreonine (experimental)"
    assert kinome.known_text(known[200]) == "Phosphoserine (by similarity)" and kinome.known_text(None) == "-"
    seq, res = "MKTSAAATGGGGGGG", [_R(i + 1, "THR") for i in range(15)]
    assert kinome.context(seq, res, res[2]) == "MK[T]SAAATGG"
    rows = [{"residue": res[2], "site": sites[100], "agrees": True, "plddt": 40.0, "sasa": 30.0},
            {"residue": res[3], "site": sites[200], "agrees": None, "plddt": 90.0, "sasa": 1.0}]
    out = kinome.shortlist_rows(rows, seq, res, {3: known[100]}, {res[2]: 2.0})
    assert [o["residue"] for o in out] == ["T3", "T4"]                    # best ETD first
    assert (out[0]["recommended"], out[1]["recommended"]) == ("yes", "no")
    assert out[0]["uniprot_known"].startswith("Phosphothreonine") and out[0]["my_table"] == "yes, FC 2.0" and out[1]["my_table"] == "not in table"
    assert out[0]["non_phosphorylatable"] == "T3A" and out[0]["phosphomimetic"] == "T3D / T3E"


def test_investigate_shows_no_none_text():
    src = (here.parent / "src" / "investigate.py").read_text()
    assert "str(merged.get(name, \"\"))" not in src                        # None attributes must render as empty cells
