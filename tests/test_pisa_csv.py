import os, sys, importlib.util, types
HERE = os.path.dirname(__file__)
# pdbepisa imports Qt/chimerax at module level; load only the pure helpers
src = open(os.path.join(HERE, "..", "src", "pdbepisa.py"), encoding="utf-8").read()
a = src.index("def read_pisa_residues"); b = src.index("def generate_pisa_select_command")
ns = {}
exec("import xml.etree.ElementTree as ET\n" + src[a:b], ns)
CSV = os.path.join(HERE, "data", "pisa_4hhb_interface1.csv")

def test_csv_interface_residues():
    by_chain, lines = ns["parse_pdbepisa_xml_file"](CSV)
    assert set(by_chain) == {"D", "C"}
    assert "30" in by_chain["D"] and "31" in by_chain["C"]
    assert "/D:30\t2\n" in lines          # bonds == H -> score 2
    assert "/D:29\t1\n" not in lines      # bsa 0 -> not interface

def test_bad_csv():
    import tempfile
    p = tempfile.mktemp(suffix=".csv"); open(p, "w").write("a,b\n1,2\n")
    try:
        ns["read_pisa_residues"](p)
    except ValueError:
        return
    raise AssertionError
