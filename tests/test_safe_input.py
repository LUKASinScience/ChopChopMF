"""Input checks for UniProt IDs and file names that go into commands."""
import importlib.util, pathlib
spec = importlib.util.spec_from_file_location("safe_input", pathlib.Path(__file__).parent.parent / "src" / "safe_input.py")
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)


def test_uniprot_accession():
    for ok in ("P00533", "Q9Y6K9", "A0A024R161", "P00533-2"):
        assert m.is_uniprot_accession(ok), ok
    for bad in ("", "../x", "P00533&a=b", "P00533/../..", "P0 0533", "12345", "P005", "P00533\n", "P00533;"):
        assert not m.is_uniprot_accession(bad), bad


def test_unsafe_for_command():
    assert not m.unsafe_for_command("/data/model_01.pdb")
    for bad in ("a;b.pdb", 'a"b.pdb', "a\nb.pdb"):
        assert m.unsafe_for_command(bad), bad
