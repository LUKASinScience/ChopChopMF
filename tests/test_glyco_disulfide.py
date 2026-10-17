"""Sequon scan and disulfide geometry on plain stand-ins for ChimeraX Residue/Atom objects."""
import importlib.util
import pathlib
import types

import numpy as np

spec = importlib.util.spec_from_file_location(
    "glyco_disulfide", pathlib.Path(__file__).parent.parent / "src" / "glyco_disulfide.py")
gd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gd)


def _res(name, number, chain="A", sasa=10.0, sg=None):
    atoms = [types.SimpleNamespace(area=sasa, bfactor=80.0)]
    atom_sg = None
    if sg is not None:
        atom_sg = types.SimpleNamespace(scene_coord=np.array(sg, dtype=float), neighbors=[], area=0.0, bfactor=80.0)
        atoms.append(atom_sg)
    return types.SimpleNamespace(name=name, number=number, chain_id=chain, atoms=atoms,
                                 find_atom=lambda n, a=atom_sg: a if n == "SG" else None)


def test_sequon_rules():
    seq = "ANASGNPSANGTNNST"       # NAS yes, NPS no (proline), NGT yes, NNS yes, NST yes (overlapping)
    residues = [_res("X", i + 1) for i in range(len(seq))]
    hits = gd.scan_n_glycosylation_sites(seq, residues)
    assert [h["sequon"] for h in hits] == ["NAS", "NGT", "NNS", "NST"]
    assert [h["residue"].number for h in hits] == [2, 10, 13, 14]


def test_sequon_exposure_flag():
    residues = [_res("ASN", 1, sasa=1.0), _res("X", 2), _res("THR", 3)]
    (hit,) = gd.scan_n_glycosylation_sites("NAT", residues, sasa_threshold=5.0)
    assert hit["exposed"] is False and "Bause" in hit["citation"]


def test_disulfide_distance_and_bond_flag():
    c1 = _res("CYS", 10, sg=(0, 0, 0))
    c2 = _res("CYS", 50, sg=(2.05, 0, 0))     # a real S-S distance
    c3 = _res("CYS", 70, sg=(6.0, 0, 0))      # too far
    c4 = _res("SER", 80)
    c1.find_atom("SG").neighbors.append(c2.find_atom("SG"))   # file carries the bond 10-50 (one direction is enough)
    c2.find_atom("SG").neighbors.append(c1.find_atom("SG"))
    hits = gd.find_disulfides([c1, c2, c3, c4])
    assert len(hits) == 1
    assert (hits[0]["residue1"].number, hits[0]["residue2"].number) == (10, 50)
    assert abs(hits[0]["distance"] - 2.05) < 1e-6 and hits[0]["bonded"] is True
    assert gd.find_disulfides([c1, c2, c3], max_dist=2.0) == []
    assert gd.find_disulfides([c1]) == []
