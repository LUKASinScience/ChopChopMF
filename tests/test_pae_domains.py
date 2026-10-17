"""PAE domain clustering (ChimeraX-style: symmetrized, floored at 0.2, no self-loops, resolution 0.5).
Regression: the 0 diagonal gave inf self-loops that collapsed every residue into one community; resolution 1.0
over-split single-domain proteins (checked on GFP, lysozyme, hemoglobin-alpha AlphaFold models, 2026-10-16)."""
import importlib.util
import pathlib
import types

import numpy as np
import pytest

pytest.importorskip("networkx")

spec = importlib.util.spec_from_file_location(
    "pae_domains", pathlib.Path(__file__).parent.parent / "src" / "pae_domains.py")
pd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pd)


class _Res:
    pass


def test_two_blocks_give_two_domains():
    n = 60
    pae = np.full((n, n), 25.0)
    pae[:30, :30] = 2.0
    pae[30:, 30:] = 2.0
    np.fill_diagonal(pae, 0.0)
    residues = [_Res() for _ in range(n)]   # hashable by identity, like ChimeraX Residue objects
    obj = types.SimpleNamespace(pae_matrix=pae, row_residues_or_atoms=lambda: residues)
    domains = pd.compute_pae_domains(obj, residues)
    assert sorted(len(d) for d in domains) == [30, 30]


def test_one_confident_block_is_one_domain():
    n = 50
    pae = np.full((n, n), 2.0)
    np.fill_diagonal(pae, 0.0)
    residues = [_Res() for _ in range(n)]
    obj = types.SimpleNamespace(pae_matrix=pae, row_residues_or_atoms=lambda: residues)
    assert [len(d) for d in pd.compute_pae_domains(obj, residues)] == [n]


def test_asymmetric_pae_is_symmetrized():
    n = 20
    pae = np.full((n, n), 30.0)
    pae[:10, :10] = 2.0
    pae[10:, 10:] = 2.0
    pae[:10, 10:] = 2.0        # one direction looks confident -> min(M, M.T) links the blocks like ChimeraX does
    np.fill_diagonal(pae, 0.0)
    residues = [_Res() for _ in range(n)]
    obj = types.SimpleNamespace(pae_matrix=pae, row_residues_or_atoms=lambda: residues)
    assert [len(d) for d in pd.compute_pae_domains(obj, residues)] == [n]
