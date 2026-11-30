"""scoring.py checked against hand-computed values from the published formulas
(pDockQ: Bryant 2022 / FoldDock pdockq.py; LIS: Kim 2024 / AFM-LIS lis.py;
ipSAE d0chn: Dunbrack ipsae.py). Runs without ChimeraX: chimerax.atomic.Atoms is stubbed."""
import importlib.util
import math
import pathlib
import sys
import types

import numpy as np
import pytest

# Stub chimerax.atomic.Atoms: only .scene_coords is used by scoring._distance_matrix.
_atomic = types.ModuleType("chimerax.atomic")
_atomic.Atoms = lambda atoms: types.SimpleNamespace(scene_coords=np.array([a.coord for a in atoms], float))
sys.modules.setdefault("chimerax", types.ModuleType("chimerax"))
sys.modules["chimerax.atomic"] = _atomic

spec = importlib.util.spec_from_file_location(
    "scoring", pathlib.Path(__file__).parent.parent / "src" / "scoring.py")
scoring = importlib.util.module_from_spec(spec)
spec.loader.exec_module(scoring)


class _Res:
    """Residue stand-in: one CB atom at `xyz` carrying pLDDT as bfactor."""
    def __init__(self, xyz, plddt=80.0):
        self.atom = types.SimpleNamespace(coord=xyz, bfactor=plddt)
        self.principal_atom = self.atom

    def find_atom(self, name):
        return self.atom if name == "CB" else None


def _pae_obj(residues, pae):
    return types.SimpleNamespace(pae_matrix=np.asarray(pae, float), row_residues_or_atoms=lambda: residues)


def _pdockq_ref(plddt, n):
    x = plddt * math.log10(n)
    return 0.724 / (1 + math.exp(-0.052 * (x - 152.611))) + 0.018


def test_pdockq_uses_log10_of_contact_count():
    # 2x2 residues, all four CB-CB pairs within 8 A -> n = 4 contact pairs
    a = [_Res((0, 0, 0)), _Res((0, 1, 0))]
    b = [_Res((5, 0, 0)), _Res((5, 1, 0))]
    pdockq, n = scoring.compute_pdockq(a, b)
    assert n == 4
    assert pdockq == pytest.approx(_pdockq_ref(80.0, 4))


def test_pdockq_single_contact_and_no_contact():
    a, b = [_Res((0, 0, 0))], [_Res((5, 0, 0))]
    assert scoring.compute_pdockq(a, b)[0] == pytest.approx(_pdockq_ref(80.0, 1))
    assert scoring.compute_pdockq([_Res((0, 0, 0))], [_Res((50, 0, 0))]) == (0.0, 0)


def test_pdockq_averages_plddt_of_unique_interface_residues():
    a = [_Res((0, 0, 0), 90.0), _Res((0, 1, 0), 90.0), _Res((100, 0, 0), 10.0)]  # last one not in contact
    b = [_Res((5, 0, 0), 60.0)]
    pdockq, n = scoring.compute_pdockq(a, b)
    assert n == 2
    assert pdockq == pytest.approx(_pdockq_ref((90 + 90 + 60) / 3, 2))


def test_lis_is_mean_of_both_directions():
    a, b = [_Res((0, 0, 0))], [_Res((5, 0, 0))]
    # row = aligned residue, col = scored residue; asymmetric on purpose
    pae = [[0, 6], [3, 0]]
    lis, clis, ilis = scoring.compute_lis_clis_ilis(a, b, _pae_obj(a + b, pae))
    expected = ((12 - 6) / 12 + (12 - 3) / 12) / 2
    assert lis == pytest.approx(expected)
    assert clis == pytest.approx(expected)
    assert ilis == pytest.approx(expected)
    # chain order must not matter
    assert scoring.compute_lis_clis_ilis(b, a, _pae_obj(a + b, pae)) == pytest.approx((lis, clis, ilis))


def test_lis_empty_direction_counts_as_zero_and_cutoff_inclusive():
    a, b = [_Res((0, 0, 0))], [_Res((50, 0, 0))]  # far apart -> cLIS 0
    pae = [[0, 12], [20, 0]]  # PAE == 12 qualifies (<=) but scores 0; reverse direction empty
    lis, clis, ilis = scoring.compute_lis_clis_ilis(a, b, _pae_obj(a + b, pae))
    assert (lis, clis, ilis) == (0.0, 0.0, 0.0)
    pae = [[0, 6], [20, 0]]
    lis, clis, ilis = scoring.compute_lis_clis_ilis(a, b, _pae_obj(a + b, pae))
    assert lis == pytest.approx(0.5 / 2)
    assert clis == 0.0 and ilis == 0.0


def test_ipsae_d0chn_max_of_both_directions():
    a = [_Res((0, 0, 0)), _Res((0, 1, 0))]
    b = [_Res((5, 0, 0))]
    # L = 3 <= 27 -> d0 = 1.0 (ipsae.py calc_d0)
    pae = np.array([[0, 0, 2.0],
                    [0, 0, 11.0],   # >= cutoff 10, excluded
                    [1.0, 4.0, 0]])
    got = scoring.compute_ipsae_d0chn(a, b, _pae_obj(a + b, pae))
    a_to_b = 1 / (1 + 2.0 ** 2)                      # best row of chain a
    b_to_a = (1 / (1 + 1.0 ** 2) + 1 / (1 + 4.0 ** 2)) / 2
    assert got == pytest.approx(max(a_to_b, b_to_a))
    assert scoring.compute_ipsae_d0chn(b, a, _pae_obj(a + b, pae)) == pytest.approx(got)


def test_ipsae_d0chn_uses_tm_score_d0_for_long_chains():
    n1, n2 = 30, 20
    a = [_Res((0, i, 0)) for i in range(n1)]
    b = [_Res((5, i, 0)) for i in range(n2)]
    pae = np.full((n1 + n2, n1 + n2), 5.0)
    d0 = 1.24 * (n1 + n2 - 15) ** (1 / 3) - 1.8
    got = scoring.compute_ipsae_d0chn(a, b, _pae_obj(a + b, pae))
    assert got == pytest.approx(1 / (1 + (5.0 / d0) ** 2))
