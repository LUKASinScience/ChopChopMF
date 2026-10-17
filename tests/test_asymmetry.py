"""Distance-matrix asymmetry between two copies of a chain."""
import importlib.util
import pathlib

import numpy as np
import pytest

spec = importlib.util.spec_from_file_location("asymmetry", pathlib.Path(__file__).parent.parent / "src" / "asymmetry.py")
asy = importlib.util.module_from_spec(spec)
spec.loader.exec_module(asy)

RNG = np.random.default_rng(3)


def chain(n=80):
    steps = RNG.normal(size=(n, 3))
    steps = 3.8 * steps / np.linalg.norm(steps, axis=1)[:, None]          # C-alpha-like spacing
    return np.cumsum(steps, axis=0)


def rotation(axis, angle):
    a = np.asarray(axis, float) / np.linalg.norm(axis)
    k = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * (k @ k)


def test_identical_and_rigidly_moved_copies_are_not_asymmetric():
    a = chain()
    moved = a @ rotation([1, 2, 3], 1.1).T + np.array([50.0, -20.0, 7.0])
    assert asy.asymmetry(a, a)["global"] == pytest.approx(0.0, abs=1e-9)
    res = asy.asymmetry(a, moved)
    assert res["global"] < 1e-9 and res["per_residue"].max() < 1e-9 and res["fraction_over_2A"] == 0.0     # no superposition needed


def test_a_bent_hinge_shows_up_where_it_is():
    a = chain()
    b = a.copy()
    hinge = 40
    b[hinge:] = (b[hinge:] - b[hinge]) @ rotation([0, 0, 1], 0.6).T + b[hinge]       # the second half swings by 0.6 rad
    res = asy.asymmetry(a, b)
    assert res["global"] > 0.3 and res["fraction_over_2A"] > 0.05
    # every residue is at the far side of the hinge from somebody, but the residues farthest from the hinge move most
    assert res["per_residue"][[0, -1]].mean() > res["per_residue"][hinge - 3:hinge + 3].mean()


def test_noise_gives_a_small_score_and_scales_with_noise():
    a = chain()
    low = asy.asymmetry(a, a + RNG.normal(scale=0.2, size=a.shape))["global"]
    high = asy.asymmetry(a, a + RNG.normal(scale=1.0, size=a.shape))["global"]
    assert 0 < low < high < 3.0


def test_min_separation_leaves_out_neighbours():
    a = chain()
    b = a.copy()
    b[10] += 5.0
    full = asy.asymmetry(a, b)["global"]
    far_only = asy.asymmetry(a, b, min_separation=3)
    assert far_only["n"] == 80 and far_only["global"] != full


def test_input_errors():
    with pytest.raises(ValueError):
        asy.asymmetry(np.zeros((5, 3)), np.zeros((6, 3)))
    with pytest.raises(ValueError):
        asy.asymmetry(np.zeros((2, 3)), np.zeros((2, 3)))


def test_pairing_by_number_by_position_and_with_gaps():
    first = [(i, "ALA" if i % 2 else "GLY", None) for i in range(1, 11)]
    assert asy.pair_residues(first, first) == (list(range(10)), list(range(10)))
    shifted = [(i + 100, name, x) for i, name, x in first]                 # same sequence, numbered from 101
    assert asy.pair_residues(first, shifted) == (list(range(10)), list(range(10)))
    gap = [r for r in first if r[0] != 4]                                  # one residue missing in the second copy
    i1, i2 = asy.pair_residues(first, gap)
    assert len(i1) == len(i2) == 9 and 3 not in i1
    other = [(i, "TRP", None) for i in range(1, 11)]                       # different residues: nothing to pair
    assert asy.pair_residues(first, other) == ([], [])


def test_most_asymmetric_ranks_residues():
    scores = np.array([0.1, 3.0, 0.5, 2.0])
    assert asy.most_asymmetric(scores, ["a", "b", "c", "d"], count=2) == [("b", 3.0), ("d", 2.0)]
