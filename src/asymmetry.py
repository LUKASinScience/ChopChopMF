# vim: set expandtab shiftwidth=4 softtabstop=4:

"""
Asymmetry between two copies of the same chain (a homodimer's two subunits, or any two models of one protein).

No superposition needed: for each chain the matrix of C-alpha distances is computed, and the matrices are compared. If
the two copies have the same shape (even when placed or oriented differently) the matrices are equal; a hinge, a shifted
domain or a differently folded loop shows up as residue pairs whose distance differs. Per residue: the mean absolute
difference of its distances to all other residues. Pure NumPy (no ChimeraX); the idea of comparing distance matrices of
the two subunits comes from the Dimer_Symmetry_Deviation scripts of jawolfe97/ChimeraX_StructureAnalysis_MetaCode
(no licence, so no code taken; this is a new implementation).
"""

import numpy as np


def pair_residues(first, second):
    """Pair residues of two chains. `first`/`second`: lists of (number, name, xyz). Pairs by residue number where the
    residue name agrees; if that pairs fewer than half, and the two name sequences are identical, pairs by position
    (copies numbered differently). Returns two lists of indices into `first` and `second` (same length)."""
    by_number = {num: i for i, (num, _n, _x) in enumerate(second)}
    i1, i2 = [], []
    for i, (num, name, _x) in enumerate(first):
        j = by_number.get(num)
        if j is not None and second[j][1] == name:
            i1.append(i)
            i2.append(j)
    short = min(len(first), len(second))
    if len(i1) * 2 < short and [r[1] for r in first] == [r[1] for r in second]:
        i1 = list(range(len(first)))
        i2 = list(range(len(second)))
    return i1, i2


def distance_matrix(coords):
    c = np.asarray(coords, dtype=float)
    return np.linalg.norm(c[:, None, :] - c[None, :, :], axis=2)


def asymmetry(coords_a, coords_b, min_separation=0):
    """coords_a[i] and coords_b[i] are the same residue in the two copies. Returns {"global": mean |dA - dB| over all
    residue pairs (Angstrom), "per_residue": array, "fraction_over_2A": share of pairs differing by more than 2 A,
    "n": residues}. `min_separation` leaves out pairs closer than that in sequence position (0 = use all)."""
    a, b = np.asarray(coords_a, dtype=float), np.asarray(coords_b, dtype=float)
    if a.shape != b.shape or a.ndim != 2 or a.shape[1] != 3:
        raise ValueError("the two coordinate lists must have the same length (N x 3)")
    n = len(a)
    if n < 3:
        raise ValueError("need at least 3 paired residues")
    diff = np.abs(distance_matrix(a) - distance_matrix(b))
    mask = np.abs(np.subtract.outer(np.arange(n), np.arange(n))) > min_separation
    np.fill_diagonal(mask, False)
    counts = mask.sum(axis=1)
    per_res = np.where(counts > 0, (diff * mask).sum(axis=1) / np.maximum(counts, 1), 0.0)
    return {"global": float(diff[mask].mean()), "per_residue": per_res,
            "fraction_over_2A": float((diff[mask] > 2.0).mean()), "n": n}


def most_asymmetric(per_residue, labels, count=10):
    """[(label, score), ...] for the `count` residues with the highest score."""
    order = np.argsort(per_residue)[::-1][:count]
    return [(labels[i], float(per_residue[i])) for i in order]
