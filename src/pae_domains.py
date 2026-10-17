#!/usr/bin/env python3

# === UCSF ChimeraX Copyright ===
# Copyright 2016 Regents of the University of California.
# All rights reserved.  This software provided pursuant to a
# license agreement containing restrictions on its disclosure,
# duplication and use.  For details see:
# http://www.rbvi.ucsf.edu/chimerax/docs/licensing.html
# This notice must be embedded in or attached to all copies,
# including partial copies, of the software or any revisions
# or derivations thereof.
# === UCSF ChimeraX Copyright ===

"""
PAE-based domain segmentation.

Pure (no Qt, no ChimeraX run()) - the graph-based community clustering of
Croll's "pae_to_domains" (github.com/tristanic/isolde, find_domains.py), in the
form ChimeraX itself uses for `alphafold pae #m colorDomains true`
(chimerax/alphafold/pae.py::pae_domains), so results agree with ChimeraX's own
domain colouring: each residue is a node; an edge connects residue pair (i, j)
with PAE < pae_cutoff, weighted 1/PAE**pae_power; greedy modularity community
detection (networkx) groups residues into pseudo-rigid domains. A domain is a
set of residues that move together according to AlphaFold's PAE confidence -
not necessarily contiguous in sequence, can span chains.

Differences from a naive port that matter (found 2026-10-16 on AF-P12931, GFP,
lysozyme): the PAE matrix is symmetrized (minimum of M and M.T), floored at 0.2
(the diagonal is 0, i.e. 1/0 = inf weights on self-loops, which collapsed every
residue into ONE domain), edges are taken once per pair (i < j, no self-loops),
and the default graph_resolution is ChimeraX's 0.5 (1.0 over-splits single-domain proteins).
"""

import numpy as np


def compute_pae_domains(pae_obj, residues, pae_cutoff=5.0, pae_power=1.0, resolution=0.5):
    """List of domains, each a list of Residue objects, clustered from the
    PAE submatrix covering `residues` (order doesn't matter, may span
    several chains). Returns [] if fewer than 2 residues have PAE data."""
    import networkx as nx
    from networkx.algorithms import community

    row_index = {ra: i for i, ra in enumerate(pae_obj.row_residues_or_atoms())}
    prepared = [(r, row_index[r]) for r in residues if r in row_index]
    if len(prepared) < 2:
        return []

    ordered_residues = [p[0] for p in prepared]
    idx = [p[1] for p in prepared]
    pae_sub = pae_obj.pae_matrix[np.ix_(idx, idx)]
    pae_sub = np.maximum(np.minimum(pae_sub, pae_sub.T), 0.2)   # symmetrize; floor avoids 1/0 on the diagonal

    weights = 1.0 / (pae_sub ** pae_power)
    graph = nx.Graph()
    graph.add_nodes_from(range(len(ordered_residues)))
    edges = np.argwhere(pae_sub < pae_cutoff)
    edges = edges[edges[:, 0] < edges[:, 1]]                    # each pair once, no self-loops
    graph.add_weighted_edges_from((int(i), int(j), float(weights[i, j])) for i, j in edges)

    clusters = community.greedy_modularity_communities(graph, weight="weight", resolution=resolution)
    return [[ordered_residues[i] for i in sorted(cluster)] for cluster in clusters]


def _residue_ranges(residues):
    """{chain_id: ["12-45", "80", ...]} - contiguous residue-number runs per
    chain, sorted; a lone residue is shown as a single number, not "80-80"."""
    by_chain = {}
    for r in residues:
        by_chain.setdefault(r.chain_id, []).append(r.number)

    ranges = {}
    for chain_id, numbers in by_chain.items():
        numbers = sorted(set(numbers))
        runs = []
        start = prev = numbers[0]
        for n in numbers[1:]:
            if n == prev + 1:
                prev = n
                continue
            runs.append((start, prev))
            start = prev = n
        runs.append((start, prev))
        ranges[chain_id] = [f"{a}-{b}" if a != b else f"{a}" for a, b in runs]
    return ranges


def summarize_domain(residues):
    """dict: chain_ids (sorted), residue_ranges ({chain_id: [range str, ...]}),
    size, mean_plddt, plddt_confident_pct (>=70) - or None for the pLDDT
    fields if no residue has a principal atom. Same pLDDT-from-B-factor
    convention investigate.py's _compute_health_check already uses."""
    chain_ids = sorted({r.chain_id for r in residues})
    plddt_values = [r.principal_atom.bfactor for r in residues if r.principal_atom is not None]
    mean_plddt = sum(plddt_values) / len(plddt_values) if plddt_values else None
    confident_pct = (
        100.0 * sum(1 for v in plddt_values if v >= 70) / len(plddt_values)
        if plddt_values else None
    )
    return {
        "chain_ids": chain_ids,
        "residue_ranges": _residue_ranges(residues),
        "size": len(residues),
        "mean_plddt": mean_plddt,
        "plddt_confident_pct": confident_pct,
    }


def format_domain_label(summary):
    """Short label, e.g. "chain A 1-210" or "chain A 1-210 + chain B 40-120"."""
    parts = []
    for chain_id in summary["chain_ids"]:
        ranges = ",".join(summary["residue_ranges"][chain_id])
        parts.append(f"chain {chain_id} {ranges}")
    return " + ".join(parts)
