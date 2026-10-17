# vim: set expandtab shiftwidth=4 softtabstop=4:

"""
N-glycosylation sequons and disulfide bonds (pure functions, no Qt / no ChimeraX run()).

Same pattern as cellbio.py: a plain computation on (sequence, residues) or on
Residue objects, wrapped by thin `chopchop glycosites` / `chopchop disulfides` commands.

- Sequon: Asn-X-Ser/Thr with X != Pro is the classical N-glycosylation consensus
  (Bause 1983, Biochem J 209:331-336, "Structural requirements of N-glycosylation of proteins": Asn-Xaa-Thr/Ser
  marker sequence, no glycosylation when Xaa or the residue after Thr/Ser is Pro -- checked 2026-10-17; the older
  review Marshall 1972, Annu Rev Biochem 41:673-702 exists, but that it states this rule was NOT confirmed).
  A sequon is only a POSSIBLE site:
  it must be in a surface-accessible loop of a protein that goes through the ER, which the
  structure alone cannot tell, so the hit reports SASA and an `exposed` flag instead of
  filtering. N-X-Cys sequons are rarer and not scanned.
- Disulfide: two Cys SG atoms closer than `max_dist`. Real S-S bonds are about 2.0-2.1 A;
  the 2.5 A default is this project's own generous candidate cutoff, NOT a published rule --
  pass a tighter value to be strict. `bonded` says whether the structure file itself carries a
  bond between the two SG atoms (e.g. from SSBOND/struct_conn), which is the stronger evidence.
"""

import re

import numpy as np

SEQUON_PATTERN = r"(?=(N[^P][ST]))"     # lookahead: overlapping sequons such as NNSTS are all found
SEQUON_CITATION = "Bause 1983, Biochem J 209:331-336 (N-X-S/T; Pro at X blocks glycosylation)"
DEFAULT_SS_MAX_DIST = 2.5               # Angstrom, heuristic candidate cutoff


def _residue_sasa(residue):
    return sum(getattr(a, "area", 0.0) or 0.0 for a in residue.atoms)


def _residue_plddt(residue):
    values = [a.bfactor for a in residue.atoms]
    return sum(values) / len(values) if values else None


def scan_n_glycosylation_sites(sequence, residues, sasa_threshold=5.0):
    """Hit dicts (residue = the Asn, sequon, start_residue, end_residue, sasa, exposed, plddt, citation),
    sorted by chain and number. `residues` is the list matching `sequence` (see cellbio.sequence_and_residues)."""
    hits = []
    for match in re.finditer(SEQUON_PATTERN, sequence):
        idx = match.start()
        asn = residues[idx]
        sasa = _residue_sasa(asn)
        hits.append({
            "residue": asn, "sequon": match.group(1),
            "start_residue": asn, "end_residue": residues[idx + 2],
            "sasa": sasa, "exposed": sasa > sasa_threshold,
            "plddt": _residue_plddt(asn), "citation": SEQUON_CITATION,
        })
    return sorted(hits, key=lambda h: (h["residue"].chain_id, h["residue"].number))


def find_disulfides(residues, max_dist=DEFAULT_SS_MAX_DIST):
    """Cys pairs (any chains) whose SG atoms are within max_dist: dicts residue1, residue2, distance, bonded."""
    sg = []
    for res in residues:
        if res.name.upper() == "CYS":
            atom = res.find_atom("SG")
            if atom is not None:
                sg.append((res, atom))
    if len(sg) < 2:
        return []
    coords = np.array([a.scene_coord for _r, a in sg])
    dist = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=2)
    out = []
    for i, j in np.argwhere(np.triu(dist <= max_dist, k=1)):
        a, b = sg[i][1], sg[j][1]
        out.append({"residue1": sg[i][0], "residue2": sg[j][0], "distance": float(dist[i, j]),
                    "bonded": b in a.neighbors})
    return sorted(out, key=lambda h: (h["residue1"].chain_id, h["residue1"].number, h["residue2"].number))
