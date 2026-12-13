# vim: set expandtab shiftwidth=4 softtabstop=4:

"""
AlphaFold Kinome (AFK) lookups - pure Python, no Qt, no ChimeraX imports.

AFK predicts which Ser/Thr kinases phosphorylate a given phosphosite
(Basu et al., "Structure-based prediction of kinase signalling across
evolution", Google DeepMind / Francis Crick Institute preprint, 2026). It
returns scores, not a 3D complex. Predictions come from the AlphaFold DB API
at run time and are NOT bundled: the Kinome data are CC BY-NC 4.0
(non-commercial), see KINOME_LICENSE.

Per site the API gives the site trust score ETD@10 (sum of calibrated
P(k,s) over the 10 top kinases), its tier (very low ... very high) and the
ranked kinases. Tyrosine kinases are not covered by AFK.
"""

import re

API = "https://alphafold.ebi.ac.uk/api/kinase-annotations/"
KINOME_LICENSE = ("AlphaFold Kinome data: CC BY-NC 4.0 (non-commercial use only). "
                  "Cite Basu et al., Structure-based prediction of kinase signalling across evolution (DeepMind preprint, 2026).")

# UniProt accession (https://www.uniprot.org/help/accession_numbers)
_ACCESSION = re.compile(r"(?<![A-Z0-9])([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?![A-Z0-9])")

# Motif name (cellbio.PHOSPHO_MOTIFS) -> AFK kinase_family values. Families are
# coarse (a family match is not "same kinase"); AKT-type motifs are shared by Akt/SGK.
MOTIF_FAMILIES = {
    "ATM/ATR": {"PIKK"}, "PKA": {"PKA"}, "PKC": {"PKC"}, "CDK": {"CDK"}, "CK2": {"CK2"},
    "GSK3": {"GSK"}, "MAPK": {"MAPK"}, "AKT": {"Akt", "SGK"}, "AMPK": {"CAMKL"},
}

_cache = {}


def uniprot_from_text(*texts):
    """First UniProt accession found in the given strings (model name, file name), or None."""
    for text in texts:
        m = _ACCESSION.search(text or "")
        if m:
            return m.group(1)
    return None


def fetch_sites(uniprot, top=10):
    """{residue_number: {"aa", "etd", "tier", "kinases": [(name, family, P), ...]}} for every
    catalogued Ser/Thr phosphosite of `uniprot` (empty dict if AFK has none). Cached per session.
    Raises requests exceptions on network errors."""
    key = (uniprot, top)
    if key not in _cache:
        import requests
        r = requests.get(API + uniprot, timeout=60)
        if r.status_code == 404:
            _cache[key] = {}
        else:
            r.raise_for_status()
            _cache[key] = parse_sites(r.json(), top)
    return _cache[key]


def parse_sites(payload, top=10):
    sites = {}
    for s in payload.get("results", []):
        sites[s["unp_residue_number"]] = {
            "aa": s["unp_residue_name"], "etd": s["site_prediction_confidence"],
            "tier": s["confidence_classification"],
            "kinases": [(k["kinase_name"], k["kinase_family"], k["score"]) for k in s["kinases"][:top]],
        }
    return sites


def motif_agrees(motif_names, site):
    """True if any motif-heuristic kinase family matches a family among the site's top-10 AFK kinases."""
    families = {fam for _n, fam, _p in site["kinases"]}
    return any(MOTIF_FAMILIES.get(m, set()) & families for m in motif_names)


def top1_text(site):
    if not site["kinases"]:
        return "-"
    name, _fam, p = site["kinases"][0]
    return f"{name} (P={p:.2f})"


_ONE = {"SER": "S", "THR": "T"}

# Human tier cutoffs of ETD@10 (paper, Table 2) and the colour scale used for the worm plot
# (ChimeraX palette lightyellow:orange:crimson over 0.5..3.5).
TIERS = [("Very Low", "< 1.25", 0.9), ("Low", "1.25 - 1.75", 1.5), ("Medium", "1.75 - 2.25", 2.0),
         ("High", "2.25 - 2.75", 2.5), ("Very High", ">= 2.75", 3.1)]
_STOPS = [(0.5, (255, 255, 224)), (2.0, (255, 165, 0)), (3.5, (220, 20, 60))]


def etd_color(v):
    """Hex colour the worm plot gives an ETD@10 value (for the legend in the GUI)."""
    v = min(max(v, _STOPS[0][0]), _STOPS[-1][0])
    for (a, ca), (b, cb) in zip(_STOPS, _STOPS[1:]):
        if v <= b:
            f = (v - a) / (b - a)
            return "#%02x%02x%02x" % tuple(round(x + f * (y - x)) for x, y in zip(ca, cb))


_snapshots = {}


VIEWS = ["Worm: site trust (ETD)", "Worm + motif agreement", "Worm + kinase family", "Gaps: trusted but buried/ordered",
         "Worm + links: nearby sites, same family",
         "Overlay: motif predictor vs AlphaFold Kinome",
         "Overlay: my phosphosite table vs AlphaFold Kinome",
         "Overlay: UniProt known phosphosites vs AlphaFold Kinome"]
VIEW_KEYS = ["etd", "agree", "family", "gaps", "links", "overlay", "mydata", "known"]
# overlay classes: colour, legend text
OVERLAY_NOTE = "Tube thickness = AlphaFold Kinome score (ETD@10) only; the motif predictor never changes thickness."
OVERLAY = [("#1baf7a", "both: kinase family agrees"), ("#eda100", "both: other kinases"),
           ("#8e44cc", "Kinome only"), ("#2a78d6", "motif only")]
# reference overlays (my table / UniProt): colour, legend text
REF_OVERLAY = [("#1baf7a", "reference and Kinome"), ("#8e44cc", "Kinome only"), ("#2a78d6", "reference only")]
_AGREE = {True: "#1baf7a", False: "#d03b3b", None: "#9a9a9a"}          # motif family in top 10 / not / no motif hit
_FAMILY = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#4a3aa7", "#0f9b8e", "#c0399f", "#9a8b1f", "#8a5a2b"]


def family_colors(rows):
    """Top-kinase family -> colour, fixed by sorted family name so legend and model agree."""
    fams = sorted({r["site"]["kinases"][0][1] for r in rows if r["site"]["kinases"]})
    return {f: _FAMILY[i % len(_FAMILY)] for i, f in enumerate(fams)}


def _purge():
    """Drop remembered state of closed models (module-level dicts would keep them alive)."""
    for d in (_snapshots, _provenance, _uniprot):
        for s in [s for s in d if s.deleted]:
            del d[s]


def remember_look(structure):
    """Remember cartoon/atom colours and displays once, so restore_view() can bring them back. True if just saved."""
    _purge()
    if structure in _snapshots:
        return False
    rs, at = structure.residues, structure.atoms
    _snapshots[structure] = {"rc": rs.ribbon_colors.copy(), "rd": rs.ribbon_displays.copy(), "ac": at.colors.copy(),
                             "ad": at.displays.copy(), "dm": at.draw_modes.copy(), "ar": at.radii.copy()}
    return True


WIDTH_ATTR = "chopchop_view_width"          # per-residue worm width value 0..4 (4 = thickest), set by apply_sites()


def apply_sites(session, structure, widths, colors, etd_key=False):
    """Worm plot on the cartoon: backbone stays fairly thick, the given residues get a thicker, coloured tube
    (`widths` {residue: 0..4} - only ever the AlphaFold Kinome score, `colors` {residue: '#rrggbb'}; residues in `colors` but not in `widths` keep the backbone width). The previous look is remembered once for restore_view()."""
    from chimerax.atomic import Residue
    from chimerax.core.commands import run
    if not remember_look(structure):        # switching view: drop the previous layer first
        run(session, f"hide {structure.atomspec} atoms", log=False)
        _drop_links(structure)
    Residue.register_attr(session, WIDTH_ATTR, "ChopChopMF", attr_type=float)
    for r in structure.residues:
        if getattr(r, WIDTH_ATTR, None) is not None:
            setattr(r, WIDTH_ATTR, None)
    for r, w in widths.items():
        setattr(r, WIDTH_ATTR, float(w))
    spec = structure.atomspec
    run(session, "select clear", log=False)          # selection outlines would hide the colours
    run(session, f"cartoon {spec}", log=False)
    run(session, f"cartoon byattribute {WIDTH_ATTR} {spec} 0:0.9 4:3.0 noValueRadius 0.5", log=False)
    run(session, f"color {spec} lightgray target c", log=False)
    try:
        run(session, "key delete", log=False)
    except Exception:
        pass                                # no key shown
    if etd_key:
        run(session, f"color byattribute r:chopchop_kinome_etd {spec} target c palette lightyellow:orange:crimson "
                     f"range 0.5,3.5 noValueColor lightgray key true", log=False)
    else:
        for r, c in colors.items():
            run(session, f"color {spec}/{r.chain_id}:{r.number} {c} target c", log=False)


def apply_view(session, structure, rows, mode=0, motif_hits=()):
    """Kinome views (see VIEWS): tube width = ETD@10 (thicker = more reliable), colour depends on the mode.
    `rows` = annotate() rows with plddt/sasa; `motif_hits` = residues the (pLDDT/SASA-filtered) motif predictor flagged."""
    fam = family_colors(rows)
    widths, colors = {}, {}
    for r in rows:
        s, res = r["site"], r["residue"]
        widths[res] = s["etd"]
        if mode in (0, 4):
            colors[res] = etd_color(s["etd"])
        elif mode == 1:
            colors[res] = _AGREE[r["agrees"]]
        elif mode == 2:
            colors[res] = fam.get(s["kinases"][0][1] if s["kinases"] else "", "#9a9a9a")
        elif mode == 3:                     # gap: trusted AND ordered AND buried = what motif/exposure filters miss
            gap = s["etd"] >= 2.25 and (r["plddt"] or 0) >= 70 and (r["sasa"] or 0) < 25
            colors[res], widths[res] = ("#ff7f00", 4.0) if gap else ("#707070", 0.0)
        elif mode in (6, 7):
            colors[res] = REF_OVERLAY[0][0] if res in motif_hits else REF_OVERLAY[1][0]
        else:
            colors[res] = (OVERLAY[0][0] if r["agrees"] else OVERLAY[1][0]) if res in motif_hits else OVERLAY[2][0]
    only = []
    if mode in (5, 6, 7):                   # `motif_hits` = the reference set: motif hits / my table / UniProt known sites
        only = [r for r in motif_hits if r not in widths and r.name.upper() in _ONE]   # Tyr: Kinome is Ser/Thr only
        for r in only:                      # reference-only: colour only, never a width (width = AlphaFold Kinome score only)
            colors[r] = OVERLAY[3][0] if mode == 5 else REF_OVERLAY[2][0]
    apply_sites(session, structure, widths, colors, etd_key=mode in (0, 4))
    if mode == 5:
        n = [sum(1 for r in rows if r["residue"] in motif_hits and bool(r["agrees"]) == a) for a in (True, False)]
        session.logger.info(f"Overlay - agree {n[0]} (green), motif+Kinome but different kinases {n[1]} (yellow), "
                            f"Kinome only {len(rows) - n[0] - n[1]} (purple), motif only {len(only)} (blue). "
                            "Tube width = AlphaFold Kinome ETD@10 only; motif-only sites (blue) keep the normal backbone width.")
    if mode in (6, 7):
        both = sum(1 for r in rows if r["residue"] in motif_hits)
        session.logger.info(f"Overlay with {'my table' if mode == 6 else 'UniProt known sites'} - in both {both} (green), "
                            f"Kinome only {len(rows) - both} (purple), reference only {len(only)} (blue). "
                            "Thickness = AlphaFold Kinome ETD@10 only.")
    if mode == 4:
        _links(session, structure, rows, fam)
    return fam if mode in (2, 4) else None


def _drop_links(structure):
    for g in [g for g in structure.pbg_map.values() if g.name == "chopchop kinome links"]:
        g.delete()


def _links(session, structure, rows, fam, max_dist=15.0):
    """Pseudobonds between catalogued sites of the same top-kinase family whose C-alpha atoms are <= max_dist A apart."""
    import numpy as np
    pbg = structure.pseudobond_group("chopchop kinome links")
    items = [(r["residue"], r["site"]["kinases"][0][1]) for r in rows if r["site"]["kinases"]]
    for i, (ra, fa) in enumerate(items):
        for rb, fb in items[i + 1:]:
            ca, cb = ra.find_atom("CA"), rb.find_atom("CA")
            if fa == fb and ca is not None and cb is not None and np.linalg.norm(ca.coord - cb.coord) <= max_dist:
                ca.display = cb.display = True                      # pseudobonds are only drawn between shown atoms
                b = pbg.new_pseudobond(ca, cb)
                b.color = tuple(int(fam[fa][k:k + 2], 16) for k in (1, 3, 5)) + (255,)
                b.radius = 0.35


def restore_view(session, structure):
    """Undo apply_view(): previous cartoon radii, colours and atom display. False if nothing to restore."""
    from chimerax.core.commands import run
    snap = _snapshots.pop(structure, None)
    if snap is None:
        return False
    _drop_links(structure)
    rs, at = structure.residues, structure.atoms
    run(session, f"cartoon byattribute off {structure.atomspec}", log=False)
    try:
        run(session, "key delete", log=False)
    except Exception:
        pass
    if len(at) == len(snap["ac"]) and len(rs) == len(snap["rc"]):   # structure edited since -> do not guess
        rs.ribbon_colors, rs.ribbon_displays = snap["rc"], snap["rd"]
        at.colors, at.displays, at.draw_modes, at.radii = snap["ac"], snap["ad"], snap["dm"], snap["ar"]
    return True


def register_attrs(session):
    from chimerax.atomic import Residue
    Residue.register_attr(session, "chopchop_kinome_tier", "AlphaFold Kinome", attr_type=str)
    Residue.register_attr(session, "chopchop_kinome_top1", "AlphaFold Kinome", attr_type=str)
    Residue.register_attr(session, "chopchop_kinome_etd", "AlphaFold Kinome", attr_type=float)
    Residue.register_attr(session, "chopchop_user_fc", "AlphaFold Kinome", attr_type=float)   # from the user's own table


def annotate(residues, sites, motifs=None):
    """Set chopchop_kinome_etd/_tier/_top1 on every residue that is a catalogued AFK site (number and
    S/T type must match; shortcut: residue number is assumed to equal the UniProt number, which holds
    for AFDB models but not for most PDB entries) and return one row per annotated residue:
    {"residue", "site", "motifs", "agrees"}. `motifs` = {residue: [motif names]}; agrees is None
    when the residue has no motif hit."""
    motifs = motifs or {}
    rows = []
    for r in residues:
        r.chopchop_kinome_etd = r.chopchop_kinome_tier = r.chopchop_kinome_top1 = None   # drop values of an earlier fetch
        s = sites.get(r.number)
        if s is None or _ONE.get(r.name.upper()) != s["aa"]:
            continue
        r.chopchop_kinome_etd = float(s["etd"])
        r.chopchop_kinome_tier = s["tier"]
        r.chopchop_kinome_top1 = top1_text(s)
        m = motifs.get(r, [])
        rows.append({"residue": r, "site": s, "motifs": m, "agrees": motif_agrees(m, s) if m else None})
    return rows


AFK_SPECIES = {9606: "human", 10090: "mouse", 7227: "fly", 6239: "worm", 559292: "S. cerevisiae", 284812: "S. pombe"}
_org_cache, _provenance, _uniprot = {}, {}, {}


_entry_cache = {}


def uniprot_entry(uniprot):
    """UniProt JSON (organism + modified residues) via rest.uniprot.org, one request, cached; None if unavailable."""
    if uniprot not in _entry_cache:
        try:
            import requests
            data = requests.get(f"https://rest.uniprot.org/uniprotkb/{uniprot}",
                                params={"fields": "organism_name,organism_id,ft_mod_res", "format": "json"}, timeout=10).json()
            _org_cache[uniprot] = (data["organism"]["scientificName"], data["organism"]["taxonId"])
            _entry_cache[uniprot] = data
        except Exception:
            return None                     # not cached: a later call may succeed
    return _entry_cache[uniprot]


def organism(uniprot):
    """(scientific name, taxon id) of a UniProt entry, cached; (None, None) if unavailable."""
    uniprot_entry(uniprot)
    return _org_cache.get(uniprot, (None, None))


def remember_provenance(structure, uniprot):
    """One line saying which organism the protein, the AlphaFold Kinome and the motif predictor refer to."""
    _purge()
    _uniprot[structure] = uniprot
    name, tax = organism(uniprot)
    if name is None:
        kin = "organism of the protein not determined (UniProt lookup failed)"
    elif tax in AFK_SPECIES:
        kin = f"{name}: covered by AlphaFold Kinome ({AFK_SPECIES[tax]} data)"
    else:
        kin = f"{name}: NOT among the 6 AlphaFold Kinome species ({', '.join(AFK_SPECIES.values())}) - Kinome results unreliable or empty"
    _provenance[structure] = (f"Protein {uniprot} - {kin}. Motif predictor: literature consensus motifs, not species-specific "
                              "(mostly characterised in mammals) - motif and Kinome kinases can differ across organisms.")
    return _provenance[structure]


def health_rows(structure):
    """Health Check rows (label, text, bg, fg): UniProt ID, organism, Kinome coverage. UniProt ID = the one used for a
    Kinome fetch, else read from the model name/file; the organism is only shown once a Kinome fetch has looked it up
    (no network access here: opening the chart must not fetch anything). No UniProt ID known -> no rows."""
    import os
    uniprot = _uniprot.get(structure) or uniprot_from_text(structure.name, os.path.basename(getattr(structure, "filename", "") or ""))
    if not uniprot:
        return []
    name, tax = _org_cache.get(uniprot, (None, None))
    rows = [("UniProt ID", uniprot, None, None),
            ("Organism", f"{name} (taxon {tax})" if name else "not looked up yet (Phospho Sites > AlphaFold Kinome > Fetch)", None, None)]
    if name:
        ok = tax in AFK_SPECIES
        rows.append(("AlphaFold Kinome", f"covered ({AFK_SPECIES[tax]} data)" if ok else "organism not covered (6 species only)",
                     "#0ca30c" if ok else "#fab219", "#FFFFFF" if ok else "#0b0b0b"))
    return rows


def provenance_for(structure):
    return _provenance.get(structure, "Organism not determined yet - run the AlphaFold Kinome fetch in Phospho Sites.")


# ---------------------------------------------------------------- reference sites, own data, shortlist
CAVEATS = (
    "How to read AlphaFold Kinome results\n\n"
    "- A prediction says a kinase is biochemically compatible with a site. It does not say the site is phosphorylated in "
    "your cells: expression, location and timing are not part of it.\n"
    "- The true kinase is often not rank 1 (in the authors' human benchmark the median rank was 12 of 372), so do not read the top 3 as the answer.\n"
    "- Only Ser/Thr. Tyrosine sites are not covered, and a site missing from the catalogue is not 'unlikely', just not covered.\n"
    "- Trained on human and mouse; fly, worm and the two yeasts rest on much less evidence.\n"
    "- The benchmarks come from the authors and the manuscript is not yet peer reviewed.\n"
    "- Motif predictor and Kinome may share ideas and data, so agreement is a hint, not independent confirmation.\n"
    "- 'Recommended' sites and the S/T to A/D lists are a heuristic for planning experiments, not a published rule. "
    "Aspartate/glutamate only approximate a phosphate.\n"
    "- Check that residue numbers match UniProt (true for AlphaFold DB models).")
RECOMMENDED_NOTE = "recommended = tier high/very high and SASA > 5 A^2 (own heuristic, not a published threshold)"
_AA3 = {"SER": "S", "THR": "T", "TYR": "Y"}


def known_phosphosites(entry):
    """{residue number: (UniProt description, [evidence codes])} for the 'Modified residue' features that are phosphorylations."""
    out = {}
    for f in (entry or {}).get("features", []):
        d = f.get("description", "")
        if f.get("type") == "Modified residue" and d.lower().startswith("phospho"):
            out[f["location"]["start"]["value"]] = (d.split(";")[0], sorted({e.get("evidenceCode", "") for e in f.get("evidences", [])}))
    return out


def known_text(info):
    """Short text for a known_phosphosites() value; 'ECO:0000250' = assigned by sequence similarity, 'ECO:0000269' = experimental."""
    if info is None:
        return "-"
    names = {"ECO:0000250": "by similarity", "ECO:0000269": "experimental"}
    return f"{info[0]} ({', '.join(names.get(c, c) for c in info[1]) or 'no evidence code'})"


def parse_user_table(text, uniprot=None):
    """Read the user's own phosphosite table (csv/tsv/semicolon) with a header row. Needs a column named position/site/residue
    (cell like 'S19', 'pS19', 'T406' or '406'); optional 'uniprot/accession/protein' (rows of other proteins are skipped) and
    'fold/fc/log2/ratio'. Returns ({position: (S/T/Y or None, fold change or None)}, number of rows skipped for another protein)."""
    import csv
    import io
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if len(lines) < 2:
        raise ValueError("the table needs a header row and at least one data row")
    delim = max(",;\t", key=lines[0].count)
    rows = list(csv.reader(lines, delimiter=delim))
    head = [h.strip().lower() for h in rows[0]]

    def col(*keys):
        return next((i for i, h in enumerate(head) if any(k in h for k in keys)), None)
    cpos, cacc, cfc = col("position", "site", "residue", "pos"), col("uniprot", "accession", "protein", "entry"), col("fold", "fc", "log2", "ratio")
    if cpos is None:
        raise ValueError("no column named position, site or residue")
    sites, other = {}, 0
    for r in rows[1:]:
        if len(r) <= cpos:
            continue
        if cacc is not None and uniprot and len(r) > cacc and uniprot.upper() not in r[cacc].upper():
            other += 1
            continue
        m = re.search(r"(?:^|[^A-Za-z])p?([STY])?(\d+)\s*$", r[cpos].strip(), re.I)
        if m is None:
            continue
        fc = None
        if cfc is not None and len(r) > cfc:
            try:
                fc = float(r[cfc].replace(",", "."))
            except ValueError:
                pass
        sites[int(m.group(2))] = ((m.group(1) or "").upper() or None, fc)
    return sites, other


def match_user_sites(residues, user):
    """({residue: fold change or None}, [(position, letter) not found or of another type]) for parse_user_table() output."""
    by = {r.number: r for r in residues}
    hit, missed = {}, []
    for pos, (aa, fc) in sorted(user.items()):
        r = by.get(pos)
        if r is None or _AA3.get(r.name.upper()) is None or (aa and _AA3[r.name.upper()] != aa):
            missed.append((pos, aa))
        else:
            hit[r] = fc
    return hit, missed


def context(seq, residues, residue, n=7):
    """Sequence around `residue` (+-n), the site in brackets; seq/residues as cellbio.sequence_and_residues() returns them."""
    i = residues.index(residue)
    return seq[max(0, i - n):i] + "[" + seq[i] + "]" + seq[i + 1:i + 1 + n]


def recommended(row):
    return row["site"]["tier"] in ("high", "very high") and (row["sasa"] or 0) > 5


def shortlist_rows(view_rows, seq, residues, known=None, user=None):
    """CSV rows for experiment planning: one per catalogued site, best ETD first. `known` = known_phosphosites(), `user` = {residue: fc}."""
    out = []
    for r in sorted(view_rows, key=lambda x: -x["site"]["etd"]):
        res, s = r["residue"], r["site"]
        letter = _AA3.get(res.name.upper(), "?")
        fc = (user or {}).get(res, "absent") if user else "-"
        out.append({
            "chain": res.chain_id, "residue": f"{letter}{res.number}", "ETD@10": s["etd"], "tier": s["tier"],
            "recommended": "yes" if recommended(r) else "no",
            "top_kinases": "; ".join(f"{n} {p:.2f}" for n, _f, p in s["kinases"][:5]),
            "motif_vs_kinome": "no motif hit" if r["agrees"] is None else ("family in top 10" if r["agrees"] else "family not in top 10"),
            "pLDDT": round(r["plddt"] or 0, 1), "SASA": round(r["sasa"] or 0, 1),
            "uniprot_known": known_text((known or {}).get(res.number)),
            "my_table": "-" if not user else ("not in table" if fc == "absent" else ("yes" if fc is None else f"yes, FC {fc}")),
            "context_pm7": context(seq, residues, res),
            "non_phosphorylatable": f"{letter}{res.number}A",
            "phosphomimetic": f"{letter}{res.number}D / {letter}{res.number}E",
        })
    return out


def write_shortlist(path, rows):
    import csv
    with open(path, "w", newline="") as f:
        f.write(f"# AlphaFold Kinome shortlist. {RECOMMENDED_NOTE}. Asp/Glu only approximate a phosphate. {KINOME_LICENSE}\n")
        w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ["chain"])
        w.writeheader()
        w.writerows(rows)
