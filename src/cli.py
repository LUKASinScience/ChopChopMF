# vim: set expandtab shiftwidth=4 softtabstop=4:

"""
ChopChopMF headless/scriptable commands ("chopchop ...").

Thin wrappers around the pure functions already used by the GUI tools
(cellbio.py, scoring.py, investigate.py) - no Qt/GUI code in this file, so
every command here also works with `chimerax --nogui --cmd "..."` and
ChimeraX's `remotecontrol rest` interface, letting an external script or
agent drive ChopChopMF from a terminal.
"""

from types import SimpleNamespace

from chimerax.core.commands import BoolArg, CmdDesc, StringArg, FloatArg, IntArg, EnumOf, SaveFileNameArg, OpenFileNameArg
from chimerax.map import MapArg
from chimerax.atomic import AtomicStructureArg, AtomicStructuresArg

from . import cellbio
from . import scoring
from . import annotations


SCHEMA, VERSION = "chopchop/1", "1.6"


def _write_json(session, command, data, json_file, error=None):
    """Machine-readable twin of the log text (for scripts and AI agents):
    {"schema", "version", "command", "ok", ...data} or {..., "ok": false, "error"}."""
    if not json_file:
        return
    import json
    body = {"schema": SCHEMA, "version": VERSION, "command": command, "ok": error is None}
    body.update({"error": error} if error is not None else data)
    try:
        with open(json_file, "w", encoding="utf-8") as f:
            json.dump(body, f, indent=2)
    except OSError as e:
        session.logger.error(f"{command}: could not write {json_file}: {e}")
        return
    session.logger.info(f"{command}: wrote {json_file}")


def _fail(session, command, message, json_file):
    session.logger.error(f"{command}: {message}")
    _write_json(session, command, None, json_file, error=message)


def _chain_seq_residues(structure, chain_id=None):
    """[(chain_id, sequence, residues), ...] for every chain of `structure|,
    or just the matching one if chain_id is given."""
    out = []
    for c in structure.chains:
        if chain_id and c.chain_id != chain_id:
            continue
        seq, residues = cellbio.sequence_and_residues(c)
        out.append((c.chain_id, seq, residues))
    return out


def chopchop_phospho(session, structure, chain=None, plddt=70.0, sasa=5.0, json_file=None):
    from chimerax.core.commands import run
    run(session, f"measure sasa {structure.atomspec}", log=False)   # the GUI tool does this too; without it atom.area is unset and SASA reads 0
    total = 0
    rows = []
    for chain_id, seq, residues in _chain_seq_residues(structure, chain):
        for hit in cellbio.scan_phospho_sites(seq, residues, plddt, sasa):
            r = hit["residue"]
            kinases = ", ".join(k for k, _c, _a in hit["kinases"])
            session.logger.info(
                f"chain {chain_id} {r.name}{r.number}: {kinases} "
                f"(pLDDT {hit['plddt']:.1f}, SASA {hit['sasa']:.1f})"
            )
            rows.append({"chain": chain_id, "residue": f"{r.name}{r.number}", "kinases": [k for k, _c, _a in hit["kinases"]],
                         "plddt": None if hit["plddt"] is None else float(hit["plddt"]), "sasa": float(hit["sasa"])})
            total += 1
    session.logger.info(f"chopchop phospho: {total} site(s) flagged")
    _write_json(session, "chopchop phospho", {"sites": rows, "n_sites": total}, json_file)


chopchop_phospho_desc = CmdDesc(
    required=[("structure", AtomicStructureArg)],
    keyword=[("chain", StringArg), ("plddt", FloatArg), ("sasa", FloatArg), ("json_file", SaveFileNameArg)],
    synopsis="Scan for kinase phosphorylation-site motifs (ChopChopMF Cell Biology)",
)


def chopchop_kinome(session, structure, chain=None, uniprot=None, worm=True, restore=False, view="etd",
                    plddt=70.0, sasa=5.0, table=None, csv_file=None, json_file=None):
    """AlphaFold Kinome lookup (CC BY-NC 4.0 data, fetched at run time) for the catalogued Ser/Thr
    phosphosites of `structure`; sets residue attributes chopchop_kinome_etd / _tier / _top1. With `worm`
    (default) the cartoon becomes a worm plot - radius and colour = ETD@10 (site trust) and thicker tubes on the
    catalogued sites (thickness = ETD only); `view` picks the colouring (etd, agree, family, gaps, links, overlay = motif predictor with
    `plddt`/`sasa` filters vs Kinome: green agree, yellow other kinases, purple Kinome only, blue motif only; known = UniProt known
    phosphosites vs Kinome; mydata = `table` (own csv/tsv with a position column) vs Kinome); `csvFile` writes an experiment shortlist; `restore true` brings back the previous cartoon and colours (e.g. pLDDT)."""
    import os
    from . import kinome
    if restore:
        session.logger.info("chopchop kinome: previous cartoon/colours restored" if kinome.restore_view(session, structure)
                            else "chopchop kinome: nothing to restore (no worm plot drawn for this model)")
        return
    if uniprot and not kinome._ACCESSION.fullmatch(uniprot):
        return _fail(session, "chopchop kinome", f"`{uniprot}` is not a UniProt accession", json_file)
    uniprot = uniprot or kinome.uniprot_from_text(structure.name, os.path.basename(getattr(structure, "filename", "") or ""))
    if not uniprot:
        return _fail(session, "chopchop kinome", "no UniProt accession in the model name/file - pass `uniprot <ID>`", json_file)
    try:
        sites = kinome.fetch_sites(uniprot)
    except Exception as e:
        return _fail(session, "chopchop kinome", f"AlphaFold DB request failed: {e}", json_file)
    if not sites:
        session.logger.warning(f"chopchop kinome: no catalogued sites for {uniprot} (protein not covered, or wrong ID).")
    chains = _chain_seq_residues(structure, chain)
    if chain and not chains:
        return _fail(session, "chopchop kinome", f"{structure} has no chain {chain}", json_file)
    if len(chains) > 1 and len({seq for _id, seq, _res in chains}) > 1:
        return _fail(session, "chopchop kinome", "this model has chains with different sequences, but one UniProt entry "
                     "describes one protein - pass `chain <id>`", json_file)
    session.logger.info("chopchop kinome: " + kinome.remember_provenance(structure, uniprot))   # only after the checks above
    kinome.register_attrs(session)
    from chimerax.core.commands import run
    try:
        run(session, f"measure sasa {structure.atomspec}", log=False)
    except Exception:
        pass                                           # SASA stays 0
    rows, annotated, view_rows, motif_hits, per_chain = [], [], [], [], []
    for chain_id, seq, residues in chains:
        n_before = len(view_rows)
        motifs = {}
        for hit in cellbio.scan_phospho_sites(seq, residues, 101.0, -1.0):   # thresholds off: motif match only
            motifs[hit["residue"]] = [k for k, _c, _a in hit["kinases"]]
        motif_hits += [h["residue"] for h in cellbio.scan_phospho_sites(seq, residues, plddt, sasa)]
        for row in kinome.annotate(residues, sites, motifs):
            r, s = row["residue"], row["site"]
            annotated.append(r)
            view_rows.append({**row, "plddt": cellbio._residue_plddt(r), "sasa": cellbio._residue_sasa(r)})
            agree = {None: "no motif hit", True: "motif family in AFK top 10", False: "motif family NOT in AFK top 10"}[row["agrees"]]
            session.logger.info(f"chain {chain_id} {r.name}{r.number}: ETD {s['etd']:.2f} ({s['tier']}), top: "
                                f"{', '.join(f'{n} {p:.2f}' for n, _f, p in s['kinases'][:5])}; {agree}")
            rows.append({"chain": chain_id, "residue": f"{r.name}{r.number}", "etd": s["etd"], "tier": s["tier"],
                         "kinases": [{"name": n, "family": f, "p": p} for n, f, p in s["kinases"]],
                         "motifs": row["motifs"], "motif_agrees": row["agrees"]})
        per_chain.append((seq, residues, view_rows[n_before:]))
    if sites and len(rows) < 0.8 * len(sites) * len(chains):
        session.logger.warning(f"chopchop kinome: only {len(rows)} of {len(sites) * len(chains)} catalogued site(s) match a Ser/Thr "
                               "at the same residue number - is this really that protein, with UniProt numbering?")
    known = kinome.known_phosphosites(kinome.uniprot_entry(uniprot))
    all_res = [r for _id, _seq, rs in chains for r in rs]
    user = {}
    if table:
        try:
            with open(table, encoding="utf-8-sig") as f:
                parsed, other = kinome.parse_user_table(f.read(), uniprot)
        except (OSError, ValueError) as e:
            return _fail(session, "chopchop kinome", f"could not read `table`: {e}", json_file)
        user, missed = kinome.match_user_sites(all_res, parsed)
        for r, fc in user.items():
            r.chopchop_user_fc = fc
        session.logger.info(f"chopchop kinome: my table - {len(user)} site(s) matched, {len(missed)} not found or of another residue type, "
                            f"{other} row(s) of other proteins skipped.")
    if view == "mydata" and not user:
        return _fail(session, "chopchop kinome", "view mydata needs `table <file>` with at least one matching site", json_file)
    if csv_file:
        try:
            kinome.write_shortlist(csv_file, [r for seq, res, vr in per_chain
                                              for r in kinome.shortlist_rows(vr, seq, res, known, user or None)])
        except OSError as e:
            return _fail(session, "chopchop kinome", f"could not write {csv_file}: {e}", json_file)
        session.logger.info(f"chopchop kinome: shortlist written to {csv_file} ({kinome.RECOMMENDED_NOTE}).")
    if worm and annotated:
        ref = {"mydata": set(user), "known": {r for r in all_res if r.number in known}}.get(view, set(motif_hits))
        kinome.apply_view(session, structure, view_rows, kinome.VIEW_KEYS.index(view), ref)
    session.logger.info(f"chopchop kinome ({uniprot}): {len(rows)} catalogued site(s) matched. {kinome.KINOME_LICENSE}")
    _write_json(session, "chopchop kinome", {"uniprot": uniprot, "sites": rows, "license": kinome.KINOME_LICENSE}, json_file)


chopchop_kinome_desc = CmdDesc(
    required=[("structure", AtomicStructureArg)],
    keyword=[("chain", StringArg), ("uniprot", StringArg), ("worm", BoolArg), ("restore", BoolArg),
             ("view", EnumOf(["etd", "agree", "family", "gaps", "links", "overlay", "mydata", "known"])),
             ("plddt", FloatArg), ("sasa", FloatArg), ("table", OpenFileNameArg), ("csv_file", SaveFileNameArg), ("json_file", SaveFileNameArg)],
    synopsis="Look up AlphaFold Kinome kinase predictions for the phosphosites of a model (ChopChopMF Cell Biology)",
)


def chopchop_signalpeptide(session, structure, chain=None, sasa=5.0, json_file=None):
    from chimerax.core.commands import run
    run(session, f"measure sasa {structure.atomspec}", log=False)   # the GUI tool does this too; without it atom.area is unset and SASA reads 0
    total = 0
    rows = []
    for chain_id, seq, residues in _chain_seq_residues(structure, chain):
        for hit in cellbio.scan_signal_motifs(seq, residues, sasa):
            session.logger.info(
                f"chain {chain_id} {hit['start_residue'].number}-{hit['end_residue'].number}: "
                f"{hit['name']} ({hit['organelle']}, seq {hit['seq']})"
            )
            rows.append({"chain": chain_id, "start": hit["start_residue"].number, "end": hit["end_residue"].number,
                         "name": hit["name"], "organelle": hit["organelle"], "seq": hit["seq"]})
            total += 1
        is_hit, positive, negative = cellbio.scan_mitochondrial_presequence(seq)
        if is_hit:
            session.logger.info(
                f"chain {chain_id}: mitochondrial presequence heuristic match "
                f"({positive} positive / {negative} negative in first "
                f"{cellbio.MTS_WINDOW} residues)"
            )
            rows.append({"chain": chain_id, "name": "mitochondrial presequence (heuristic)", "organelle": "mitochondrion",
                         "positive": int(positive), "negative": int(negative)})
            total += 1
    session.logger.info(f"chopchop signalpeptide: {total} signal(s) flagged")
    _write_json(session, "chopchop signalpeptide", {"signals": rows, "n_signals": total}, json_file)


chopchop_signalpeptide_desc = CmdDesc(
    required=[("structure", AtomicStructureArg)],
    keyword=[("chain", StringArg), ("sasa", FloatArg), ("json_file", SaveFileNameArg)],
    synopsis="Scan for subcellular targeting-signal motifs (ChopChopMF Cell Biology)",
)


def chopchop_tmhelix(session, structure, chain=None, minLength=15.0, threshold=1.0, json_file=None):
    from chimerax.core.commands import run
    run(session, f"measure sasa {structure.atomspec}", log=False)   # the GUI tool does this too; without it atom.area is unset and SASA reads 0
    total = 0
    rows, skipped = [], []
    for chain_id, _seq, residues in _chain_seq_residues(structure, chain):
        if not any(getattr(r, "ss_type", None) == 1 for r in residues):
            session.logger.warning(
                f"chopchop tmhelix: chain {chain_id} has no helix secondary structure "
                "assigned yet - run 'dssp' first"
            )
            skipped.append(chain_id)
            continue
        for hit in cellbio.scan_tm_helices(residues, int(minLength), threshold):
            mlp = f", MLP {hit['mlp_score']:.2f}" if hit["mlp_score"] is not None else ""
            session.logger.info(
                f"chain {chain_id} {hit['start_residue'].number}-{hit['end_residue'].number} "
                f"({hit['length']} res): Kyte-Doolittle {hit['hydrophobicity']:.2f}{mlp}"
            )
            rows.append({"chain": chain_id, "start": hit["start_residue"].number, "end": hit["end_residue"].number,
                         "length": int(hit["length"]), "kyte_doolittle": float(hit["hydrophobicity"]),
                         "mlp": None if hit["mlp_score"] is None else float(hit["mlp_score"])})
            total += 1
    session.logger.info(f"chopchop tmhelix: {total} helix/helices flagged")
    _write_json(session, "chopchop tmhelix", {"helices": rows, "n_helices": total, "chains_without_helix_annotation": skipped}, json_file)


chopchop_tmhelix_desc = CmdDesc(
    required=[("structure", AtomicStructureArg)],
    keyword=[("chain", StringArg), ("minLength", FloatArg), ("threshold", FloatArg), ("json_file", SaveFileNameArg)],
    synopsis="Scan for transmembrane helices (ChopChopMF Cell Biology)",
)


def _investigate_stub(session):
    """A stand-in for Investigate's `self` carrying only the `.session`
    attribute and the two bound methods (_merge_stored_and_live,
    _build_chart_rows) the CLI needs - both only ever read self.session,
    never any other GUI state, so this avoids constructing a real Qt
    ToolInstance just to reuse their logic headlessly."""
    import types
    from .investigate import Investigate
    stub = SimpleNamespace(session=session)
    stub._merge_stored_and_live = types.MethodType(Investigate._merge_stored_and_live, stub)
    stub._build_chart_rows = types.MethodType(Investigate._build_chart_rows, stub)
    return stub


def _merged_and_chart(session, structure):
    """(merged_by_residue, headers, rows) for `structure`, reusing
    Investigate's own merge/chart-row logic headlessly."""
    stub = _investigate_stub(session)
    store = annotations.get_store(session, structure)
    merged = stub._merge_stored_and_live(structure, store)
    headers, rows, _row_keys = stub._build_chart_rows(structure)
    return merged, headers, rows


def chopchop_healthcheck(session, structure):
    from .investigate import _compute_health_check
    merged, _headers, _rows = _merged_and_chart(session, structure)
    rows = _compute_health_check(merged, model=structure)
    if not rows:
        session.logger.info("chopchop healthcheck: no analyses have been run on this model yet")
        return
    for label, value_text, _bg, _fg in rows:
        session.logger.info(f"{label}: {value_text}")


chopchop_healthcheck_desc = CmdDesc(
    required=[("structure", AtomicStructureArg)],
    synopsis="Print the Investigate Health Check summary for a model",
)


def chopchop_report(session, structure, outputFile):
    from .investigate import Investigate, _compute_health_check, _build_report_pdf

    merged, headers, rows = _merged_and_chart(session, structure)
    health_rows = _compute_health_check(merged, model=structure)

    def draw_heatmap(figure):
        Investigate._draw_coverage_heatmap(SimpleNamespace(session=session), figure, structure)

    _build_report_pdf(outputFile, structure.name, health_rows, headers, rows, draw_heatmap)
    session.logger.info(f"chopchop report: wrote {outputFile}")


chopchop_report_desc = CmdDesc(
    required=[("structure", AtomicStructureArg), ("outputFile", StringArg)],
    synopsis="Write a multi-page PDF report (Health Check + heatmap + Chart) for a model",
)


def chopchop_domains(session, structure, json_file=None):
    from . import pae_domains
    pae_obj = getattr(structure, "alphafold_pae", None)
    if pae_obj is None:
        _fail(session, "chopchop domains", "no PAE data loaded on this model", json_file)
        return
    domains = pae_domains.compute_pae_domains(pae_obj, structure.residues)
    if len(domains) < 2:
        session.logger.info("chopchop domains: 1 domain (the whole model moves together)")
        _write_json(session, "chopchop domains", {"n_domains": 1, "domains": []}, json_file)
        return
    out_rows = []
    for i, domain_residues in enumerate(domains, start=1):
        summary = pae_domains.summarize_domain(domain_residues)
        plddt_text = (
            f"{summary['mean_plddt']:.1f} avg pLDDT, {summary['plddt_confident_pct']:.0f}% confident"
            if summary["mean_plddt"] is not None else "no pLDDT data"
        )
        session.logger.info(
            f"Domain {i} ({pae_domains.format_domain_label(summary)}), "
            f"{summary['size']} residues: {plddt_text}"
        )
        out_rows.append({"domain": i, "label": pae_domains.format_domain_label(summary), "size": int(summary["size"]),
                         "chains": summary["chain_ids"], "residue_ranges": summary["residue_ranges"],
                         "mean_plddt": None if summary["mean_plddt"] is None else float(summary["mean_plddt"]),
                         "plddt_confident_pct": None if summary["plddt_confident_pct"] is None else float(summary["plddt_confident_pct"])})
    _write_json(session, "chopchop domains", {"n_domains": len(domains), "domains": out_rows}, json_file)


chopchop_domains_desc = CmdDesc(
    required=[("structure", AtomicStructureArg)],
    keyword=[("json_file", SaveFileNameArg)],
    synopsis="Print PAE-based pseudo-rigid domains and their mean pLDDT for a model",
)


def chopchop_glycosites(session, structure, chain=None, sasa=5.0, json_file=None):
    from chimerax.core.commands import run
    from . import glyco_disulfide
    run(session, f"measure sasa {structure.atomspec}", log=False)    # sets atom.area; without it every SASA would read 0
    total = exposed = 0
    rows = []
    for chain_id, seq, residues in _chain_seq_residues(structure, chain):
        for hit in glyco_disulfide.scan_n_glycosylation_sites(seq, residues, sasa):
            r = hit["residue"]
            total += 1
            exposed += hit["exposed"]
            rows.append({"chain": chain_id, "residue": f"{r.name}{r.number}", "sequon": hit["sequon"], "exposed": bool(hit["exposed"]),
                         "sasa": float(hit["sasa"]), "plddt": None if hit["plddt"] is None else float(hit["plddt"])})
            plddt = f", pLDDT {hit['plddt']:.1f}" if hit["plddt"] is not None else ""
            session.logger.info(
                f"chain {chain_id} {r.name}{r.number} ({hit['sequon']}): "
                f"{'surface-exposed' if hit['exposed'] else 'buried'} (SASA {hit['sasa']:.1f}{plddt})"
            )
    session.logger.info(f"chopchop glycosites: {total} N-X-S/T sequon(s), {exposed} surface-exposed "
                        f"(a sequon is only a candidate site; see {glyco_disulfide.SEQUON_CITATION})")
    _write_json(session, "chopchop glycosites", {"sites": rows, "n_sequons": total, "n_exposed": exposed}, json_file)


chopchop_glycosites_desc = CmdDesc(
    required=[("structure", AtomicStructureArg)],
    keyword=[("chain", StringArg), ("sasa", FloatArg), ("json_file", SaveFileNameArg)],
    synopsis="List N-X-S/T glycosylation sequons with their surface exposure",
)


def chopchop_disulfides(session, structure, max_dist=2.5, json_file=None):
    from . import glyco_disulfide
    hits = glyco_disulfide.find_disulfides(structure.residues, max_dist)
    for h in hits:
        r1, r2 = h["residue1"], h["residue2"]
        session.logger.info(
            f"{r1.chain_id} {r1.name}{r1.number} - {r2.chain_id} {r2.name}{r2.number}: "
            f"SG-SG {h['distance']:.2f} A, {'bond in file' if h['bonded'] else 'geometry only'}"
        )
    n_bonded = sum(h["bonded"] for h in hits)
    rows = [{"chain1": h["residue1"].chain_id, "residue1": f"{h['residue1'].name}{h['residue1'].number}",
             "chain2": h["residue2"].chain_id, "residue2": f"{h['residue2'].name}{h['residue2'].number}",
             "sg_sg_distance": float(h["distance"]), "bonded": bool(h["bonded"])} for h in hits]
    _write_json(session, "chopchop disulfides", {"max_dist": max_dist, "pairs": rows, "n_bonded": n_bonded}, json_file)
    session.logger.info(f"chopchop disulfides: {len(hits)} candidate(s) within {max_dist} A, {n_bonded} with a bond in the file "
                        f"(real S-S is about 2.0-2.1 A; the cutoff is a heuristic, lower maxDist to be strict)")


chopchop_disulfides_desc = CmdDesc(
    required=[("structure", AtomicStructureArg)],
    keyword=[("max_dist", FloatArg), ("json_file", SaveFileNameArg)],
    synopsis="List Cys pairs with SG atoms close enough for a disulfide bond",
)


def chopchop_asymmetry(session, structure, chain1, chain2, min_separation=0, json_file=None):
    from . import asymmetry
    import numpy as np

    def residues_of(chain_id):
        for c in structure.chains:
            if c.chain_id == chain_id:
                return [r for r in c.existing_residues if r.find_atom("CA") is not None]
        return []

    r1, r2 = residues_of(chain1), residues_of(chain2)
    if not r1 or not r2:
        _fail(session, "chopchop asymmetry", "chain1/chain2 not found (or no C-alpha atoms) in this structure", json_file)
        return
    rows = lambda rs: [(r.number, r.name, r.find_atom("CA").scene_coord) for r in rs]
    i1, i2 = asymmetry.pair_residues(rows(r1), rows(r2))
    if len(i1) < 3:
        _fail(session, "chopchop asymmetry", "fewer than 3 residues can be paired between the chains (different sequences?)", json_file)
        return
    a = np.array([r1[i].find_atom("CA").scene_coord for i in i1])
    b = np.array([r2[j].find_atom("CA").scene_coord for j in i2])
    res = asymmetry.asymmetry(a, b, min_separation=min_separation)
    shorter = min(len(r1), len(r2))
    if len(i1) < 0.5 * shorter:
        session.logger.warning(
            f"chopchop asymmetry: only {len(i1)} of {shorter} residues could be paired between chain {chain1} and {chain2}; "
            "they are probably not copies of the same protein, so the number below is not meaningful"
        )
    for rs, idx, scores in ((r1, i1, res["per_residue"]), (r2, i2, res["per_residue"])):
        for k, i in enumerate(idx):
            rs[i].chopchop_asymmetry = float(scores[k])
    labels = ["%s%d" % (r1[i].name, r1[i].number) for i in i1]
    top = ", ".join("%s %.2f" % t for t in asymmetry.most_asymmetric(res["per_residue"], labels, 8))
    _write_json(session, "chopchop asymmetry", {"chain1": chain1, "chain2": chain2, "n_paired": int(res["n"]),
                "mean_distance_difference": float(res["global"]), "fraction_over_2A": float(res["fraction_over_2A"]),
                "most_asymmetric": [[l, float(v)] for l, v in asymmetry.most_asymmetric(res["per_residue"], labels, 8)]}, json_file)
    session.logger.info(
        f"chopchop asymmetry: chain {chain1} vs {chain2}, {res['n']} paired residues: mean distance difference "
        f"{res['global']:.2f} A, {100 * res['fraction_over_2A']:.1f}% of residue pairs differ by more than 2 A "
        f"(0 = identical shape; no superposition used). Most asymmetric: {top}. Per-residue values are stored as the "
        f"residue attribute chopchop_asymmetry (color by it with 'color byattribute chopchop_asymmetry')."
    )


chopchop_asymmetry_desc = CmdDesc(
    required=[("structure", AtomicStructureArg), ("chain1", StringArg), ("chain2", StringArg)],
    keyword=[("min_separation", IntArg), ("json_file", SaveFileNameArg)],
    synopsis="Compare the shape of two copies of a chain (homodimer asymmetry) through their C-alpha distance matrices",
)


def chopchop_interfacescores(session, structure, chain1, chain2, json_file=None):
    residues1 = [r for c in structure.chains if c.chain_id == chain1 for r in c.existing_residues]
    residues2 = [r for c in structure.chains if c.chain_id == chain2 for r in c.existing_residues]
    if not residues1 or not residues2:
        _fail(session, "chopchop interfacescores", "chain1/chain2 not found in this structure", json_file)
        return

    out = {"chain1": chain1, "chain2": chain2}
    pdockq, n_contacts = scoring.compute_pdockq(residues1, residues2)
    session.logger.info(f"pDockQ: {pdockq:.3f} ({n_contacts} contacts)")
    out.update(pdockq=float(pdockq), n_contacts=int(n_contacts))
    out["buried_area"] = float(scoring.compute_buried_area(residues1, residues2))
    session.logger.info(f"Buried area: {out['buried_area']:.1f} A^2")
    out["hbonds"] = int(scoring.compute_hbond_count(session, structure, chain1, chain2))
    session.logger.info(f"H-bonds: {out['hbonds']}")
    mpdockq, mp_n_contacts = scoring.compute_mpdockq(residues1, residues2)
    out.update(mpdockq=float(mpdockq))
    session.logger.info(f"mpDockQ: {mpdockq:.3f} ({mp_n_contacts} contacts)")
    salt_bridges = scoring.compute_salt_bridges(residues1, residues2)
    session.logger.info(f"Salt bridges (4 A): {len(salt_bridges)}")
    out["salt_bridges"] = len(salt_bridges)

    pae_obj = getattr(structure, "alphafold_pae", None)
    if pae_obj is not None:
        lis, clis, ilis = scoring.compute_lis_clis_ilis(residues1, residues2, pae_obj)
        session.logger.info(f"LIS / cLIS / iLIS: {lis:.3f} / {clis:.3f} / {ilis:.3f}")
        session.logger.info(
            f"ipSAE d0chn / d0dom / d0res: "
            f"{scoring.compute_ipsae_d0chn(residues1, residues2, pae_obj):.3f} / "
            f"{scoring.compute_ipsae_d0dom(residues1, residues2, pae_obj):.3f} / "
            f"{scoring.compute_ipsae_d0res(residues1, residues2, pae_obj):.3f}"
        )
        pdockq2, pdockq2_n_pairs = scoring.compute_pdockq2(residues1, residues2, pae_obj)
        session.logger.info(f"pDockQ2: {pdockq2:.3f} ({pdockq2_n_pairs} pairs)")
        out.update(lis=float(lis), clis=float(clis), ilis=float(ilis), pdockq2=float(pdockq2))
    else:
        session.logger.info("No AlphaFold PAE loaded on this model - LIS/cLIS/iLIS/ipSAE/pDockQ2 skipped")
    _write_json(session, "chopchop interfacescores", out, json_file)


chopchop_interfacescores_desc = CmdDesc(
    required=[("structure", AtomicStructureArg), ("chain1", StringArg), ("chain2", StringArg)],
    keyword=[("json_file", SaveFileNameArg)],
    synopsis="Print interface scores (pDockQ/mpDockQ/pDockQ2, buried area, H-bonds, salt bridges, LIS/ipSAE) between two chains",
)


def chopchop_compare(session, movingStructure, toStructure):
    from chimerax.core.commands import run
    from .structure_comparison import compare_structures
    results = compare_structures(session, toStructure, movingStructure)
    if not results:
        session.logger.error("chopchop compare: no chain pairing found")
        return
    for r in results:
        session.logger.info(
            f"Chain {r['match_chain']} vs. {r['ref_chain']}: final RMSD {r['final_rmsd']:.3f} A, "
            f"full RMSD {r['full_rmsd']:.3f} A ({r['n_atoms']} residues)"
        )
    run(
        session,
        f"color byattribute chopchop_compare_deviation #{movingStructure.id_string} "
        "palette blue:white:red"
    )


chopchop_compare_desc = CmdDesc(
    required=[("movingStructure", AtomicStructureArg)],
    keyword=[("toStructure", AtomicStructureArg)],
    required_arguments=["toStructure"],
    synopsis="Superpose movingStructure onto toStructure (matchmaker) and print per-chain-pairing RMSD",
)


def chopchop_batch(session, structures, chain1=None, chain2=None):
    from . import batch_analysis
    session.logger.info(", ".join(batch_analysis._HEADERS))
    for model in structures:
        if chain1 and chain2:
            groups = batch_analysis.resolve_chain_groups_same_letters(model, chain1, chain2)
        else:
            groups = batch_analysis.resolve_chain_groups_first_last(model)
        row = batch_analysis.score_model(session, model, groups)
        session.logger.info(", ".join(row))


chopchop_batch_desc = CmdDesc(
    required=[("structures", AtomicStructuresArg)],
    keyword=[("chain1", StringArg), ("chain2", StringArg)],
    synopsis="Batch interface scores across several models (Batch Analysis, same as the GUI's Batch tab)",
)


def chopchop_cellbiobatch(session, scan, structures):
    from . import batch_analysis
    do_phospho = scan in ("phospho", "all")
    do_signal = scan in ("signalpeptide", "all")
    do_tm = scan in ("tmhelix", "all")
    stub = SimpleNamespace(session=session)
    session.logger.info(", ".join(batch_analysis._CELLBIO_HEADERS))
    for model in structures:
        rows = batch_analysis.BatchAnalysis._cellbio_rows_for_model(stub, model, do_phospho, do_signal, do_tm)
        for row in rows:
            session.logger.info(", ".join(row))


chopchop_cellbiobatch_desc = CmdDesc(
    required=[
        ("scan", EnumOf(("phospho", "signalpeptide", "tmhelix", "all"))),
        ("structures", AtomicStructuresArg),
    ],
    synopsis="Batch Cell Biology scans across several models (Batch Analysis, same as the GUI's Cell Biology tab)",
)


def chopchop_pisa(session, xmlFile, structure):
    import xml.etree.ElementTree as ET
    from . import pdbepisa
    from .utils import get_settings

    try:
        residues_by_chain, defattr_lines = pdbepisa.parse_pdbepisa_xml_file(xmlFile)
    except (ET.ParseError, ValueError, OSError) as e:
        session.logger.error(f"chopchop pisa: could not read/parse {xmlFile}: {e}")
        return

    command = pdbepisa.generate_pisa_select_command(residues_by_chain, structure.id_string)
    if command is None:
        session.logger.info("chopchop pisa: no interacting residues found or XML file is empty/incorrect")
        return
    from chimerax.core.commands import run
    run(session, command)
    run(session, "color sel darkorange")

    output_dir = get_settings(session).defattr_output_dir or None
    try:
        output_file = pdbepisa.write_pisa_defattr_file(defattr_lines, xmlFile, output_dir)
        session.logger.info(f"chopchop pisa: wrote {output_file}, selected and colored {len(residues_by_chain)} chain(s) of interface residues")
    except OSError as e:
        session.logger.error(f"chopchop pisa: failed to write defattr file: {e}")


chopchop_pisa_desc = CmdDesc(
    required=[("xmlFile", StringArg), ("structure", AtomicStructureArg)],
    synopsis="Parse a PDBePISA interface-residues CSV or XML, write its .defattr, and select/color the interface residues",
)


def chopchop_guide(session, anchor=None):
    import webbrowser
    from .utils import GUIDE_BASE_URL
    url = f"{GUIDE_BASE_URL}#{anchor}" if anchor else GUIDE_BASE_URL
    webbrowser.open(url)
    session.logger.info(f"chopchop guide: opened {url}")


chopchop_guide_desc = CmdDesc(
    keyword=[("anchor", StringArg)],
    synopsis="Open the ChopChopMF guide in a browser, optionally at a specific section anchor",
)


def chopchop_hint(session, show=True):
    from . import hint
    hint.set_shown(session, show)


chopchop_hint_desc = CmdDesc(
    optional=[("show", BoolArg)],
    synopsis="Show (true) or hide (false) an optional one-line tip",
)
