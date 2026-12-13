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
Phospho Sites Tool
Scans a chosen chain's sequence for kinase phosphorylation-site consensus
motifs (see cellbio.py::PHOSPHO_MOTIFS), keeping only S/T/Y residues that are
both disordered (pLDDT below a threshold) and solvent-exposed (SASA above a
threshold) - the standard "flexible and accessible" filter for a real
phospho-acceptor site. Results are a heuristic motif match, not a calibrated
prediction - see docs/acknowledgements.md for per-motif citations.
"""

import os

from chimerax.core.tools import ToolInstance
from chimerax.core.commands import run
from chimerax.atomic import Residue
from chimerax.ui import MainToolWindow
from Qt.QtWidgets import (
    QVBoxLayout, QHBoxLayout, QLabel, QPushButton, QComboBox, QDoubleSpinBox,
    QDialog, QTableWidget, QTableWidgetItem, QHeaderView, QAbstractItemView, QInputDialog, QFrame, QTabWidget, QWidget,
    QFileDialog, QCheckBox, QMessageBox,
)
from Qt.QtCore import Qt

from .utils import make_scrollable, make_guide_button, busy_cursor, show_error, open_figure_dialog, CELLBIO_PALETTE, MIN_TAB_HEIGHT
from . import cellbio, kinome

_HEADER_PAD = 280    # px of the shared guide button + chain selector above the tabs

_KINASE_COLORS = {
    name: CELLBIO_PALETTE[i % len(CELLBIO_PALETTE)]
    for i, (name, *_rest) in enumerate(cellbio.PHOSPHO_MOTIFS)
}


class PhosphoSites(ToolInstance):

    SESSION_ENDURING = False
    SESSION_SAVE = True

    def __init__(self, session, tool_name):
        super().__init__(session, tool_name)
        self.display_name = "Phospho Sites"
        self.tool_window = MainToolWindow(self)
        self._hits = []
        self._kinome = []          # kinome.annotate() rows (+ plddt/sasa), sorted by ETD, once the Kinome button ran
        self._known, self._user = {}, {}      # UniProt known phosphosites {pos: info}; my table {residue: fold change}
        self._kinome_chain = self._kinome_structure = None  # chain/model those rows belong to (the combo may point elsewhere later)
        self._build_ui()
        self.tool_window.manage('side')

    def _build_ui(self):
        outer = QVBoxLayout()
        layout = outer                      # guide button and chain selector are shared by both tabs
        layout.addWidget(make_guide_button("5-cell-biology"))
        self.chain_selector = QComboBox()
        layout.addWidget(QLabel("Model : Chain"))
        layout.addWidget(self.chain_selector)
        refresh_button = QPushButton("↻ Refresh model list")
        refresh_button.clicked.connect(self._refresh_chain_list)
        layout.addWidget(refresh_button)

        tabs = QTabWidget()
        outer.addWidget(tabs)

        page = QWidget()
        layout = QVBoxLayout()
        layout.setAlignment(Qt.AlignTop)
        description = QLabel("Heuristic prediction only - see guide for methodology/citations.")
        description.setWordWrap(True)
        layout.addWidget(description)

        row = QHBoxLayout()
        row.addWidget(QLabel("pLDDT <"))
        self.plddt_spin = QDoubleSpinBox()
        self.plddt_spin.setRange(0.0, 100.0)
        self.plddt_spin.setValue(70.0)
        row.addWidget(self.plddt_spin)
        row.addWidget(QLabel("SASA (Å²) >"))
        self.sasa_spin = QDoubleSpinBox()
        self.sasa_spin.setRange(0.0, 1000.0)
        self.sasa_spin.setValue(5.0)
        row.addWidget(self.sasa_spin)
        layout.addLayout(row)

        self.run_button = QPushButton("ChopChop predict Phospho Sites")
        self.run_button.clicked.connect(self._run)
        layout.addWidget(self.run_button)

        self.results_button = QPushButton("Show Results…")
        self.results_button.clicked.connect(self._show_results)
        self.results_button.setEnabled(False)
        layout.addWidget(self.results_button)
        self.motif_worm_button = QPushButton("Colour motif hits on the cartoon (no thickness)")
        self.motif_worm_button.clicked.connect(self._show_motif_worm)
        self.motif_worm_button.setEnabled(False)
        layout.addWidget(self.motif_worm_button)
        motif_restore = QPushButton("Restore previous cartoon / colours")
        motif_restore.clicked.connect(self._restore_view)
        layout.addWidget(motif_restore)
        page.setLayout(layout)
        tabs.addTab(make_scrollable(page, max(MIN_TAB_HEIGHT, page.sizeHint().height() + _HEADER_PAD)), "Motif Predictor")

        page = QWidget()
        layout = QVBoxLayout()
        layout.setAlignment(Qt.AlignTop)
        # --- AlphaFold Kinome: independent of the motif scan above (covers every catalogued Ser/Thr site) ---
        layout.addWidget(QLabel("Kinase predictions from the AlphaFold DB (needs network)."))
        self.kinome_button = QPushButton("Fetch AlphaFold Kinome predictions")
        self.kinome_button.setToolTip("Asks the AlphaFold DB for the predicted kinases of every catalogued Ser/Thr site "
                                      "of the selected chain (CC BY-NC 4.0 data). No motif scan needed.")
        self.kinome_button.clicked.connect(self._fetch_kinome)
        layout.addWidget(self.kinome_button)
        self.caveats_button = QPushButton("How to read these results…")
        self.caveats_button.clicked.connect(
            lambda: QMessageBox.information(self.tool_window.ui_area, "AlphaFold Kinome", kinome.CAVEATS))
        layout.addWidget(self.caveats_button)
        self.provenance_label = QLabel("")
        self.provenance_label.setWordWrap(True)
        self.provenance_label.setMinimumHeight(4 * self.provenance_label.fontMetrics().height())
        layout.addWidget(self.provenance_label)
        self.kinome_results_button = QPushButton("Show Kinome Results…")
        self.kinome_results_button.clicked.connect(self._show_kinome_results)
        self.kinome_results_button.setEnabled(False)
        layout.addWidget(self.kinome_results_button)

        self.view_selector = QComboBox()
        self.view_selector.addItems(kinome.VIEWS)
        layout.addWidget(self.view_selector)
        self.worm_button = QPushButton("Show selected view")
        self.worm_button.setToolTip("Tube thickness = AlphaFold Kinome score (ETD@10) at the catalogued sites; colour depends on the view.")
        self.worm_button.clicked.connect(self._show_worm)
        self.worm_button.setEnabled(False)
        layout.addWidget(self.worm_button)
        self.user_button = QPushButton("Load my phosphosite table…")
        self.user_button.setToolTip("csv/tsv with a header; column position/site/residue (e.g. S19), optional uniprot and fold-change columns. "
                                    "Shown next to the Kinome results and as the view 'my phosphosite table vs Kinome'.")
        self.user_button.clicked.connect(self._load_user_table)
        self.user_button.setEnabled(False)
        layout.addWidget(self.user_button)
        self.export_button = QPushButton("Export experiment shortlist (CSV)…")
        self.export_button.setToolTip("All catalogued sites with S/T to A and D/E suggestions, sequence context, UniProt and my-table columns. "
                                      + kinome.RECOMMENDED_NOTE)
        self.export_button.clicked.connect(self._export_shortlist)
        self.export_button.setEnabled(False)
        layout.addWidget(self.export_button)
        self.scatter_button = QPushButton("Scatter: ETD vs pLDDT / SASA…")
        self.scatter_button.clicked.connect(self._show_scatter)
        self.scatter_button.setEnabled(False)
        layout.addWidget(self.scatter_button)
        self.restore_button = QPushButton("Restore previous cartoon / colours")
        self.restore_button.clicked.connect(self._restore_view)
        layout.addWidget(self.restore_button)

        def chips(items):                   # one compact, wrapping legend line instead of a row per entry
            label = QLabel(" ".join(f'<span style="background-color:{c}; color:{fg}; padding:1px 4px;">{txt}</span>'
                                    for c, fg, txt in items))
            label.setWordWrap(True)
            return label

        trust = QLabel("<b>Site trust (ETD@10)</b>: expected number of true kinases among the 10 top-ranked; "
                       "tube thickness and colour (higher = more reliable).")
        trust.setWordWrap(True)
        layout.addWidget(trust)
        layout.addWidget(chips([(kinome.etd_color(mid), "black", f"{rng} {name}") for name, rng, mid in kinome.TIERS]))
        layout.addWidget(QLabel("<b>Overlay view</b> (motif thresholds from the other tab):"))
        layout.addWidget(chips([(c, "white", txt) for c, txt in kinome.OVERLAY]))
        layout.addWidget(QLabel("<b>My table / UniProt overlays:</b>"))
        layout.addWidget(chips([(c, "white", txt) for c, txt in kinome.REF_OVERLAY]))
        note = QLabel(kinome.OVERLAY_NOTE)
        note.setWordWrap(True)
        layout.addWidget(note)
        page.setLayout(layout)
        # open tall enough to show every button without scrolling (page hint + shared header above the tabs)
        tabs.addTab(make_scrollable(page, max(MIN_TAB_HEIGHT, page.sizeHint().height() + _HEADER_PAD)), "AlphaFold Kinome")

        self.tool_window.ui_area.setLayout(outer)
        self._refresh_chain_list()

    def _refresh_chain_list(self):
        self.chain_selector.clear()
        for model in self.session.models.list():
            if not hasattr(model, "chains"):
                continue
            for chain in model.chains:
                self.chain_selector.addItem(f"{model.id_string}:{chain.chain_id}")

    def _selected_chain(self):
        text = self.chain_selector.currentText()
        if not text:
            return None
        model_id, chain_id = text.split(":", 1)
        for model in self.session.models.list():
            if model.id_string == model_id and hasattr(model, "chains"):
                for chain in model.chains:
                    if chain.chain_id == chain_id:
                        return chain
        return None

    def _run(self):
        with busy_cursor(self.run_button):
            chain = self._selected_chain()
            if chain is None:
                show_error(self.tool_window.ui_area, "ChopChopMF", "Select a model:chain first.")
                return
            try:
                self.session.logger.status("Phospho Sites: measuring SASA...")
                run(self.session, f"measure sasa #{chain.structure.id_string}")
            except Exception as e:
                show_error(self.tool_window.ui_area, "ChopChopMF", f"SASA calculation failed: {e}")
                return
            sequence, residues = cellbio.sequence_and_residues(chain)
            self._hits = cellbio.scan_phospho_sites(
                sequence, residues, self.plddt_spin.value(), self.sasa_spin.value())
            self._write_attributes(chain.structure, residues)
            self.results_button.setEnabled(True)

            if self._hits:
                kinome.remember_look(chain.structure)       # so "Restore previous cartoon / colours" also undoes this
                sel = " ".join(f"/{h['residue'].chain_id}:{h['residue'].number}" for h in self._hits)
                run(self.session, f"select {sel}")
                run(self.session, f"style {sel} sphere")
                for h in self._hits:
                    kinase = h["kinases"][0][0]
                    r = h["residue"]
                    run(self.session, f"color /{r.chain_id}:{r.number} {_KINASE_COLORS[kinase]}")
            self.session.logger.info(f"Phospho Sites: {len(self._hits)} residue(s) flagged.")
            self.motif_worm_button.setEnabled(bool(self._hits))

    def _fetch_kinome(self):
        with busy_cursor(self.kinome_button):
            chain = self._selected_chain()
            if chain is None:
                show_error(self.tool_window.ui_area, "ChopChopMF", "Select a model:chain first.")
                return
            s = chain.structure
            uniprot = kinome.uniprot_from_text(s.name, os.path.basename(getattr(s, "filename", "") or ""))
            if not uniprot:
                uniprot, ok = QInputDialog.getText(self.tool_window.ui_area, "ChopChopMF", "UniProt accession of this chain:")
                if not ok or not uniprot.strip():
                    return
                uniprot = uniprot.strip().upper()
                if not kinome._ACCESSION.fullmatch(uniprot):
                    show_error(self.tool_window.ui_area, "ChopChopMF", f"`{uniprot}` is not a UniProt accession (e.g. P12931 or Q9NVE7).")
                    return
            try:
                sites = kinome.fetch_sites(uniprot)
            except Exception as e:
                show_error(self.tool_window.ui_area, "ChopChopMF", f"AlphaFold DB request failed: {e}")
                return
            try:
                run(self.session, f"measure sasa #{s.id_string}", log=False)
            except Exception:
                pass                                   # SASA column just stays 0
            self.session.logger.info("Phospho Sites: " + kinome.remember_provenance(s, uniprot))
            self.provenance_label.setText(kinome.provenance_for(s))
            self._known, self._user = kinome.known_phosphosites(kinome.uniprot_entry(uniprot)), {}
            self._uniprot = uniprot
            kinome.register_attrs(self.session)
            sequence, residues = cellbio.sequence_and_residues(chain)
            motifs = {h["residue"]: [k for k, _c, _a in h["kinases"]]
                      for h in cellbio.scan_phospho_sites(sequence, residues, 101.0, -1.0)}   # filters off: motif match only
            rows = kinome.annotate(residues, sites, motifs)
            for row in rows:
                row["plddt"], row["sasa"] = cellbio._residue_plddt(row["residue"]), cellbio._residue_sasa(row["residue"])
            self._kinome = sorted(rows, key=lambda r: -r["site"]["etd"])
            self._kinome_chain, self._kinome_structure = chain, s
            self.session.logger.info(f"Phospho Sites: {len(rows)} catalogued AFK site(s) matched ({uniprot}). {kinome.KINOME_LICENSE}")
            for button in (self.worm_button, self.kinome_results_button, self.scatter_button, self.user_button, self.export_button):
                button.setEnabled(bool(rows))
            if not rows:
                show_error(self.tool_window.ui_area, "ChopChopMF",
                           f"No catalogued AlphaFold Kinome sites match this chain ({uniprot}): the protein may not be covered, "
                           "the ID may be wrong, or the residue numbering differs from UniProt.")
                return
            self._show_kinome_results()

    def _kinome_chain_alive(self):
        """The chain the Kinome rows belong to, or None (with a message) if its model was closed."""
        chain = self._kinome_chain
        if chain is None or self._kinome_structure.deleted:
            self._kinome, self._kinome_chain, self._kinome_structure = [], None, None
            for button in (self.worm_button, self.kinome_results_button, self.scatter_button, self.user_button, self.export_button):
                button.setEnabled(False)
            show_error(self.tool_window.ui_area, "ChopChopMF", "The model of the fetched Kinome data was closed - fetch again.")
            return None
        return chain

    def _show_worm(self):
        chain = self._kinome_chain_alive() if self._kinome else None
        if chain is not None:
            sequence, residues = cellbio.sequence_and_residues(chain)
            mode = self.view_selector.currentIndex()
            if mode == 6 and not self._user:
                show_error(self.tool_window.ui_area, "ChopChopMF", "Load your phosphosite table first.")
                return
            ref = {5: lambda: {h["residue"] for h in cellbio.scan_phospho_sites(      # thresholds of the Motif Predictor tab
                      sequence, residues, self.plddt_spin.value(), self.sasa_spin.value())},
                   6: lambda: set(self._user), 7: lambda: {r for r in residues if r.number in self._known}}.get(mode, lambda: set())()
            fam = kinome.apply_view(self.session, chain.structure, self._kinome, mode, ref)
            if fam:
                self.session.logger.info("Kinase family colours: " + ", ".join(f"{f} {c}" for f, c in fam.items()))

    def _load_user_table(self):
        chain = self._kinome_chain_alive()
        if chain is None:
            return
        path, _ = QFileDialog.getOpenFileName(self.tool_window.ui_area, "My phosphosite table", "", "Tables (*.csv *.tsv *.txt);;All files (*)")
        if not path:
            return
        try:
            with open(path, encoding="utf-8-sig") as f:
                user, other = kinome.parse_user_table(f.read(), self._uniprot)
        except (OSError, ValueError) as e:
            show_error(self.tool_window.ui_area, "ChopChopMF", f"Could not read the table: {e}")
            return
        _seq, residues = cellbio.sequence_and_residues(chain)
        for r in self._user:                                   # forget an earlier table
            r.chopchop_user_fc = None
        self._user, missed = kinome.match_user_sites(residues, user)
        for r, fc in self._user.items():
            r.chopchop_user_fc = fc
        cat = {x["residue"] for x in self._kinome}
        n_both = sum(1 for r in self._user if r in cat)
        msg = (f"Phospho Sites: my table - {len(self._user)} site(s) matched, {n_both} of them in the Kinome catalogue; "
               f"{len(missed)} not found or of another residue type; {other} row(s) of other proteins skipped.")
        if missed:
            msg += " Not matched: " + ", ".join(f"{a or ''}{p}" for p, a in missed[:20]) + (" ..." if len(missed) > 20 else "")
        self.session.logger.info(msg)
        self._show_kinome_results()

    def _export_shortlist(self):
        chain = self._kinome_chain_alive() if self._kinome else None
        if chain is None:
            return
        path, _ = QFileDialog.getSaveFileName(self.tool_window.ui_area, "Experiment shortlist", "kinome_shortlist.csv", "CSV (*.csv)")
        if not path:
            return
        seq, residues = cellbio.sequence_and_residues(chain)
        try:
            kinome.write_shortlist(path, kinome.shortlist_rows(self._kinome, seq, residues, self._known, self._user))
        except (OSError, ValueError) as e:
            show_error(self.tool_window.ui_area, "ChopChopMF", f"Could not write the file: {e}")
            return
        self.session.logger.info(f"Phospho Sites: shortlist written to {path} ({kinome.RECOMMENDED_NOTE}).")

    def _show_motif_worm(self):
        chain = self._selected_chain()
        if chain is not None and self._hits:
            hits = {h["residue"]: h for h in self._hits}
            kinome.apply_sites(self.session, chain.structure, {},   # thickness is reserved for the Kinome score
                               {r: _KINASE_COLORS[h["kinases"][0][0]] for r, h in hits.items()})
            self.session.logger.info("Motif hits coloured on the cartoon (colour = first matching kinase motif). Thickness is reserved for the "
                                     "AlphaFold Kinome score - use the Kinome tab.")

    def _show_scatter(self):
        if not self._kinome or self._kinome_chain_alive() is None:
            return
        rows = self._kinome
        cols = {"plddt": "pLDDT", "sasa": "SASA (Å²)"}

        def draw(fig):
            axes = fig.subplots(1, 2)
            for ax, key in zip(axes, cols):
                pts = ax.scatter([r[key] or 0 for r in rows], [r["site"]["etd"] for r in rows],
                                 c=[kinome.etd_color(r["site"]["etd"]) for r in rows], edgecolor="black", s=70, picker=True)
                ax.set_xlabel(cols[key]); ax.set_ylabel("ETD@10")
                for lo in (1.25, 1.75, 2.25, 2.75):
                    ax.axhline(lo, color="gray", lw=0.5, ls=":")
            fig.suptitle("Kinome site trust vs structure context - click a point to select the residue")

        def pick(event):
            r = rows[int(event.ind[0])]["residue"]
            if r.deleted:
                return
            run(self.session, f"select /{r.chain_id}:{r.number}; view /{r.chain_id}:{r.number}")

        open_figure_dialog(self.tool_window.ui_area, draw, "Kinome: ETD vs context", on_pick=pick)

    def _restore_view(self):
        chain = self._selected_chain()
        structures = [chain.structure] if chain is not None else []
        if self._kinome_structure is not None and not self._kinome_structure.deleted and self._kinome_structure not in structures:
            structures.append(self._kinome_structure)                   # the model the Kinome view was drawn on
        if not any([kinome.restore_view(self.session, s) for s in structures]):
            self.session.logger.info("Phospho Sites: nothing to restore (no worm plot drawn for this model).")

    def _write_attributes(self, structure, candidates):
        Residue.register_attr(self.session, "chopchop_phospho_kinase", "Phospho Sites", attr_type=str)
        hit_map = {h["residue"]: h for h in self._hits}
        for res in candidates:
            hit = hit_map.get(res)
            if hit is not None:
                res.chopchop_phospho_kinase = ", ".join(k for k, _c, _a in hit["kinases"])
            else:
                try:
                    delattr(res, "chopchop_phospho_kinase")
                except AttributeError:
                    pass

    def _show_results(self):
        dialog = QDialog(self.tool_window.ui_area)
        dialog.setWindowTitle("Phospho Sites - Results")
        dialog.setAttribute(Qt.WA_DeleteOnClose)
        dialog.resize(650, 550)
        layout = QVBoxLayout()

        legend = QLabel(" &nbsp; ".join(
            f'<span style="background-color:{color}; color:white; padding:1px 5px; '
            f'border-radius:3px;">{kinase}</span>'
            for kinase, color in _KINASE_COLORS.items()))
        legend.setWordWrap(True)
        layout.addWidget(legend)
        hint = QLabel("Click a row to select that residue in the 3D view.")
        hint.setWordWrap(True)
        layout.addWidget(hint)

        table = QTableWidget(len(self._hits), 5)
        table.setHorizontalHeaderLabels(["Chain", "Residue", "Motif kinase(s)", "pLDDT", "SASA (Å²)"])
        for i, h in enumerate(self._hits):
            r = h["residue"]
            kinases = ", ".join(f"{k}{' (approx.)' if a else ''}" for k, _c, a in h["kinases"])
            values = [r.chain_id, f"{r.name}{r.number}", kinases, f"{h['plddt']:.1f}", f"{h['sasa']:.1f}"]
            for col, value in enumerate(values):
                item = QTableWidgetItem(value)
                item.setFlags(item.flags() & ~Qt.ItemIsEditable)
                table.setItem(i, col, item)
        table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        table.verticalHeader().setVisible(False)
        table.setSortingEnabled(True)
        table.setSelectionBehavior(QAbstractItemView.SelectRows)
        table.cellClicked.connect(lambda row, _col: self._select_hit(row))
        layout.addWidget(table)

        close_button = QPushButton("Close")
        close_button.clicked.connect(dialog.close)
        layout.addWidget(close_button)
        dialog.setLayout(layout)
        dialog.finished.connect(lambda _result: run(self.session, "view"))
        dialog.show()

    def _show_kinome_results(self):
        dialog = QDialog(self.tool_window.ui_area)
        dialog.setWindowTitle("Phospho Sites - AlphaFold Kinome results")
        dialog.setAttribute(Qt.WA_DeleteOnClose)
        dialog.resize(1050, 550)
        layout = QVBoxLayout()
        note = QLabel("Every catalogued Ser/Thr site of the chain, sorted by site trust (ETD@10). Kinase predictions are "
                      "hypotheses, not confirmed pairs; the motif column is the heuristic match, not a filter. "
                      "Click a row to select that residue; see \"How to read these results\" before interpreting. " + kinome.KINOME_LICENSE)
        note.setWordWrap(True)
        layout.addWidget(note)
        headers = ["Chain", "Residue", "ETD@10", "Tier", "Top kinases (P)", "Motif vs AFK top 10", "pLDDT", "SASA (Å²)", "UniProt known", "My table"]
        table = QTableWidget(len(self._kinome), len(headers))
        table.setHorizontalHeaderLabels(headers)
        for i, row in enumerate(self._kinome):
            r, s = row["residue"], row["site"]
            motif = ("no motif hit" if row["agrees"] is None else
                     f"{', '.join(row['motifs'])}: " + ("family in top 10" if row["agrees"] else "family not in top 10"))
            top = ", ".join(f"{n} {p:.2f}" for n, _f, p in s["kinases"][:3])
            for col, value in enumerate([r.chain_id, f"{r.name}{r.number}", float(s["etd"]), s["tier"], top, motif,
                                         float(row["plddt"] or 0), float(row["sasa"] or 0),
                                         kinome.known_text(self._known.get(r.number)),
                                         "-" if not self._user else ("not in table" if r not in self._user else
                                                                     ("yes" if self._user[r] is None else f"yes, FC {self._user[r]}"))]):
                item = QTableWidgetItem()
                item.setData(Qt.DisplayRole, round(value, 2) if isinstance(value, float) else value)   # numbers sort numerically
                item.setFlags(item.flags() & ~Qt.ItemIsEditable)
                if col == 0:
                    item.setData(Qt.UserRole, kinome.recommended(row))     # for the "recommended only" filter
                table.setItem(i, col, item)
        table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        table.horizontalHeader().setStretchLastSection(True)
        table.verticalHeader().setVisible(False)
        table.setSortingEnabled(True)
        table.setSelectionBehavior(QAbstractItemView.SelectRows)

        def select_row(r_, _c):
            res = next(x["residue"] for x in self._kinome if f"{x['residue'].name}{x['residue'].number}" == table.item(r_, 1).text()
                       and x["residue"].chain_id == table.item(r_, 0).text())
            if res.deleted:
                return
            run(self.session, f"select /{res.chain_id}:{res.number}")
            run(self.session, f"view /{res.chain_id}:{res.number}")
        table.cellClicked.connect(select_row)
        only_rec = QCheckBox("Only recommended sites (" + kinome.RECOMMENDED_NOTE + ")")
        only_rec.toggled.connect(lambda on: [table.setRowHidden(i, on and not table.item(i, 0).data(Qt.UserRole)) for i in range(table.rowCount())])
        layout.addWidget(only_rec)
        layout.addWidget(table)
        if self._user:
            cat = {x["residue"] for x in self._kinome}
            outside = [f"{r.name}{r.number}" for r in self._user if r not in cat]
            extra = QLabel(f"Sites of my table that are not in the Kinome catalogue ({len(outside)}): " + (", ".join(outside) or "none")
                           + ". Not catalogued does not mean unlikely.")
            extra.setWordWrap(True)
            layout.addWidget(extra)
        close_button = QPushButton("Close")
        close_button.clicked.connect(dialog.close)
        layout.addWidget(close_button)
        dialog.setLayout(layout)
        dialog.show()

    def _select_hit(self, row):
        if row >= len(self._hits):
            return
        r = self._hits[row]["residue"]
        run(self.session, f"select /{r.chain_id}:{r.number}")
        run(self.session, f"view /{r.chain_id}:{r.number}")
