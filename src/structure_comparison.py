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
Structure Compare Tool
Superposes one open model onto another via ChimeraX's own `matchmaker`
command (sequence alignment + iterative-pruned Kabsch fit - no
reimplementation of either), then reports the overall RMSD per matched
chain pairing plus a per-residue Cα deviation, e.g. to compare an AlphaFold
prediction against an experimental structure of the same protein. Every
sequence-aligned residue is included in the per-residue deviation (not just
the ones surviving matchmaker's own outlier pruning), so a divergent loop
or domain is still visible rather than silently dropped.
"""

import numpy as np

from chimerax.core.tools import ToolInstance
from chimerax.core.commands import run
from chimerax.atomic import Residue
from chimerax.ui import MainToolWindow
from Qt.QtWidgets import (
    QVBoxLayout, QLabel, QPushButton, QComboBox, QDialog,
    QTableWidget, QTableWidgetItem, QHeaderView, QAbstractItemView,
)
from Qt.QtCore import Qt

from .utils import make_guide_button, busy_cursor, show_error, open_figure_dialog, track_dialog


def compare_structures(session, ref_model, moving_model):
    """Superpose `moving_model` onto `ref_model`, write the per-residue Cα
    deviation (Å) as 'chopchop_compare_deviation' on moving_model's
    residues, and return a list of per-chain-pairing result dicts:
    {"ref_chain", "match_chain", "final_rmsd", "full_rmsd", "n_atoms", "hits"}
    - "hits" is [(moving_residue, deviation), ...] sorted by
    (chain_id, number). Returns [] if matchmaker couldn't pair any chains
    (e.g. no shared sequence)."""
    command = f"matchmaker #{moving_model.id_string} to #{ref_model.id_string}"
    session.logger.info(f"Running command: {command}")
    ret_vals = run(session, command)
    if not ret_vals:
        return []

    Residue.register_attr(session, "chopchop_compare_deviation", "Structure Compare", attr_type=float)
    results = []
    covered_residues = set()
    for pairing in ret_vals:
        match_atoms = pairing["full match atoms"]
        ref_atoms = pairing["full ref atoms"]
        if len(match_atoms) == 0:
            continue
        deviations = np.linalg.norm(match_atoms.scene_coords - ref_atoms.scene_coords, axis=1)

        hits = []
        for atom, deviation in zip(match_atoms, deviations):
            res = atom.residue
            res.chopchop_compare_deviation = round(float(deviation), 2)
            covered_residues.add(res)
            hits.append((res, float(deviation)))
        hits.sort(key=lambda h: (h[0].chain_id, h[0].number))

        results.append({
            "ref_chain": ref_atoms[0].residue.chain_id,
            "match_chain": match_atoms[0].residue.chain_id,
            "final_rmsd": float(pairing["final RMSD"]),
            "full_rmsd": float(pairing["full RMSD"]),
            "n_atoms": len(match_atoms),
            "hits": hits,
        })

    # A residue no longer covered by any chain pairing in this run (moved to
    # a different model, or this comparison simply didn't reach it) loses
    # any leftover deviation value from an earlier comparison, rather than
    # silently keeping a stale number.
    for res in moving_model.residues:
        if res not in covered_residues:
            try:
                delattr(res, "chopchop_compare_deviation")
            except AttributeError:
                pass

    return results


class StructureComparison(ToolInstance):

    SESSION_ENDURING = False
    SESSION_SAVE = True

    def __init__(self, session, tool_name):
        super().__init__(session, tool_name)
        self.display_name = "Structure Compare"
        self.tool_window = MainToolWindow(self)
        self._results = []
        self._open_dialogs = []
        self._build_ui()
        self.tool_window.manage('side')

    def _build_ui(self):
        layout = QVBoxLayout()
        layout.setAlignment(Qt.AlignTop)
        layout.addWidget(make_guide_button("4-analyze-structure"))
        description = QLabel(
            "Superposes one model onto another (ChimeraX's own matchmaker command - "
            "sequence alignment + Kabsch fit) and reports RMSD plus a per-residue "
            "Cα deviation, e.g. an AlphaFold prediction vs. an experimental structure."
        )
        description.setWordWrap(True)
        layout.addWidget(description)

        refresh_button = QPushButton("↻ Refresh model list")
        refresh_button.clicked.connect(self._refresh_model_lists)
        layout.addWidget(refresh_button)

        layout.addWidget(QLabel("Reference model (stays fixed):"))
        self.ref_selector = QComboBox()
        layout.addWidget(self.ref_selector)

        layout.addWidget(QLabel("Moving model (gets superposed):"))
        self.moving_selector = QComboBox()
        layout.addWidget(self.moving_selector)

        self.run_button = QPushButton("ChopChop Compare Structures")
        self.run_button.clicked.connect(self._run)
        layout.addWidget(self.run_button)

        self.summary_label = QLabel("")
        self.summary_label.setWordWrap(True)
        layout.addWidget(self.summary_label)

        self.results_button = QPushButton("Show Results…")
        self.results_button.clicked.connect(self._show_results)
        self.results_button.setEnabled(False)
        layout.addWidget(self.results_button)

        self.tool_window.ui_area.setLayout(layout)
        self._refresh_model_lists()

    def _refresh_model_lists(self):
        previous_ref = self.ref_selector.currentData()
        previous_moving = self.moving_selector.currentData()
        self.ref_selector.clear()
        self.moving_selector.clear()
        models = [m for m in self.session.models.list() if hasattr(m, "residues")]
        for m in models:
            label = f"#{m.id_string} {m.name}"
            self.ref_selector.addItem(label, userData=m)
            self.moving_selector.addItem(label, userData=m)
        if previous_ref in models:
            self.ref_selector.setCurrentIndex(models.index(previous_ref))
        if previous_moving in models:
            self.moving_selector.setCurrentIndex(models.index(previous_moving))
        elif len(models) > 1:
            self.moving_selector.setCurrentIndex(1)

    def _run(self):
        with busy_cursor(self.run_button):
            ref_model = self.ref_selector.currentData()
            moving_model = self.moving_selector.currentData()
            if ref_model is None or moving_model is None:
                show_error(self.tool_window.ui_area, "ChopChopMF", "Pick a reference and a moving model first.")
                return
            if ref_model is moving_model:
                show_error(self.tool_window.ui_area, "ChopChopMF", "Reference and moving model must be different.")
                return
            self.session.logger.status("Structure Compare: superposing...")
            try:
                self._results = compare_structures(self.session, ref_model, moving_model)
            except Exception as e:
                show_error(self.tool_window.ui_area, "ChopChopMF", f"Comparison failed:\n{e}")
                return

            if not self._results:
                self.summary_label.setText("No chain pairing found - the two models may not share enough sequence.")
                self.results_button.setEnabled(False)
                self.session.logger.error("Structure Compare: no chain pairing found.")
                return

            lines = [
                f"Chain {r['match_chain']} vs. {r['ref_chain']}: "
                f"final RMSD {r['final_rmsd']:.3f} Å, full RMSD {r['full_rmsd']:.3f} Å ({r['n_atoms']} residues)"
                for r in self._results
            ]
            lines.append("Colored by deviation: blue = low, white = mid, red = high.")
            self.summary_label.setText("\n".join(lines))
            self.results_button.setEnabled(True)
            self.session.logger.info("Structure Compare: " + "; ".join(lines))

            run(
                self.session,
                f"color byattribute chopchop_compare_deviation #{moving_model.id_string} "
                "palette blue:white:red"
            )

    def _all_hits(self):
        return [hit for pairing in self._results for hit in pairing["hits"]]

    def _show_results(self):
        dialog = QDialog(self.tool_window.ui_area)
        dialog.setWindowTitle("Structure Compare - Results")
        dialog.setAttribute(Qt.WA_DeleteOnClose)
        dialog.resize(600, 550)
        layout = QVBoxLayout()

        hint = QLabel("Click a row to select and view that residue. Higher deviation = less similar position after superposition.")
        hint.setWordWrap(True)
        layout.addWidget(hint)

        hits = self._all_hits()
        table = QTableWidget(len(hits), 4)
        table.setHorizontalHeaderLabels(["Chain", "Residue #", "Name", "Deviation (Å)"])
        for i, (res, deviation) in enumerate(hits):
            values = [res.chain_id, str(res.number), res.name, f"{deviation:.2f}"]
            for col, value in enumerate(values):
                item = QTableWidgetItem(value)
                item.setFlags(item.flags() & ~Qt.ItemIsEditable)
                table.setItem(i, col, item)
        table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        table.verticalHeader().setVisible(False)
        table.setSortingEnabled(True)
        table.setSelectionBehavior(QAbstractItemView.SelectRows)
        table.cellClicked.connect(lambda row, _col: self._select_hit(row, hits))
        layout.addWidget(table)

        plot_button = QPushButton("Open deviation plot")
        plot_button.clicked.connect(self._open_deviation_plot)
        layout.addWidget(plot_button)

        close_button = QPushButton("Close")
        close_button.clicked.connect(dialog.close)
        layout.addWidget(close_button)
        dialog.setLayout(layout)
        dialog.finished.connect(lambda _result: run(self.session, "view"))
        dialog.show()

    def _select_hit(self, row, hits):
        if row >= len(hits):
            return
        res, _deviation = hits[row]
        spec = f"/{res.chain_id}:{res.number}"
        run(self.session, f"select {spec}")
        run(self.session, f"view {spec}")

    def _draw_deviation_figure(self, figure):
        hits = self._all_hits()
        ax = figure.add_subplot(111)
        if not hits:
            ax.text(0.5, 0.5, "No data.", ha="center", va="center")
            return
        numbers = [res.number for res, _dev in hits]
        deviations = [dev for _res, dev in hits]
        ax.plot(numbers, deviations, color="#4c6a8a", linewidth=1.2)
        ax.set_xlabel("Residue number (moving model)")
        ax.set_ylabel("Cα deviation (Å)")
        ax.set_title("Structure Compare - per-residue deviation")
        figure.tight_layout()

    def _open_deviation_plot(self):
        dialog = open_figure_dialog(self.tool_window.ui_area, self._draw_deviation_figure, "Deviation per residue")
        track_dialog(self._open_dialogs, dialog)
