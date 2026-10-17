# vim: set expandtab shiftwidth=4 softtabstop=4:

"""
Glyco and Disulfide Tool
GUI for glyco_disulfide.py: lists N-X-S/T glycosylation sequons (with surface exposure) and Cys pairs whose SG atoms are
close enough for a disulfide bond. Same computation as `chopchop glycosites` / `chopchop disulfides`; a row click
selects the residues in ChimeraX. A sequon is only a candidate site and the 2.5 A disulfide cutoff is a heuristic.
"""

from chimerax.core.tools import ToolInstance
from chimerax.core.commands import run
from chimerax.atomic import AtomicStructure
from chimerax.ui import MainToolWindow
from Qt.QtWidgets import (
    QVBoxLayout, QHBoxLayout, QLabel, QPushButton, QComboBox, QDoubleSpinBox,
    QTableWidget, QTableWidgetItem, QHeaderView, QAbstractItemView,
)
from Qt.QtCore import Qt

from .utils import make_guide_button, busy_cursor, show_error
from . import cellbio, glyco_disulfide


class GlycoDisulfide(ToolInstance):

    SESSION_ENDURING = False
    SESSION_SAVE = True

    def __init__(self, session, tool_name):
        super().__init__(session, tool_name)
        self.display_name = "Glyco and Disulfide"
        self.tool_window = MainToolWindow(self)
        self._rows = []        # per table row: (structure, [residues to select])
        self._build_ui()
        self.tool_window.manage('side')

    def _build_ui(self):
        layout = QVBoxLayout()
        layout.setAlignment(Qt.AlignTop)
        layout.addWidget(make_guide_button("5-cell-biology"))
        description = QLabel("N-X-S/T glycosylation sequons and disulfide-bond candidates. Candidates only - "
                             "see the guide for what each result does and does not mean.")
        description.setWordWrap(True)
        layout.addWidget(description)

        layout.addWidget(QLabel("Model"))
        self.model_selector = QComboBox()
        layout.addWidget(self.model_selector)
        refresh_button = QPushButton("↻ Refresh model list")
        refresh_button.clicked.connect(self._refresh_models)
        layout.addWidget(refresh_button)

        row = QHBoxLayout()
        row.addWidget(QLabel("SASA (Å²) >"))
        self.sasa_spin = QDoubleSpinBox()
        self.sasa_spin.setRange(0.0, 1000.0)
        self.sasa_spin.setValue(5.0)
        self.sasa_spin.setToolTip("A sequon counts as surface-exposed above this Asn side-chain area.")
        row.addWidget(self.sasa_spin)
        row.addWidget(QLabel("S-S max (Å)"))
        self.dist_spin = QDoubleSpinBox()
        self.dist_spin.setRange(1.5, 4.0)
        self.dist_spin.setSingleStep(0.1)
        self.dist_spin.setValue(glyco_disulfide.DEFAULT_SS_MAX_DIST)
        self.dist_spin.setToolTip("Real S-S bonds are about 2.0-2.1 Å; 2.5 is a generous candidate cutoff.")
        row.addWidget(self.dist_spin)
        layout.addLayout(row)

        buttons = QHBoxLayout()
        self.glyco_button = QPushButton("Find glycosylation sequons")
        self.glyco_button.clicked.connect(self._run_glyco)
        buttons.addWidget(self.glyco_button)
        self.ss_button = QPushButton("Find disulfides")
        self.ss_button.clicked.connect(self._run_disulfides)
        buttons.addWidget(self.ss_button)
        layout.addLayout(buttons)

        self.table = QTableWidget(0, 0)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.itemSelectionChanged.connect(self._select_in_chimerax)
        layout.addWidget(self.table, 1)

        self.summary = QLabel("")
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)

        self.tool_window.ui_area.setLayout(layout)
        self._refresh_models()

    def _refresh_models(self):
        self.model_selector.clear()
        for model in self.session.models.list(type=AtomicStructure):
            self.model_selector.addItem(f"#{model.id_string}  {model.name}", model.id_string)

    def _selected_structure(self):
        model_id = self.model_selector.currentData()
        for model in self.session.models.list(type=AtomicStructure):
            if model.id_string == model_id:
                return model
        return None

    def _fill_table(self, headers, rows):
        self.table.clear()
        self.table.setColumnCount(len(headers))
        self.table.setHorizontalHeaderLabels(headers)
        self.table.setRowCount(len(rows))
        self._rows = []
        for r, (cells, structure, residues) in enumerate(rows):
            for c, text in enumerate(cells):
                self.table.setItem(r, c, QTableWidgetItem(str(text)))
            self._rows.append((structure, residues))

    def _run_glyco(self):
        structure = self._selected_structure()
        if structure is None:
            show_error(self.tool_window.ui_area, "ChopChopMF", "Open a model first, then refresh the list.")
            return
        with busy_cursor(self.glyco_button):
            run(self.session, f"measure sasa {structure.atomspec}", log=False)   # sets atom.area, else every SASA is 0
            rows, exposed = [], 0
            for chain in structure.chains:
                sequence, residues = cellbio.sequence_and_residues(chain)
                for hit in glyco_disulfide.scan_n_glycosylation_sites(sequence, residues, self.sasa_spin.value()):
                    r = hit["residue"]
                    exposed += hit["exposed"]
                    plddt = f"{hit['plddt']:.1f}" if hit["plddt"] is not None else ""
                    rows.append(([r.chain_id, f"{r.name}{r.number}", hit["sequon"],
                                  "exposed" if hit["exposed"] else "buried", f"{hit['sasa']:.1f}", plddt],
                                 structure, [r]))
            self._fill_table(["Chain", "Residue", "Sequon", "Surface", "SASA", "pLDDT"], rows)
            self.summary.setText(f"{len(rows)} N-X-S/T sequon(s), {exposed} surface-exposed. "
                                 f"A sequon is only a candidate site ({glyco_disulfide.SEQUON_CITATION}).")

    def _run_disulfides(self):
        structure = self._selected_structure()
        if structure is None:
            show_error(self.tool_window.ui_area, "ChopChopMF", "Open a model first, then refresh the list.")
            return
        with busy_cursor(self.ss_button):
            hits = glyco_disulfide.find_disulfides(structure.residues, self.dist_spin.value())
            rows = []
            for h in hits:
                r1, r2 = h["residue1"], h["residue2"]
                rows.append(([f"{r1.chain_id} {r1.name}{r1.number}", f"{r2.chain_id} {r2.name}{r2.number}",
                              f"{h['distance']:.2f}", "bond in file" if h["bonded"] else "geometry only"],
                             structure, [r1, r2]))
            self._fill_table(["Cys 1", "Cys 2", "SG-SG (Å)", "Evidence"], rows)
            bonded = sum(h["bonded"] for h in hits)
            self.summary.setText(f"{len(hits)} candidate(s) within {self.dist_spin.value():.1f} Å, {bonded} with a bond "
                                 f"in the file. The cutoff is a heuristic; lower it to be strict.")

    def _select_in_chimerax(self):
        items = self.table.selectionModel().selectedRows()
        if not items:
            return
        structure, residues = self._rows[items[0].row()]
        spec = " ".join(f"{structure.atomspec}{r.atomspec}" for r in residues)
        run(self.session, f"select {spec}")
        run(self.session, f"show {spec} atoms")
        run(self.session, f"view {spec}")
