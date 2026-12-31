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
chopget_missense.py
A ChimeraX tool to fetch AlphaMissense data, process TSV files, and generate a defattr file for coloring.

Features:
- Automatic download and extraction of hotspot data for a given UniProt ID.
- Automatic chain length detection from the downloaded PDB file.
- Option to upload a custom TSV file; if chosen, a user can pick which currently open ChimeraX model (PDB) to use for chain-length determination via a dropdown.
- A "Refresh model list" button allows updating the model list if new models are opened in ChimeraX.
"""

from chimerax.core.tools import ToolInstance
from chimerax.core.commands import run
from pathlib import Path
from chimerax.ui import MainToolWindow
from Qt.QtWidgets import (
    QVBoxLayout, QLabel, QLineEdit, QPushButton, QWidget, QHBoxLayout, QRadioButton,
    QFileDialog, QFrame, QComboBox, QTabWidget
)
from Qt.QtCore import Qt
import webbrowser
import requests
import zipfile
import pandas as pd

from .utils import make_scrollable, make_guide_button, busy_cursor, show_error, safe_extractall, get_settings, color_residues

REQUEST_TIMEOUT = 20  # seconds


class ChopChopGetMissense(ToolInstance):

    SESSION_ENDURING = False
    SESSION_SAVE = True
    help = "help:user/tools/chopchop_get_missense.html"

    def __init__(self, session, tool_name):
        super().__init__(session, tool_name)
        self.display_name = "AlphaMissense"
        self.tool_window = MainToolWindow(self)
        self._build_ui()
        self.tool_window.manage('side')

    def _build_ui(self):
        tabs = QTabWidget()

        # First tab: Main functionality
        main_tab = QWidget()
        main_layout = QVBoxLayout()
        main_layout.setAlignment(Qt.AlignTop)
        main_layout.addWidget(make_guide_button("2-fetch-pdb"))

        # UniProt ID
        self.uniprot_input = QLineEdit()
        main_layout.addWidget(QLabel("Enter UniProt ID of Human Protein:"))
        main_layout.addWidget(self.uniprot_input)

        # Download folder path
        self.download_path_input = QLineEdit()
        self.download_path_input.setText(get_settings(self.session).download_dir)
        main_layout.addWidget(QLabel("Enter download folder path for fetched Files and Attribute file for Scoring Scheme:"))
        main_layout.addWidget(self.download_path_input)

        # Option to upload custom TSV
        self.use_uploaded_tsv_checkbox = QRadioButton("Use uploaded AlphaMissense TSV file")
        self.use_uploaded_tsv_checkbox.setChecked(False)
        main_layout.addWidget(self.use_uploaded_tsv_checkbox)

        # TSV file path
        self.file_path_input = QLineEdit()
        self.file_path_input.setPlaceholderText("Choose a TSV file")
        self.file_path_input.setDisabled(True)
        main_layout.addWidget(QLabel("Upload AlphaMissense TSV file:"))
        main_layout.addWidget(self.file_path_input)

        browse_button = QPushButton("Browse")
        browse_button.clicked.connect(self.browse_file)
        browse_button.setDisabled(True)
        main_layout.addWidget(browse_button)

        # Model selector for chain length
        self.model_selector = QComboBox()
        self.model_selector.setDisabled(True)
        main_layout.addWidget(QLabel("For uploaded TSV: Select open PDB model for chain length:"))
        main_layout.addWidget(self.model_selector)

        # Refresh button for model list
        refresh_button = QPushButton("↻ Refresh model list")
        refresh_button.clicked.connect(self._refresh_model_list)
        refresh_button.setDisabled(True)
        main_layout.addWidget(refresh_button)

        # Toggle function for enabling/disabling relevant widgets
        def toggle_inputs():
            state = self.use_uploaded_tsv_checkbox.isChecked()
            self.file_path_input.setDisabled(not state)
            browse_button.setDisabled(not state)
            self.model_selector.setDisabled(not state)
            refresh_button.setDisabled(not state)

        self.use_uploaded_tsv_checkbox.toggled.connect(toggle_inputs)

        # Execute button
        self.execute_button = QPushButton("ChopChop Missense PDB")
        self.execute_button.clicked.connect(self.run_script)
        main_layout.addWidget(self.execute_button)

        # Color bar legend
        main_layout.addWidget(QLabel("Scoring Scheme:"))
        color_bar = QVBoxLayout()
        colors = [
            ("1: Benign                  AlphaMissense Score: >0.34", "navy"),
            ("2: Ambiguous           AlphaMissense Score: 0.34-0.564", "cornflowerblue"),
            ("3: Pathogenic low     AlphaMissense Score: 0.564-0.78", "red"),
            ("4: Pathogenic high    AlphaMissense Score: 0.78-1.0", "darkred"),
            ("5: No score", "white")
        ]
        for label, color in colors:
            row = QHBoxLayout()
            box = QFrame()
            box.setFixedSize(20, 20)
            box.setStyleSheet(f"background-color: {color}; border: 1px solid black;")
            row.addWidget(box)
            row.addWidget(QLabel(label))
            color_bar.addLayout(row)
        main_layout.addLayout(color_bar)

        main_tab.setLayout(main_layout)

        # Second tab: References
        ref_tab = QWidget()
        ref_layout = QVBoxLayout()
        ref_layout.setContentsMargins(0, 0, 0, 0)
        ref_layout.setSpacing(5)
        ref_layout.setAlignment(Qt.AlignTop)
        ref_layout.addWidget(make_guide_button("2-fetch-pdb"))

        ref_layout.addWidget(QLabel("AlphaMissense PDB and Scores are fetched from"))
        hegelab_button = QPushButton("Hegelab AlphaMissense")
        hegelab_button.clicked.connect(lambda: webbrowser.open("https://alphamissense.hegelab.org/hotspot"))
        ref_layout.addWidget(hegelab_button)

        ref_layout.addWidget(QLabel("Reference Google DeepMind's AlphaMissense"))
        alphamissense_button = QPushButton("AlphaMissense Paper")
        alphamissense_button.clicked.connect(lambda: webbrowser.open("https://www.science.org/doi/10.1126/science.adg7492"))
        ref_layout.addWidget(alphamissense_button)

        ref_tab.setLayout(ref_layout)

        # Add tabs (each wrapped in a scroll area so tall content can be scrolled)
        tabs.addTab(make_scrollable(main_tab), "Analysis")
        tabs.addTab(make_scrollable(ref_tab), "References")

        container = QWidget()
        container_layout = QVBoxLayout()
        container_layout.addWidget(tabs)
        container.setLayout(container_layout)
        self.tool_window.ui_area.setLayout(container_layout)
    

    def browse_file(self):
        file_path, _ = QFileDialog.getOpenFileName(None, "Select AlphaMissense TSV File", str(Path.home()), "TSV Files (*.tsv)")
        if file_path:
            self.file_path_input.setText(file_path)

    def _refresh_model_list(self):
        """Refresh the dropdown to list currently open models in ChimeraX."""
        self.model_selector.clear()
        # List all open models that contain atomic data
        for model in self.session.models.list():
            if getattr(model, "atoms", None):
                label = f"Model {model.id} - {model.name}"
                # Store the actual model object in the QComboBox item
                self.model_selector.addItem(label, model)

    def run_script(self):
        with busy_cursor(self.execute_button):
            self._do_run_script()

    def _do_run_script(self):
        download_dir = Path(self.download_path_input.text().strip())
        get_settings(self.session).download_dir = str(download_dir)

        if not download_dir.exists():
            try:
                download_dir.mkdir(parents=True, exist_ok=True)
            except Exception as e:
                self.session.logger.warning(f"Failed to create directory {download_dir}: {e}")
                return

        if self.use_uploaded_tsv_checkbox.isChecked():
            # Own table: color the selected open model, nothing to download.
            tsv_file = Path(self.file_path_input.text().strip())
            if not tsv_file.is_file():
                self._fail("Provided TSV file does not exist.")
                return
            index = self.model_selector.currentIndex()
            model = self.model_selector.itemData(index) if index >= 0 else None
            if model is None:
                self._fail("No open model selected.")
                return
            self.color_models([model], tsv_file, download_dir / f"{tsv_file.stem}_AM_score.defattr")
            return

        uniprot_id = self.uniprot_input.text().strip()
        if not uniprot_id:
            self._fail("Please provide a UniProt ID.")
            return
        from .safe_input import is_uniprot_accession
        if not is_uniprot_accession(uniprot_id):
            self._fail(f"'{uniprot_id}' is not a valid UniProt accession (for example P00533).")
            return

        self.session.logger.info(f"Starting download for UniProt ID: {uniprot_id}")
        zip_file_path, extracted_folder = self.download_hotspot_file(uniprot_id, download_dir)
        if not (zip_file_path and extracted_folder):
            self._fail(f"Failed to download AlphaMissense hotspot data for UniProt ID '{uniprot_id}'.")
            return
        tsv_file = next(extracted_folder.glob("*.tsv"), None)
        pdb_files = list(extracted_folder.glob("*.pdb"))
        if not tsv_file or not pdb_files:
            self._fail("The downloaded data has no TSV or no PDB file.")
            return

        # Color only the models opened here, not others that are already open.
        models = []
        for pdb_file in pdb_files:
            models.extend(run(self.session, f'open "{pdb_file}"'))
        self.color_models(models, tsv_file, extracted_folder / "AM_score.defattr")

    def _fail(self, message):
        self.session.logger.warning(message)
        show_error(self.tool_window.ui_area, "ChopChopMF", message)

    def color_models(self, models, tsv_file, defattr_file):
        """Color the protein residues of `models` by the table's score at their residue number."""
        try:
            df = pd.read_csv(tsv_file, sep="\t", engine="python")
            position_col = next((c for c in df.columns if "position" in c.lower()), None)
            # The hotspot table also has "mean AM score" (another value): the full column name wins.
            score_col = "mean AM score from all" if "mean AM score from all" in df.columns else next(
                (c for c in df.columns if "mean" in c.lower() and "am score" in c.lower()), None)
            if not position_col or not score_col:
                raise ValueError("Required columns not found in the TSV file.")
            codes = {int(p): self.score_code(float(s)) for p, s in zip(df[position_col], df[score_col])}
            colors = {r: codes.get(r.number, 5) for m in models for r in m.residues
                      if r.polymer_type == r.PT_AMINO}
            color_residues(self.session, "AM_score", colors,
                           "1,navy:2,cornflowerblue:3,red:4,darkred:5,white", defattr_file)
            self.session.logger.info(f"Colored {len(colors)} residues by AlphaMissense score.")
        except Exception as e:
            self._fail(f"AlphaMissense coloring failed: {e}")

    @staticmethod
    def score_code(score):
        """1 benign, 2 ambiguous, 3 pathogenic low, 4 pathogenic high, 5 no score."""
        if not 0 <= score <= 1:
            return 5
        return 1 if score < 0.34 else 2 if score < 0.564 else 3 if score < 0.78 else 4

    def download_hotspot_file(self, uniprot_id, download_dir):
        base_url = "https://alphamissense.hegelab.org/download_hot"
        download_url = f"{base_url}?uniprot_id={uniprot_id}"
        zip_file_path = download_dir / f"{uniprot_id}_hotspots.zip"
        extracted_folder = download_dir / f"{uniprot_id}_hotspots"

        try:
            self.session.logger.info(f"Downloading hotspot dataset from {download_url}...")
            response = requests.get(download_url, timeout=REQUEST_TIMEOUT)
            response.raise_for_status()
            with open(zip_file_path, "wb") as f:
                f.write(response.content)
            self.session.logger.info(f"Downloaded to {zip_file_path}")

            with zipfile.ZipFile(zip_file_path, 'r') as zip_ref:
                safe_extractall(zip_ref, extracted_folder)
            self.session.logger.info(f"Extracted to {extracted_folder}")
            return zip_file_path, extracted_folder
        except Exception as e:
            self.session.logger.warning(f"Failed during processing: {e}")
            return None, None
