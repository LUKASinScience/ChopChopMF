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
MissenseAlignment.py
A ChimeraX tool for fetching AlphaMissense data (via a UniProt ID), aligning sequences,
and coloring structures based on the alignment. The tool uses the AlphaMissense scores
from the human protein (from the TSV file) and maps them onto the selected model chain.
Only residues that perfectly match the human sequence (i.e. the same residue letter)
receive their corresponding score; all other residues (mismatches or gaps) are assigned
the default "no score" color (yellow).
User Interface:
 - A dropdown to select "modelID:chainID" for alignment.
 - A QLineEdit for entering the human protein UniProt ID.
 - A button labeled "ChopChop Missense" to run the process.
"""

from chimerax.core.tools import ToolInstance
from chimerax.core.commands import run
from pathlib import Path
from chimerax.ui import MainToolWindow
from Qt.QtWidgets import (
    QVBoxLayout, QHBoxLayout, QLabel, QLineEdit, QPushButton, QComboBox, QWidget, QFrame
)
from Qt.QtCore import Qt
import requests
import pandas as pd
import zipfile

from .utils import make_scrollable, make_guide_button, busy_cursor, show_error, safe_extractall, get_settings, align_pair, residue_columns, color_residues

REQUEST_TIMEOUT = 20  # seconds

class ChopChopMissense(ToolInstance):
    """
    A ChimeraX tool for fetching AlphaMissense data, aligning sequences, and coloring structures.
    The alignment remaps scores from the human protein (from the TSV) onto the chosen model chain.
    Only residues that perfectly match the human sequence get their score; all other residues receive
    the default "no score" color (yellow).
    """
    SESSION_ENDURING = False
    SESSION_SAVE = True

    def __init__(self, session, tool_name):
        super().__init__(session, tool_name)
        self.display_name = "Missense"
        self.tool_window = MainToolWindow(self)
        self._build_ui()
        self.tool_window.manage('side')

    def _build_ui(self):
        # Collect open models and chains using the initial method.
        all_models, all_chains = self._select_models_and_chains(self.session)

        layout = QVBoxLayout()
        layout.setAlignment(Qt.AlignTop)
        layout.addWidget(make_guide_button("1-alignment"))

        # Dropdown for selecting "modelID:chainID"
        self.combobox = QComboBox()
        for chain in all_chains:
            self.combobox.addItem(chain)
        layout.addWidget(QLabel("Choose model ID and chain ID for alignment of the non Human Protein"))
        layout.addWidget(self.combobox)
        
        # Refresh button for model list
        refresh_button = QPushButton("↻ Refresh model list")
        refresh_button.clicked.connect(self._refresh_model_list)
        layout.addWidget(refresh_button)

        # Input for the human protein UniProt ID
        self.uniprot_input = QLineEdit()
        layout.addWidget(QLabel("Enter Human Protein UniProt ID to fetch AlphaMissense data"))
        layout.addWidget(self.uniprot_input)

        # Button to execute the process
        self.execute_button = QPushButton("ChopChop Missense Alignment")
        layout.addWidget(self.execute_button)
        self.execute_button.clicked.connect(self.fetch_align_and_color)
        
        # Color bar legend
        layout.addWidget(QLabel("Scoring Scheme:"))
        color_bar = QVBoxLayout()

        colors = [
            ("1: Benign                     AlphaMissense Score: >0.34", "navy"),
            ("2: Ambiguous             AlphaMissense Score: 0.34-0.564", "cornflowerblue"),
            ("3: Pathogenic low      AlphaMissense Score: 0.564-0.78", "red"),
            ("4: Pathogenic high    AlphaMissense Score: 0.78-1.0", "darkred"),
            ("5: No score               no Alignment to Human Protein", "yellow")
        ]

        for label_text, color in colors:
            color_item = QHBoxLayout()
            color_box = QFrame()
            color_box.setFixedSize(20, 20)
            color_box.setStyleSheet(f"background-color: {color}; border: 1px solid black;")
            color_label = QLabel(label_text)
            color_item.addWidget(color_box)
            color_item.addWidget(color_label)
            color_bar.addLayout(color_item)

        layout.addLayout(color_bar)

        container = QWidget()
        container.setLayout(layout)

        outer_layout = QVBoxLayout()
        outer_layout.setContentsMargins(0, 0, 0, 0)
        outer_layout.addWidget(make_scrollable(container))
        self.tool_window.ui_area.setLayout(outer_layout)

    def _select_models_and_chains(self, session):
        """
        Collects all open models and their chains.
        Returns two lists:
          - List of model id strings.
          - List of "modelID:chainID" strings.
        """
        self.session.logger.info("Collecting open models and chains.")
        all_models = []
        all_chains = []

        for model in session.models:
            model_id_str = model.id_string
            all_models.append(model_id_str)
            if hasattr(model, 'chains'):
                for chain in model.chains:
                    chain_id = chain.chain_id
                    all_chains.append(f"{model_id_str}:{chain_id}")
        self.session.logger.info(f"Found models: {all_models}, chains: {all_chains}")
        return all_models, all_chains

    def _refresh_model_list(self):
        """Refresh the dropdown to list currently open models in ChimeraX."""
        self.populate_combobox()

    def populate_combobox(self):
        """Fetch available models and chains and populate the dropdown."""
        all_models, all_chains = self.get_models_and_chains(self.session)
        self.combobox.clear()
        for chain in all_chains:
            self.combobox.addItem(chain)

    def get_models_and_chains(self, session):
        """Retrieve all available models and chains using the same simple format."""
        all_models = []
        all_chains = []
        for model in session.models.list():
            if hasattr(model, "residues"):
                all_models.append(model.id_string)
                for chain_id in set(res.chain_id for res in model.residues):
                    # Use the simple format: "modelID:chainID"
                    all_chains.append(f"{model.id_string}:{chain_id}")
        return all_models, all_chains

    def fetch_align_and_color(self):
        with busy_cursor(self.execute_button):
            self._do_fetch_align_and_color()

    def _do_fetch_align_and_color(self):
        """
        Main workflow:
         1. Retrieve the selected model/chain and human UniProt ID.
         2. Download the AlphaMissense hotspot data and read the human sequence from the TSV.
         3. Align chain and human sequence with MUSCLE.
         4. Color the residues of the selected chain only.
        """
        self.session.logger.info("Starting fetch, align, and color process.")
        selected_chain = self.combobox.currentText()
        uniprot_id = self.uniprot_input.text().strip()

        if not selected_chain or not uniprot_id:
            message = "Please provide both a model/chain and a UniProt ID."
            self.session.logger.warning(message)
            show_error(self.tool_window.ui_area, "ChopChopMF", message)
            return
        from .safe_input import is_uniprot_accession
        if not is_uniprot_accession(uniprot_id):
            message = f"'{uniprot_id}' is not a valid UniProt accession (for example P00533)."
            self.session.logger.warning(message)
            show_error(self.tool_window.ui_area, "ChopChopMF", message)
            return

        try:
            model_id, chain_id = selected_chain.split(":")
        except ValueError:
            self.session.logger.warning("Invalid chain selection format. Please re-check.")
            return

        self.session.logger.info(f"Selected model: {model_id}, chain: {chain_id}")

        # 1. The selected chain and its sequence
        chain = next((c for m in self.session.models.list() if m.id_string == model_id
                      for c in getattr(m, "chains", []) if c.chain_id == chain_id), None)
        if chain is None:
            message = "Failed to get chain sequence. Refresh the model list and select a protein chain."
            self.session.logger.warning(message)
            show_error(self.tool_window.ui_area, "ChopChopMF", message)
            return

        # 2. Download hotspot data and extract human protein sequence from TSV
        # Uses the same shared, user-changeable download folder as every other
        # ChopChopMF tool (Sequence/AlphaMissense's own "Download folder" field
        # changes this too) - previously hardcoded to ~/Downloads regardless.
        download_dir = Path(get_settings(self.session).download_dir)
        zip_file_path, extracted_folder = self.download_hotspot_file(uniprot_id, download_dir)
        if not extracted_folder:
            message = "Failed to download and extract AlphaMissense data."
            self.session.logger.warning(message)
            show_error(self.tool_window.ui_area, "ChopChopMF", message)
            return

        tsv_file = extracted_folder / f"AlphaMissense-Hotspot-{uniprot_id}.tsv"
        human_sequence = self.extract_tsv_sequence_as_string(tsv_file)
        if not human_sequence:
            self.session.logger.warning("Failed to extract sequence from AlphaMissense TSV.")
            return

        # 3. Align, then 4. color only the selected chain
        self.color_model(chain, human_sequence, tsv_file, extracted_folder)

    def download_hotspot_file(self, uniprot_id, download_dir):
        """
        Downloads the AlphaMissense hotspot dataset (ZIP file) for the given UniProt ID,
        extracts it, and returns the ZIP file path and the extraction folder.
        """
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

    def extract_tsv_sequence_as_string(self, tsv_file):
        """
        Extracts the complete amino acid sequence from the TSV file.
        Checks for the column 'a.a' or 'a.a.'.
        """
        self.session.logger.info(f"Extracting sequence from AlphaMissense TSV file: {tsv_file}.")
        try:
            df = pd.read_csv(tsv_file, sep="\t", engine="python")
            possible_cols = ["a.a", "a.a."]
            sequence_column = None
            for col in possible_cols:
                if col in df.columns:
                    sequence_column = col
                    break
            if not sequence_column:
                raise ValueError("Could not find 'a.a' or 'a.a.' column in the TSV file.")
            sequence = "".join(df[sequence_column].dropna().astype(str))
            sequence = sequence.replace("-", "").strip()
            return sequence

        except Exception as e:
            self.session.logger.warning(f"Error extracting sequence from TSV: {e}")
            return None

    def color_model(self, chain, human_sequence, tsv_file, extracted_folder):
        """
        Aligns the chain to the human sequence and gives every chain residue its color code.
        Only identical residues get the human score; mismatches and gaps are "no score" (yellow, 5).
        Human residue 1 is row 1 of the TSV.
        """
        try:
            scores = pd.read_csv(tsv_file, sep="\t", engine="python")["mean AM score from all"].tolist()
            _alignment, model_aln, human_aln = align_pair(self.session, chain.characters, human_sequence)
            codes = {}
            human_index = 0
            for residue, m, h in zip(residue_columns(chain, model_aln), model_aln, human_aln):
                if residue is not None:
                    code = 5
                    if m == h and human_index < len(scores):
                        score = scores[human_index]
                        code = 4 if score > 0.78 else 3 if score > 0.564 else 2 if score > 0.34 else 1
                    codes[residue] = code
                if h not in "-.":
                    human_index += 1
            color_residues(self.session, "MissenseScores", codes,
                           "1,navy:2,cornflowerblue:3,firebrick:4,darkred:5,yellow",
                           extracted_folder / "MissenseScores.defattr")
            self.session.logger.info(f"Colored {len(codes)} residues of chain {chain.chain_id}.")
        except Exception as e:
            self.session.logger.warning(f"Error during coloring: {e}")
            show_error(self.tool_window.ui_area, "ChopChopMF", f"AlphaMissense coloring failed: {e}")
