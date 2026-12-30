# vim: set expandtab shiftwidth=4 softtabstop=4:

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

from chimerax.core.tools import ToolInstance
from chimerax.core.commands import run
from pathlib import Path
from chimerax.ui import MainToolWindow
from Qt.QtWidgets import (
    QLineEdit, QComboBox, QWidget, QVBoxLayout, QLabel,
    QPushButton, QHBoxLayout, QFileDialog, QFrame
)
from Qt.QtGui import QAction
from Qt.QtCore import Qt
import csv
import os
import re
import requests
import shutil

from .utils import make_scrollable, make_guide_button, busy_cursor, show_error, get_settings, align_pair, residue_columns, color_residues

REQUEST_TIMEOUT = 20  # seconds
ALLOWED_SEQUENCE_CHARS = re.compile(r'^[A-Za-z0-9]*$')


class ChopChopMFalignment(ToolInstance):
    SESSION_ENDURING = False
    SESSION_SAVE = True
    help = "help:user/tools/tutorial.html"

    def __init__(self, session, tool_name):
        super().__init__(session, tool_name)
        self.display_name = "Sequence"
        self.tool_window = MainToolWindow(self)
        self.tool_window.fill_context_menu = self.fill_context_menu
        self._build_ui()

    def _build_ui(self):
        all_models, all_chains, all_modl_index, all_chains_with_index = self.select_models_and_chains(self.session)

        layout = QVBoxLayout()
        layout.setAlignment(Qt.AlignTop)
        layout.addWidget(make_guide_button("1-alignment"))
        self.combobox = QComboBox()
        for x in all_chains:
            model_id, chain_id = x.split(":")
            self.combobox.addItem(f"Model {model_id}, Chain {chain_id}", (model_id, chain_id))

        layout.addWidget(QLabel("Choose model ID and chain ID for alignment"))
        layout.addWidget(self.combobox)

        refresh_button = QPushButton("↻ Refresh model list")
        refresh_button.clicked.connect(self._refresh_model_list)
        layout.addWidget(refresh_button)

        self.text1 = QLineEdit()
        layout.addWidget(QLabel("Enter an amino acid sequence or UniProt ID to be aligned to your model"))
        layout.addWidget(self.text1)

        self.align_button = QPushButton("ChopChop SequenceAlignment")
        layout.addWidget(self.align_button)

        self.download_path_input = QLineEdit()
        self.download_path_input.setText(get_settings(self.session).download_dir)
        layout.addWidget(QLabel("Enter download folder path:"))
        layout.addWidget(self.download_path_input)

        browse_button = QPushButton("Browse")
        browse_button.clicked.connect(self.browse_folder)
        layout.addWidget(browse_button)

        button2 = QPushButton("Download")
        layout.addWidget(button2)

        self.align_button.clicked.connect(self.align)
        button2.clicked.connect(self.save)

        layout.addWidget(QLabel("Scoring Scheme:"))
        color_bar = QVBoxLayout()
        colors = [
            ("conserved", "teal"),
            ("semi-conserved", "palegoldenrod"),
            ("not conserved", "lightsalmon"),
            ("gap", "dimgrey"),
        ]
        for label, color in colors:
            color_item = QHBoxLayout()
            color_box = QFrame()
            color_box.setFixedSize(20, 20)
            color_box.setStyleSheet(f"background-color: {color}; border: 1px solid black;")
            color_label = QLabel(label)
            color_item.addWidget(color_box)
            color_item.addWidget(color_label)
            color_bar.addLayout(color_item)
        layout.addLayout(color_bar)

        layout.addWidget(QLabel("Customize Colors after running ChopChop SequenceAlignment if needed:"))
        self.color_inputs = {}
        color_entries = [
            ("1 (Conserved):", "teal"),
            ("2 (Semi-Conserved):", "palegoldenrod"),
            ("3 (Not Conserved):", "lightsalmon"),
            ("4 (Gap):", "dimgrey"),
        ]
        for label, default_color in color_entries:
            entry_layout = QHBoxLayout()
            color_label = QLabel(label)
            color_input = QLineEdit(default_color)
            entry_layout.addWidget(color_label)
            entry_layout.addWidget(color_input)
            layout.addLayout(entry_layout)
            self.color_inputs[label.split(" ")[0]] = color_input

        apply_color_button = QPushButton("Apply New Color Scheme")
        apply_color_button.clicked.connect(self.apply_custom_colors)
        layout.addWidget(apply_color_button)

        container = QWidget()
        container.setLayout(layout)

        outer_layout = QVBoxLayout()
        outer_layout.setContentsMargins(0, 0, 0, 0)
        outer_layout.addWidget(make_scrollable(container))
        self.tool_window.ui_area.setLayout(outer_layout)
        self.tool_window.manage('side')

    def apply_custom_colors(self):
        palette = []
        for key, input_field in self.color_inputs.items():
            color = input_field.text().strip()
            palette.append(f"{key},{color}")
        color_command = "color byattribute MUSCLEalignment palette " + ":".join(palette)
        try:
            run(self.session, color_command)
            self.session.logger.info(f"Custom color scheme applied: {color_command}")
        except Exception as e:
            self.session.logger.warning(f"Error applying custom color scheme: {e}")

    def browse_folder(self):
        folder_path = QFileDialog.getExistingDirectory(self.tool_window.ui_area, "Select Download Folder")
        if folder_path:
            self.download_path_input.setText(folder_path)
            get_settings(self.session).download_dir = folder_path

    def _refresh_model_list(self):
        self.session.logger.info("Refreshing model list...")
        self.populate_combobox()
        self.session.logger.info("Model list refreshed.")

    def populate_combobox(self):
        all_models, all_chains, all_modl_index, all_chains_with_index = self.select_models_and_chains(self.session)
        self.combobox.clear()
        for x in all_chains:
            model_id, chain_id = x.split(":")
            self.combobox.addItem(f"Model {model_id}, Chain {chain_id}", (model_id, chain_id))

    def is_semi_conserved(self, residue1, residue2):
        # Define the criteria for semi-conserved residues based on similarity of amino acid properties
        property_similarities = {
            'G': ['G'],
            'P': ['P'],
            'A': ['A'],
            'S': ['S'],
            'T': ['T'],
            'V': ['V', 'I'],
            'L': ['L', 'I', 'V'],
            'I': ['I', 'L', 'V'],
            'M': ['M'],
            'F': ['F', 'Y', 'W'],
            'Y': ['Y', 'F', 'W'],
            'W': ['W', 'F', 'Y'],
            'H': ['H', 'N', 'Q'],
            'N': ['N', 'H', 'Q'],
            'Q': ['Q', 'H', 'N'],
            'R': ['R', 'K'],
            'K': ['K', 'R'],
            'D': ['D', 'E'],
            'E': ['E', 'D'],
            'C': ['C'],
        }
        return residue1.upper() in property_similarities.get(residue2.upper(), [])

    def align(self):
        with busy_cursor(self.align_button):
            self._do_align()

    def _do_align(self):
        # --- Create output directory ---
        mypath = Path().home()
        output_dir = f"{mypath}/ChopChop_output"
        if not os.path.exists(output_dir):
            os.mkdir(output_dir)

        # --- Get input model and chain IDs from combobox ---
        selection = self.combobox.currentData()
        if not selection:
            self.session.logger.warning("Could not determine model/chain from combobox selection.")
            show_error(self.tool_window.ui_area, "ChopChopMF",
                       "Could not determine model/chain from the combobox selection.")
            return
        model, chain = selection

        chain_obj = next((c for m in self.session.models.list() if m.id_string == model
                          for c in getattr(m, "chains", []) if c.chain_id == chain), None)
        if chain_obj is None:
            message = "The selected chain is no longer open. Refresh the model list."
            self.session.logger.warning(message)
            show_error(self.tool_window.ui_area, "ChopChopMF", message)
            return
        sequence1 = chain_obj.characters

        # --- Format FASTA sequence from input text box ---
        sequence2 = str(self.text1.text()).strip().replace(" ", "").replace("\n", "")

        if not ALLOWED_SEQUENCE_CHARS.match(sequence2):
            message = "The sequence/UniProt ID field may only contain letters and digits."
            self.session.logger.warning(message)
            show_error(self.tool_window.ui_area, "ChopChopMF", message)
            return

        # --- Get FASTA from UniProt ID if input contains digits ---
        if any(char.isdigit() for char in sequence2):
            url = f"https://www.uniprot.org/uniprot/{sequence2}.fasta"
            try:
                response = requests.get(url, timeout=REQUEST_TIMEOUT)
            except requests.exceptions.RequestException as e:
                message = f"Failed to reach UniProt: {e}"
                self.session.logger.warning(message)
                show_error(self.tool_window.ui_area, "ChopChopMF", message)
                return
            if response.status_code == 200:
                fasta_file_path = os.path.join(output_dir, f"{sequence2}.fasta")
                with open(fasta_file_path, "w") as fasta_file:
                    fasta_file.write(response.text)
                self.session.logger.info(f"FASTA file for {sequence2} downloaded successfully.")
            else:
                message = f"Failed to download FASTA file for UniProt ID: {sequence2}"
                self.session.logger.warning(message)
                show_error(self.tool_window.ui_area, "ChopChopMF", message)
                return

            with open(fasta_file_path, "r", encoding="utf-8-sig") as file:
                lines = file.readlines()
            header = True
            sequence2 = ""
            for line in lines:
                if header:
                    header = False
                    continue
                sequence2 += line.strip()
            sequence2 = sequence2.replace(" ", "").replace("\n", "")

        # --- Perform sequence alignment ---
        protein_name1 = "proteinA"
        protein_name2 = "proteinB"
        aligned, sequence1_alignment, sequence2_alignment = align_pair(self.session, sequence1, sequence2)
        run(self.session, f'save "{output_dir}/chopchop_alignment.fasta" format fasta alignment {aligned.ident}')
        self.session.logger.info(f"Sequence 1 Alignment: {sequence1_alignment}")
        self.session.logger.info(f"Sequence 2 Alignment: {sequence2_alignment}")
        alignment = [[r1, r2] for r1, r2 in zip(sequence1_alignment, sequence2_alignment)]

        # --- Define scoring ---
        conserved_score = 1
        semi_conserved_score = 2
        non_conserved_score = 3
        gap_score = 4

        # --- Calculate alignment scores ---
        scores = []
        for residue1, residue2 in alignment:
            if residue1 == residue2:
                score = conserved_score
            elif residue1 != '-' and residue2 != '-':
                if self.is_semi_conserved(residue1, residue2):
                    score = semi_conserved_score
                else:
                    score = non_conserved_score
            elif residue1 == '-' or residue2 == '-':
                score = gap_score
            else:
                score = non_conserved_score
            scores.append(score)

        # --- Write alignment results to TSV ---
        output_file = f"{output_dir}/{protein_name1}_{protein_name2}_alignment.csv"
        with open(output_file, "w", newline="") as file:
            writer = csv.writer(file, delimiter="\t")
            writer.writerow([protein_name1, protein_name2, "Alignment Score"])
            writer.writerow(["", "", "1: Conserved, 2: Semi-Conserved, 3: Not Conserved, 4: Gap"])
            for (residue1, residue2), score in zip(alignment, scores):
                writer.writerow([residue1, residue2, score])

        self.session.logger.info(f"Alignment results saved to: {output_file}")

        # --- Remove double quotes and save final CSV ---
        with open(output_file, "r") as inp:
            lines = inp.readlines()
        output_file_final = f"{output_dir}/{protein_name1}_{protein_name2}_alignment_final.csv"
        with open(output_file_final, "w") as out:
            for line in lines:
                if '"' not in line:
                    out.write(line)

        # --- Parse alignment into column CSV ---
        input_file_path = output_file_final
        with open(input_file_path, "r") as tsv_file:
            tsv_reader = csv.reader(tsv_file, delimiter="\t")
            next(tsv_reader)  # header
            next(tsv_reader)  # scoring row

            protein_names_column1 = []
            protein_names_column2 = []
            alignment_scores_column3 = []
            for row in tsv_reader:
                protein_names_column1.append(row[0])
                protein_names_column2.append(row[1])
                alignment_scores_column3.append(row[2])

        output_file_path_column1 = f"{output_dir}/column1_proteins.csv"
        with open(output_file_path_column1, "w", newline="") as output_file_column1:
            csv_writer = csv.writer(output_file_column1, delimiter="\t")
            csv_writer.writerow(["Residue", "Alignment Score"])
            for i in range(len(protein_names_column1)):
                csv_writer.writerow([protein_names_column1[i], alignment_scores_column3[i]])
            output_file_column1.write("# Scoring: 1 = Conserved, 2 = Semi-Conserved, 3 = Not Conserved, 4 = Gap\n")

        # --- Color exactly the aligned residues of the selected chain ---
        columns = residue_columns(chain_obj, sequence1_alignment)
        colors = {residue: score for residue, score in zip(columns, scores) if residue is not None}
        color_residues(self.session, "MUSCLEalignment", colors,
                       "1,teal:2,palegoldenrod:3,lightsalmon:4,dimgrey",
                       f"{output_dir}/Chain{chain}_column1_proteins_MUSCLEalignment4ChimeraX.defattr")

        # --- Apply lighting ---
        run(self.session, "lighting flat")
        run(self.session, "lighting soft")

    def save(self):
        #copy output folder to download directory
        download_dir = Path(self.download_path_input.text().strip())
        source = Path.home() / "ChopChop_output"
        target = download_dir.expanduser().resolve()
        problem = None
        if not source.is_dir():
            problem = "Nothing to download yet. Run an alignment first."
        elif target == source.resolve() or source.resolve() in target.parents:
            problem = f"Choose a download folder outside {source}: that folder is removed after copying."
        if problem:
            self.session.logger.warning(problem)
            show_error(self.tool_window.ui_area, "ChopChopMF", problem)
            return
        if not download_dir.exists():
            try:
                download_dir.mkdir(parents=True, exist_ok=True)
            except Exception as e:
                self.session.logger.warning(f"Failed to create directory {download_dir}: {e}")
                return
        output_dir = str(source)
        shutil.copytree(output_dir, str(download_dir), dirs_exist_ok=True)
        #delete original output folder
        shutil.rmtree(output_dir)
        self.session.logger.info("Alignment downloaded in {}".format(download_dir))
        

    def select_models_and_chains(self, session):
        all_chains = []
        all_chains_with_index = {}
        all_models = []
        all_modl_index = {}

        for index, model in enumerate(session.models):
            # Skip models without atomic data (e.g., volumes, maps)
            if not hasattr(model, "chains"):
                continue

            # Skip submodels if needed (optional, but keeps it tidy)
            if '.' in model.id_string:
                continue

            # Store atomic models only
            all_models.append(model.id_string)
            all_modl_index[model.id_string] = index

            # Add each chain in the atomic model
            for chain in model.chains:
                info = f"{model.id_string}:{chain.chain_id}"
                all_chains.append(info)
                all_chains_with_index[info] = index

        return all_models, all_chains, all_modl_index, all_chains_with_index
    
      
    def fill_context_menu(self, menu, x, y):
        # Add any tool-specific items to the given context menu (a QMenu instance).
        # The x,y args are the x() and y() values of QContextMenuEvent, in the rare case
        # where the items put in the menu depends on where in the tool interface the menu
        # was raised.
        clear_action = QAction("Clear", menu)
        clear_action.triggered.connect(lambda *args: self.text1.clear())
        menu.addAction(clear_action)


    
    

