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



"""
ChopChopMF bundle API wiring for ChimeraX.
Maps toolbar/tool names to their concrete tool classes. 

"""

from chimerax.core.toolshed import BundleAPI
from chimerax.core.commands import run

# Subclass from chimerax.core.toolshed.BundleAPI
class ChopChopMFAPI(BundleAPI):
    api_version = 1  # Register commands with BundleInfo and ToolInfo
    _version_logged = False  # internal flag to avoid duplicate log messages

    @staticmethod
    def initialize(session, bi):
        if session.ui.is_gui:
            from . import hint
            hint.show(session)

    @staticmethod
    def start_tool(session, bi, ti):
        # Log version only once per ChimeraX session
        if not ChopChopMFAPI._version_logged:
            session.logger.info("ChopChopMF-1.6")
            ChopChopMFAPI._version_logged = True

        # Start the corresponding tool based on the name in bundle_info.xml.
        tool_name = ti.name  # Get the tool name from the ToolInfo instance

        # Check the tool name and instantiate the appropriate tool class
        if tool_name == "Sequence":
            from .chopalignment import ChopChopMFalignment
            return ChopChopMFalignment(session, tool_name)
        
        elif tool_name == "AlphaMissense":
            from .chopgetmissense import ChopChopGetMissense
            return ChopChopGetMissense(session, tool_name)
        
        elif tool_name == "Missense":
            from .chopmissense import ChopChopMissense
            return ChopChopMissense(session, tool_name)
        
        elif tool_name == "Crop Structure":
            from .cropstructure import CropStructureTool
            return CropStructureTool(session, tool_name)
            
        elif tool_name == "Duplicate Structure":
            from .DuplicateStructureTool import DuplicateStructureTool
            return DuplicateStructureTool(session, tool_name)
        
        elif tool_name == "AlphaFold2":
            from .alphafoldinfo import AlphaFold2
            return AlphaFold2(session, tool_name)
        
        elif tool_name == "PAE Analysis":
            from .pae_analysis import PAEAnalysis
            return PAEAnalysis(session, tool_name)
                
        elif tool_name == "PDBePISA":
            from .pdbepisa import PDBePISA
            return PDBePISA(session, tool_name)
            
        elif tool_name == "Foldseek Analysis":
            from .foldseekanalysis import FoldseekAnalysis
            return FoldseekAnalysis(session, tool_name)

        elif tool_name == "Investigate":
            from .investigate import Investigate
            return Investigate(session, tool_name)

        elif tool_name == "Batch Analysis":
            from .batch_analysis import BatchAnalysis
            return BatchAnalysis(session, tool_name)

        elif tool_name == "Setup":
            from .chopchop_settings import ChopChopSettings
            return ChopChopSettings(session, tool_name)

        elif tool_name == "Phospho Sites":
            from .phospho_sites import PhosphoSites
            return PhosphoSites(session, tool_name)

        elif tool_name == "Signal Peptide":
            from .signal_peptide import SignalPeptide
            return SignalPeptide(session, tool_name)

        elif tool_name == "TM Helix":
            from .transmembrane_helix import TransmembraneHelix
            return TransmembraneHelix(session, tool_name)

        elif tool_name == "Structure Compare":
            from .structure_comparison import StructureComparison
            return StructureComparison(session, tool_name)

        elif tool_name == "Glyco and Disulfide":
            from .glyco_disulfide_tool import GlycoDisulfide
            return GlycoDisulfide(session, tool_name)

        elif tool_name == "Undo":
            session.logger.info("Undoing last action...")
            run(session, "undo")
            return None  
        
        else:
            raise ValueError(f"Unknown tool name: {tool_name}")

    @staticmethod
    def register_command(bi, ci, logger):
        # Lazily register one "chopchop ..." CLI command (see cli.py) the
        # first time it's actually used - api_version 1 passes bundle_info/
        # command_info/logger for this.
        from chimerax.core.commands import register
        from . import cli

        command_name = ci.name
        if command_name == "chopchop phospho":
            register(command_name, cli.chopchop_phospho_desc, cli.chopchop_phospho, logger=logger)

        elif command_name == "chopchop kinome":
            register(command_name, cli.chopchop_kinome_desc, cli.chopchop_kinome, logger=logger)

        elif command_name == "chopchop signalpeptide":
            register(command_name, cli.chopchop_signalpeptide_desc, cli.chopchop_signalpeptide, logger=logger)

        elif command_name == "chopchop tmhelix":
            register(command_name, cli.chopchop_tmhelix_desc, cli.chopchop_tmhelix, logger=logger)

        elif command_name == "chopchop healthcheck":
            register(command_name, cli.chopchop_healthcheck_desc, cli.chopchop_healthcheck, logger=logger)

        elif command_name == "chopchop report":
            register(command_name, cli.chopchop_report_desc, cli.chopchop_report, logger=logger)

        elif command_name == "chopchop interfacescores":
            register(command_name, cli.chopchop_interfacescores_desc, cli.chopchop_interfacescores, logger=logger)

        elif command_name == "chopchop compare":
            register(command_name, cli.chopchop_compare_desc, cli.chopchop_compare, logger=logger)

        elif command_name == "chopchop domains":
            register(command_name, cli.chopchop_domains_desc, cli.chopchop_domains, logger=logger)
        elif command_name == "chopchop asymmetry":
            register(command_name, cli.chopchop_asymmetry_desc, cli.chopchop_asymmetry, logger=logger)

        elif command_name == "chopchop glycosites":
            register(command_name, cli.chopchop_glycosites_desc, cli.chopchop_glycosites, logger=logger)

        elif command_name == "chopchop disulfides":
            register(command_name, cli.chopchop_disulfides_desc, cli.chopchop_disulfides, logger=logger)

        elif command_name == "chopchop hint":
            register(command_name, cli.chopchop_hint_desc, cli.chopchop_hint, logger=logger)

        elif command_name == "chopchop guide":
            register(command_name, cli.chopchop_guide_desc, cli.chopchop_guide, logger=logger)

        elif command_name == "chopchop batch":
            register(command_name, cli.chopchop_batch_desc, cli.chopchop_batch, logger=logger)

        elif command_name == "chopchop cellbiobatch":
            register(command_name, cli.chopchop_cellbiobatch_desc, cli.chopchop_cellbiobatch, logger=logger)

        elif command_name == "chopchop pisa":
            register(command_name, cli.chopchop_pisa_desc, cli.chopchop_pisa, logger=logger)

        else:
            raise ValueError(f"Unknown command name: {command_name}")

    @staticmethod
    def get_class(class_name):
        # Given a class name, return the corresponding tool class.
        if class_name == "ChopChopMFalignment":
            from .chopalignment import ChopChopMFalignment
            return ChopChopMFalignment
        
        elif class_name == "ChopChopGetMissense":
            from .chopgetmissense import ChopChopGetMissense
            return ChopChopGetMissense
        
        elif class_name == "ChopChopMissense":
            from .chopmissense import ChopChopMissense
            return ChopChopMissense
            
        elif class_name == "CropStructureTool":
            from .cropstructure import CropStructureTool
            return CropStructureTool
            
        elif class_name == "DuplicateStructureTool":
            from .DuplicateStructureTool import DuplicateStructureTool
            return DuplicateStructureTool
        
        elif class_name == "AlphaFold2":
            from .alphafoldinfo import AlphaFold2
            return AlphaFold2

        elif class_name == "PAEAnalysis":
            from .pae_analysis import PAEAnalysis
            return PAEAnalysis
            
        elif class_name == "PDBePISA":
            from .pdbepisa import PDBePISA
            return PDBePISA
            
        elif class_name == "FoldseekAnalysis":
            from .foldseekanalysis import FoldseekAnalysis
            return FoldseekAnalysis

        elif class_name == "Investigate":
            from .investigate import Investigate
            return Investigate

        elif class_name == "BatchAnalysis":
            from .batch_analysis import BatchAnalysis
            return BatchAnalysis

        elif class_name == "ChopChopSettings":
            from .chopchop_settings import ChopChopSettings
            return ChopChopSettings

        elif class_name == "PhosphoSites":
            from .phospho_sites import PhosphoSites
            return PhosphoSites

        elif class_name == "SignalPeptide":
            from .signal_peptide import SignalPeptide
            return SignalPeptide

        elif class_name == "TransmembraneHelix":
            from .transmembrane_helix import TransmembraneHelix
            return TransmembraneHelix

        elif class_name == "StructureComparison":
            from .structure_comparison import StructureComparison
            return StructureComparison

        elif class_name == "GlycoDisulfide":
            from .glyco_disulfide_tool import GlycoDisulfide
            return GlycoDisulfide

        else:
            raise ValueError(f"Unknown class name '{class_name}'")

    @staticmethod
    def run_provider(session, name, mgr, **kw):
        # This method is called to invoke the functionality of the provider.
        if mgr == session.toolbar:
            if name == "Sequence":
                from .chopalignment import ChopChopMFalignment
                return ChopChopMFalignment(session, name)
            
            elif name == "AlphaMissense":
                from .chopgetmissense import ChopChopGetMissense
                return ChopChopGetMissense(session, name)
            
            elif name == "Missense":
                from .chopmissense import ChopChopMissense
                return ChopChopMissense(session, name)
                
            elif name == "Crop Structure":
                from .cropstructure import CropStructureTool
                return CropStructureTool(session, name)
            
            elif name == "Duplicate Structure":
                from .DuplicateStructureTool import DuplicateStructureTool
                return DuplicateStructureTool(session, name)
                
            elif name == "AlphaFold2":
                from .alphafoldinfo import AlphaFold2
                return AlphaFold2(session, name)

            elif name == "PAE Analysis":
                from .pae_analysis import PAEAnalysis
                return PAEAnalysis(session, name)
            
            elif name == "PDBePISA":
                from .pdbepisa import PDBePISA
                return PDBePISA(session, name)
                
            elif name == "Foldseek Analysis":
                from .foldseekanalysis import FoldseekAnalysis
                return FoldseekAnalysis(session, name)

            elif name == "Investigate":
                from .investigate import Investigate
                return Investigate(session, name)

            elif name == "Batch Analysis":
                from .batch_analysis import BatchAnalysis
                return BatchAnalysis(session, name)

            elif name == "Setup":
                from .chopchop_settings import ChopChopSettings
                return ChopChopSettings(session, name)

            elif name == "Phospho Sites":
                from .phospho_sites import PhosphoSites
                return PhosphoSites(session, name)

            elif name == "Signal Peptide":
                from .signal_peptide import SignalPeptide
                return SignalPeptide(session, name)

            elif name == "TM Helix":
                from .transmembrane_helix import TransmembraneHelix
                return TransmembraneHelix(session, name)

            elif name == "Structure Compare":
                from .structure_comparison import StructureComparison
                return StructureComparison(session, name)

            elif name == "Glyco and Disulfide":
                from .glyco_disulfide_tool import GlycoDisulfide
                return GlycoDisulfide(session, name)

            elif name == "Undo":
                run(session, "undo")
                return None

            else:
                raise ValueError(f"Unknown toolbar provider: {name}")

        else:
            raise ValueError(f"Unknown manager: {mgr}")

# Create the ``bundle_api`` object that ChimeraX expects.
bundle_api = ChopChopMFAPI()


