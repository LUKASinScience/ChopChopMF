<p align="center">
  <img src="icon/ChopChopIcon.png" width="96" height="96" alt="ChopChopMF logo" />
</p>

<h1 align="center">ChopChopMF</h1>

<p align="center">
  Faster, friendlier protein structure analysis in ChimeraX.<br />
  Alignments, AlphaMissense, AlphaFold Kinome, PAE interface scores, Foldseek, PDBePISA and more, from a toolbar instead of the command line.
</p>

<p align="center">
  <a href="LICENSE"><img alt="License: AGPL v3" src="https://img.shields.io/badge/license-AGPL--3.0-blue.svg" /></a>
  <img alt="ChimeraX Toolshed" src="https://img.shields.io/badge/ChimeraX-Toolshed-orange" />
  <img alt="Version 1.6" src="https://img.shields.io/badge/version-1.6-informational.svg" />
</p>

<p align="center">
  <a href="https://lukasinscience.github.io/ChopChopMF/usage/"><img src="https://img.shields.io/badge/%F0%9F%93%96_Open_the_guide-2563eb?style=for-the-badge" alt="Open the guide" /></a>
  <a href="https://cxtoolshed.rbvi.ucsf.edu/apps/chimeraxchopchopmf"><img src="https://img.shields.io/badge/%E2%AC%87_Install_from_the_Toolshed-059669?style=for-the-badge" alt="Install from the Toolshed" /></a>
</p>

<p align="center"><img src="docs/assets/teaser.gif" alt="ChopChopMF teaser: all toolbar tools, each with its icon, on EGFR, 1m17 and hemoglobin 4hhb" width="560" /></p>

<p align="center"><sub>Teaser: every toolbar tool at work, in the order of the guide - fetching EGFR, aligning to a UniProt sequence, cropping to the kinase domain, PDBePISA interface and ΔG coloring on hemoglobin 4hhb, Foldseek hits, Investigate and the Cell Biology tools</sub></p>

> **New in 1.6: AlphaFold Kinome.** The **Phospho Sites** tool has a new **AlphaFold Kinome** tab (and `chopchop kinome`): for every catalogued Ser/Thr site it shows which kinases are predicted to phosphorylate it, draws the site trust score (ETD@10) as a worm plot on the cartoon, compares it with your own phosphosite table and the UniProt known sites, and exports an experiment shortlist. Data come from the AlphaFold Database at click time (CC BY-NC 4.0, never bundled). [Read the guide](https://lukasinscience.github.io/ChopChopMF/usage/#5-cell-biology)
>
> **New in 1.6: chain selection fixed.** Coloring, Crop Structure, TM Helix and the downloads now act only on the model and chain you picked, and no longer touch your current selection.

## What you get

- **Alignment and mutations:** Sequence and Missense alignments, ChopMissense and AlphaMissense plots
- **Fetch:** AlphaMissense and AlphaFold2 structures, AlphaSync values
- **Modify Structure:** Crop Structure, Duplicate Structure
- **Analyze Structure:** PAE Analysis (pDockQ, LIS/cLIS/iLIS, ipSAE and more, PAE-based domains), PDBePISA, Foldseek Analysis, Investigate (Health Check, residue-by-residue Chart, PDF report), Batch Analysis, Structure Compare
- **Cell Biology:** Phospho Sites (motifs and AlphaFold Kinome), Signal Peptide, TM Helix, Glyco and Disulfide
- **Setup:** one place for download, export and session folders
- **Scriptable:** `chopchop ...` commands, also headless with `chimerax --nogui --cmd`, many with `jsonFile <path>`

## Installation

In ChimeraX: **Tools → More Tools...**, search for **ChopChopMF** and click **Install** (or `toolshed install ChopChopMF`), then restart ChimeraX. ChimeraX 1.9 or newer is recommended. Details: [Installation](https://lukasinscience.github.io/ChopChopMF/installation/).

## Commands

Everything the GUI does for single models is also available on the ChimeraX command line: `chopchop phospho`, `kinome`, `signalpeptide`, `tmhelix`, `healthcheck`, `report`, `interfacescores`, `compare`, `domains`, `asymmetry`, `glycosites`, `disulfides`, `batch`, `cellbiobatch`, `pisa`, `guide`. Most take `jsonFile <path>` to write the result as JSON for scripts and AI assistants. See [Scripting / CLI](https://lukasinscience.github.io/ChopChopMF/usage/#8-scripting-cli) and [SKILL.md](SKILL.md).

**From result to figure:** [FigureStyle](https://lukasinscience.github.io/ChimeraX-FigureStyle/) (also on the [Toolshed](https://cxtoolshed.rbvi.ucsf.edu/apps/chimeraxfigurestyle)) applies a named style template to what you found and saves the image.

## Links

[Guide](https://lukasinscience.github.io/ChopChopMF/usage/) · [Toolshed](https://cxtoolshed.rbvi.ucsf.edu/apps/chimeraxchopchopmf) · [Changelog](CHANGELOG.md)

## Citations

The PAE Analysis tool's Interface Scores (pDockQ, LIS/cLIS/iLIS) implement published methods. If you use them, please cite the original sources listed in [Acknowledgements](https://lukasinscience.github.io/ChopChopMF/acknowledgements/#citations-for-interface-scores). To cite ChopChopMF itself, see [CITATION.cff](CITATION.cff).

## License

AGPL-3.0, see [LICENSE](LICENSE). Author: Lukas W. Bauer.
