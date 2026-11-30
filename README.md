<h1>
  <img src="icon/ChopChopIcon.png" width="200" align="middle" alt="ChopChopMF Logo">hopChopMF
</h1>

![License: AGPL v3](https://img.shields.io/badge/license-AGPL--3.0-blue.svg)
![ChimeraX Toolshed](https://img.shields.io/badge/ChimeraX-Toolshed-orange)

## Faster, Friendlier Protein Analysis in ChimeraX

3D protein structures are crucial for understanding biological function, yet experimental determination is often slow and complex. Computational tools such as AlphaFold now provide rapid predictions, but analyzing and comparing these models to experimental data can be challenging. UCSF ChimeraX offers powerful visualization and analysis features, but its complexity limits accessibility for new users and complicates workflows due to a complex syntax — even for advanced users. ChopChopMF addresses this issue by adding an intuitive graphical interface to ChimeraX. This interface enables both inexperienced and advanced users to quickly explore and analyze protein structures, with ChopChopMF tools covering topics such as: sequence alignments, AlphaMissense plots, Foldseek, PDBePisa plots, and more.

## Guide
Full Documentation, Installation Guide and Usage you can find here in the: [ChopChopMF Guide](https://lukasinscience.github.io/ChopChopMF/)

## Installation 

After installing ChopChopMF, please close and restart ChimeraX. The full installation guide is within the [ChopChopMF Guide](https://lukasinscience.github.io/ChopChopMF/installation/)

## Commands

Everything the GUI does for single models is also available on the ChimeraX command line (and works with
`chimerax --nogui --cmd`): `chopchop phospho`, `signalpeptide`, `tmhelix`, `healthcheck`, `report`, `interfacescores`,
`compare`, `domains`, `batch`, `guide`, plus:

- `chopchop asymmetry #model A C` compares two copies of a chain (homodimer subunits) through their C-alpha distance matrices, without superposition.
- `chopchop glycosites #model` lists N-X-S/T glycosylation sequons with their surface exposure.
- `chopchop disulfides #model [maxDist 2.5]` lists Cys pairs whose SG atoms are close enough for a disulfide bond.

`glycosites` and `disulfides` are also a toolbar tool: **Glyco and Disulfide** (Cell Biology).

Most of them take `jsonFile <path>` to write the result as JSON for scripts and AI assistants (see the guide).

**From result to figure:** [FigureStyle](https://lukasinscience.github.io/ChimeraX-FigureStyle/) (also on the [ChimeraX Toolshed](https://cxtoolshed.rbvi.ucsf.edu/apps/chimeraxfigurestyle)) applies a named style template to what you found and saves the image.

## Latest Version

**Version 1.5.1** — see the [v1.5.1 release](https://github.com/LUKASinScience/ChopChopMF/releases/tag/v1.5.1) for what's new.

## ChopChopMF on ChimeraX Toolshed 
[ChopChopMF on ChimeraX](https://cxtoolshed.rbvi.ucsf.edu/apps/chimeraxchopchopmf)

## Citations
The PAE Analysis tool's Interface Scores (pDockQ, LIS/cLIS/iLIS) implement published methods — if you use them, please cite the original sources listed in [Acknowledgements](https://lukasinscience.github.io/ChopChopMF/acknowledgements/#citations-for-interface-scores).
