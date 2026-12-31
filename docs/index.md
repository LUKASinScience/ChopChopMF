---
icon: lucide/scissors
---

<p align="center">
  <img src="assets/logo.png" width="72" height="72" alt="ChopChopMF icon">
</p>

# ChopChopMF

**Faster, friendlier protein structure analysis in UCSF ChimeraX. A toolbar for alignments, AlphaMissense, AlphaFold Kinome, PAE interface scores, Foldseek, PDBePISA and more.**

[Install from the Toolshed](https://cxtoolshed.rbvi.ucsf.edu/apps/chimeraxchopchopmf){ .md-button .md-button--primary }
[Read the guide](usage.md){ .md-button }

![ChopChopMF teaser: all toolbar tools, each with its icon, on EGFR, 1m17 and hemoglobin 4hhb](assets/teaser.gif)

*Teaser: every toolbar tool at work, in the order of the guide - fetching EGFR, aligning to a UniProt sequence, cropping to the kinase domain, PDBePISA interface and ΔG coloring on hemoglobin 4hhb, Foldseek hits, Investigate and the Cell Biology tools*

## Why ChopChopMF

- **No commands needed.** Every tool is a toolbar button; ChopChopMF runs the ChimeraX commands for you.
- **For AlphaFold and experimental models.** pLDDT, PAE, interface scores, AlphaMissense, Kinome, Foldseek and PDBePISA in one place.
- **Investigate.** Pulls every value any tool has computed into one residue-by-residue Chart with a Health Check and a PDF report.
- **Scriptable.** The same analyses run as `chopchop ...` commands, also headless, with JSON output for scripts and AI assistants.

## See it

<div class="grid cards" markdown>

-   ![Toolbar](assets/toolbar.png)

    **The toolbar**: all tools in the ChopChopMF tab. [The toolbar](usage.md#the-toolbar)

-   ![Investigate](assets/investigate.png)

    **Investigate**: every computed value per residue. [Analyze Structure](usage.md#4-analyze-structure)

-   ![Batch Analysis](assets/batch_analysis.png)

    **Batch Analysis**: interface scores and Cell Biology scans over many models. [Analyze Structure](usage.md#4-analyze-structure)

-   ![Setup](assets/setup.png)

    **Setup**: download, export and session folders in one place. [Setup](usage.md#7-setup)

</div>

## Start here

<div class="grid cards" markdown>

-   **Install**

    **Tools → More Tools...**, search for **ChopChopMF**, **Install**, restart ChimeraX. [Installation](installation.md)

-   **Open**

    The **ChopChopMF** tab in the ChimeraX toolbar. Every tool has an **Open Guide / Tutorial** button.

-   **Script it**

    `chopchop guide` opens this guide; see [Scripting / CLI](usage.md#8-scripting-cli).

</div>

## New in 1.6

**AlphaFold Kinome** in the Phospho Sites tool and as `chopchop kinome`: kinase predictions per Ser/Thr site, a worm plot of the trust score, your own phosphosite table and UniProt known sites as comparison, and an experiment shortlist (CSV). Coloring, Crop Structure, TM Helix and the downloads now act only on the chosen model and chain. See the [changelog](https://github.com/LUKASinScience/ChopChopMF/blob/main/CHANGELOG.md).

## Authors and license

Lukas W. Bauer. AGPL-3.0 license. See [Acknowledgements](acknowledgements.md) for contributors and citations.
