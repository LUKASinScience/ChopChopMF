# ChopChopMF

Faster, friendlier protein structure analysis in ChimeraX: alignments, AlphaMissense, AlphaFold Kinome, PAE interface scores, Foldseek, PDBePISA and more, from a toolbar instead of the command line.

![ChopChopMF teaser](https://raw.githubusercontent.com/LUKASinScience/ChopChopMF/main/docs/assets/teaser.gif)

*Teaser: every toolbar tool at work, in the order of the guide - fetching EGFR, aligning to a UniProt sequence, cropping to the kinase domain, PDBePISA interface and ΔG coloring on hemoglobin 4hhb, Foldseek hits, Investigate and the Cell Biology tools*

**Guide with screenshots:** [lukasinscience.github.io/ChopChopMF](https://lukasinscience.github.io/ChopChopMF/) ·
**Source:** [github.com/LUKASinScience/ChopChopMF](https://github.com/LUKASinScience/ChopChopMF)

## New in 1.6

- **AlphaFold Kinome:** in the Phospho Sites tool (tab *AlphaFold Kinome*) and as `chopchop kinome`. Predicted kinases per Ser/Thr site, the site trust score as a worm plot, your own phosphosite table and UniProt known sites as comparison, an experiment shortlist as CSV. Data are fetched from the AlphaFold Database on click (CC BY-NC 4.0, not bundled).
- **Chain selection fixed:** Coloring, Crop Structure, TM Helix and the downloads act only on the model and chain you picked.

## Features

- **Alignment and mutations:** Sequence and Missense alignments, ChopMissense, AlphaMissense plots
- **Fetch and modify:** AlphaMissense and AlphaFold2 structures, Crop Structure, Duplicate Structure
- **Analyze Structure:** PAE Analysis (pDockQ, LIS/cLIS/iLIS, ipSAE, PAE domains), PDBePISA, Foldseek, Investigate (Health Check, Chart, PDF report), Batch Analysis, Structure Compare
- **Cell Biology:** Phospho Sites, Signal Peptide, TM Helix, Glyco and Disulfide
- **Command line:** `chopchop phospho|kinome|signalpeptide|tmhelix|healthcheck|report|interfacescores|compare|domains|asymmetry|glycosites|disulfides|batch|cellbiobatch|pisa|guide`, also headless, many with `jsonFile`

## Getting started

Install from the Toolshed and restart ChimeraX. The tools appear in the **ChopChopMF** tab of the toolbar; every tool has an **Open Guide / Tutorial** button.

## Citation

The PAE interface scores implement published methods; please cite the sources in the [Acknowledgements](https://lukasinscience.github.io/ChopChopMF/acknowledgements/#citations-for-interface-scores). To cite ChopChopMF, see [CITATION.cff](https://github.com/LUKASinScience/ChopChopMF/blob/main/CITATION.cff).

## License

AGPL-3.0. Author: Lukas W. Bauer.
