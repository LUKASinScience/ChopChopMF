---
name: chopchopmf
description: Analyse protein structures and AlphaFold models in ChimeraX with ChopChopMF - interface scores (pDockQ, ipSAE, LIS, buried area, H-bonds, salt bridges) between two chains, disulfide bonds, N-glycosylation sequons, homodimer asymmetry, kinase phosphorylation motifs, signal peptides, transmembrane helices, PAE domains and per-domain map fitting. Use when someone asks "is this AlphaFold complex good", "which Cys form disulfides", "are the two chains of my dimer identical", "fit domains into my cryo-EM map", or wants these numbers as JSON.
---

# ChopChopMF for AI assistants

Everything runs as ChimeraX commands (`chopchop ...`). No GUI and no open REST port are needed: use the runner,
which starts one throw-away headless ChimeraX per call.

## Run it (recommended)

    python3 chx_run.py --allow-dir /data "open /data/model.cif" "chopchop interfacescores #1 A B"

(`chx_run.py` lives in reliontree/contrib.) It prints one JSON object: `ok`, `results` (per command), `log`.
Only `open` (local files), `close`, `chopchop`, `instantmap`, `figurestyle` are accepted; network commands such as
`chopchop pisa` need `--allow-network`. Note: ChimeraX itself fetches chemical-component definitions (CCD) from
files.wwpdb.org when it opens a structure with ligands.

## Commands with JSON (`jsonFile <path>`, set automatically by the runner)

Envelope: {"schema": "chopchop/1", "version", "command", "ok", ...keys below}; on failure {"ok": false, "error": "..."}.
A failing command stops the rest of a command chain in ChimeraX, so check `ok` and `no_result_for`.


| Command | JSON keys |
|---|---|
| `chopchop interfacescores #1 A B` | pdockq, n_contacts, buried_area, hbonds, mpdockq, salt_bridges; with AlphaFold PAE also lis, clis, ilis, pdockq2 |
| `chopchop disulfides #1 [maxDist 2.5]` | pairs[{chain1,residue1,chain2,residue2,sg_sg_distance,bonded}], n_bonded |
| `chopchop glycosites #1 [chain A] [sasa 5]` | sites[{chain,residue,sequon,exposed,sasa,plddt}], n_sequons, n_exposed |
| `chopchop asymmetry #1 A C` | n_paired, mean_distance_difference (A), fraction_over_2A, most_asymmetric |

| `chopchop phospho #1 [chain A] [plddt 70] [sasa 5]` | sites[{chain,residue,kinases,plddt,sasa}], n_sites |
| `chopchop signalpeptide #1` | signals[{chain,start,end,name,organelle,seq}], n_signals |
| `chopchop tmhelix #1 [minLength 15]` | helices[{chain,start,end,length,kyte_doolittle,mlp}], n_helices, chains_without_helix_annotation (run `dssp` first) |
| `chopchop domains #1` | n_domains, domains[{domain,label,size,chains,residue_ranges,mean_plddt,plddt_confident_pct}] (needs AlphaFold PAE) |

Other commands (`compare`, `batch`, `report`, `healthcheck`) only write to the log for now.

## Reading the numbers (do not over-claim)

- pDockQ > 0.23 is a "likely correct interface" rule of thumb, not proof. A sequon (N-X-S/T) is only a candidate site.
- The disulfide cutoff 2.5 A (SG-SG) is a heuristic of this tool; real S-S is about 2.0-2.1 A. Lower `maxDist` to be strict.
- `asymmetry` needs two copies of the same chain; fewer than half the residues pairable means they are different proteins.

## Troubleshooting

- `Unknown command: chopchop ...`: the ChopChopMF bundle is not installed in this ChimeraX (`toolshed install ChopChopMF`).
- `no_result_for` is not empty: the command failed (see `log`); typical cause is a wrong chain id.
- Hemoglobin 4hhb has no disulfides: an empty `pairs` list is a valid answer.

## Next step: figures
FigureStyle (https://github.com/LUKASinScience/ChimeraX-FigureStyle) turns the result into a publication figure.
