# CRM1–NES Finder & Scorer V1.0

**Kikanilab · Department of Biology, University of Kentucky** · [kikanilab.org](https://kikanilab.org)

**Engine 3.0.0-rc1.4-manuscript-p0.1 · scoring schema 2.6 · classification schema 2.7.6-rc1.4-p0.1**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25316492.svg)](https://doi.org/10.5281/zenodo.25316492)

Identify, score, classify and visualize nuclear export signals (NESs) in existing CRM1 (XPO1)–cargo structures. This repository contains the manuscript engine, reference mmCIF structures, and interfaces for Google Colab and local execution. It does not predict structures or calculate iPSAE, pTM or ipTM; available AF3 pTM and ipTM values are displayed as metadata only. CPU execution is sufficient.

## Quick start

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/kikanilab1/CRM1-NES-Finder-Scorer-V1.0/blob/main/notebooks/CRM1_NES_Finder_Scorer.ipynb)

Open the notebook and run Steps 0–5: initialize, upload a folder or ZIP (or select a Google Drive folder), choose the structure type, run, inspect NES results and export. See the [Colab guide](docs/COLAB.md).

**Windows:** download the repository ZIP, extract it, and double-click `Run_CRM1_NES.bat`. Python 3.11 or newer and internet access are needed for first-time setup. Select your model folder, confirm genuine Cα pLDDT, choose the output file and number of workers, and run. Use a new extracted folder for a new installation. Nothing is uploaded during local analysis.

## Install locally (Windows/macOS/Linux)

```sh
python -m pip install .
crm1-nes --version
python -m unittest discover -s tests -v
```

## Native AF3 analysis

```sh
crm1-nes analyze --root-folder "path/to/models" --output results.xlsx --plots-dir figures --workers 4 --confirm-plddt
```

`crm1-nes manuscript` is an alias for the same workflow, and `--input-cif FILE` analyzes a single file. Model indices 0–4 identify AF3 diffusion samples; do not combine independent jobs in one group.

The classifier applies the RC1.4 rules with a distance-dependent P0 rule: for a canonical I/L/V/F/M off-register P0 with a centroid distance below 1.5 Å, a P1–P4 core class becomes undefined in the corresponding orientation. See [classification](docs/CLASSIFICATION.md).

The workbook opens on a README sheet that explains score components, consensus and metadata. Consensus columns are grouped into identity, scoring, classification and collapsible structural metadata. Available AF3 global confidence values and job seeds are shown as metadata and are not used for scoring. File labels preserve the original CIF parent folder names. Review `Run_Log` and `Prediction_Groups` for exclusions and errors. See the [workbook guide](docs/WORKBOOK.md).

The workflow requires confirmation of actual 0–100 Cα pLDDT, rejects experimental mmCIF metadata and checks the numerical range; it cannot verify the meaning of B-factors by itself. Native AF3 scoring uses a base maximum of 18 and a consensus maximum of 23. The atlas prioritization threshold of ≥18 applies to the standard consensus score; it is not a universal functional cutoff. Class is never a detection filter.

## Other predicted and experimental structures

Explicit author chain IDs, arbitrary PDB/mmCIF names, verified pLDDT and multiple independent prediction groups are supported through the manifest workflow. Edit `examples/manifest.csv` with real file paths, then run:

```sh
crm1-nes manifest --manifest examples/manifest.csv --out my_run --validate-only
crm1-nes manifest --manifest examples/manifest.csv --out my_run
```

The geometry workflow analyzes single structures with or without residue confidence. Without confidence it reports a geometry score /15, not the consensus score. Never use experimental B-factors as pLDDT. A runnable reference control using the bundled 6CIT structure:

```sh
crm1-nes geometry src/crm1_nes/references/6CIT.cif --crm1-chain C --cargo-chains D --reference 6CIT --confidence none --out ns2_control
```

The manifest and geometry workflows use the same engine, but their input processing and output formats differ from the native AF3 workflow. See the [input guide](docs/INPUTS.md).

## Reproducibility

The engine, P0 module, pocket and groove renderers, and reference files are pinned in `SHA256SUMS.txt`. The Colab notebook verifies every pinned file, the active functions and a spawned worker before analysis. The native CLI writes a provenance JSON with engine and reference hashes. Run the verifier locally with `python -m crm1_nes.verify --spawn`. Tested dependency versions are listed in `requirements-tested.txt`.

## Citation

If you use this software in research, please cite the following article (or its final published version) and state the software version used:

Dhungel S, de Zoysa S, Burns D, McGregor L, Pushpabai RR, Alam R, Arain D, Bhaskar V, Jeong J, Kikani A, Kolli E, Mardini Z, Parasramka A, Potterton E, Thomas S, Kikani CK. A Deep-Learning Atlas of XPO1-Mediated Nuclear Export at Proteome Scale. *bioRxiv* (2026). doi: [10.64898/2026.03.25.713363](https://doi.org/10.64898/2026.03.25.713363)

To cite the software itself:

Kikani C. CRM1-NES Finder & Scorer (V1.0). Zenodo (2026). doi: [10.5281/zenodo.25316493](https://doi.org/10.5281/zenodo.25316493)

This DOI identifies V1.0 exactly. To refer to all versions, use [10.5281/zenodo.25316492](https://doi.org/10.5281/zenodo.25316492), which always resolves to the latest release.

Machine-readable metadata: [`CITATION.cff`](CITATION.cff).

## Licence

Released under the [BSD 3-Clause License](LICENSE). Copyright © 2026 Chintan Kikani. The software is provided "as is", without warranty of any kind.

Bundled PDB reference coordinates and third-party dependencies remain subject to their own terms.

## Reference coordinates

Bundled coordinate files are Protein Data Bank entries [6CIT](https://www.rcsb.org/structure/6CIT) and [3GJX](https://www.rcsb.org/structure/3GJX). Please credit the original structure authors and PDB entries; see the [wwPDB usage policy](https://www.wwpdb.org/about/usage-policies).

For research applications; validate predictions experimentally. Questions: [GitHub Issues](https://github.com/kikanilab1/CRM1-NES-Finder-Scorer-V1.0/issues).
