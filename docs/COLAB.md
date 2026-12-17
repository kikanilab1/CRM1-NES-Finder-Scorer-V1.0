# Running CRM1–NES Finder & Scorer in Google Colab

Open the [notebook in Colab](https://colab.research.google.com/github/kikanilab1/CRM1-NES-Finder-Scorer-V1.0/blob/main/notebooks/CRM1_NES_Finder_Scorer.ipynb). A CPU runtime is sufficient. Upload only data you are authorized to process in Colab.

1. **Step 0 · Initialize.** Run once in a fresh runtime. Leave `private_repository` disabled; no token is needed. For reproducible runs, set `release_ref` to a release tag. Step 0 clones the repository, installs the package into the current Colab Python runtime, and verifies all pinned files, active functions and a spawned worker. It prints the Git commit and engine version. A mismatch stops initialization; open the notebook from the same repository revision.
2. **Step 1 · Load structural models.** Choose an AF3 project folder (or a parent folder containing several projects), a ZIP or individual files, or a Google Drive folder. Keep the AF3 JSON files beside the coordinate files. Chrome or Edge is recommended for direct folder upload; for large batches, use Google Drive.
3. **Step 2 · Select structure type.** Choose AlphaFold 3, other predicted structures or experimental structures, and set chain, confidence and manifest options as shown.
4. **Step 3 · Run.** Verification is repeated and results are written to a new folder, together with a provenance JSON.
5. **Step 4 · Explore.** Preview the results tables, select a model, and view its consensus NES card, pocket schematic and groove plot.
6. **Step 5 · Export.** Download the Excel workbook or the complete results ZIP.

Native AF3 mode analyzes only the eligible diffusion models (`model_0` to `model_4`); template files are ignored. See [input modes](INPUTS.md) and the [workbook guide](WORKBOOK.md).

Never paste a token into the notebook. If you run a private fork, store a read-only token as the Colab secret `GITHUB_TOKEN`, grant the notebook access to it, and enable `private_repository`.
