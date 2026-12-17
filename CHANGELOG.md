# Changelog

## V1.0

Released 2026-12-17. Zenodo: [10.5281/zenodo.25316493](https://doi.org/10.5281/zenodo.25316493).

First release. Engine 3.0.0-rc1.4-manuscript-p0.1; scoring schema 2.6; classification schema 2.7.6-rc1.4-p0.1.

- RC1.4 manuscript scoring and classification with a distance-dependent P0 rule: a canonical off-register P0 below 1.5 Å prevents core-only classification.
- Pocket schematics and groove maps share one colour scheme: light blue for a supplemental off-register P0, dashed grey for non-anchor occupants.
- Excel workbook with a README sheet, colour-grouped consensus columns, and AF3 global confidence and job seeds as metadata.
- File labels preserve the original input folder names.
- Google Colab notebook with folder, ZIP and Google Drive input, results preview with consensus and model-specific results, paired plots, and export.
- Local installation, Windows launcher, explicit-chain manifest workflow and single-structure geometry workflow.
- Pinned file checksums, a runtime verifier (`python -m crm1_nes.verify`) and provenance JSON output.
- Released under the BSD 3-Clause License.
