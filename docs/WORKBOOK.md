# Reading the workbook

The first worksheet, README, explains score components, consensus and metadata. Consensus columns are grouped by colour: pale yellow (NES identity), green (scoring), blue (classification) and grey (structural and prediction metadata, expanded by default and collapsible). The first three identity columns and the header row are frozen. Use column names rather than column positions in downstream scripts.

## Classification columns

The blue consensus block is ordered as follows:

1. `Consensus_Pocket_Engagement`
2. `Consensus_Classification_Pocket_Engagement`
3. `Consensus_Pockets_Unoccupied`
4. `Consensus_Classification_Spacing_Physical`
5. `Consensus_Classification_Spacing_Oriented`
6. `Consensus_Classification_Orientation`
7. `Consensus_NES_Class`
8. `Consensus_Extended_Reason`

`Consensus_NES_Class` is the modal class across models, after the P0 rule is applied to each model. The pocket map represents the selected representative model, which need not have the modal class.

## Metadata columns

`Representative_Model_Index` is the index of the representative pocket-map model. `Representative_iPTM` and `Representative_pTM` are global confidence metrics from that model's AF3 summary-confidence JSON. `AF3_Model_Seeds` lists job-level seeds from the AF3 request JSON; these are not diffusion model indices. Missing or conflicting metadata are left blank. These values are not scoring or classification inputs. Keep the AF3 JSON files beside the coordinate files when uploading; noncanonical filenames and experimental structures may have no AF3 metadata.

## File labels and diagnostic sheets

Native `File` labels show the immediate CIF parent folder when it is unique within a scaffold. `Source_Folder` always records the exact parent folder name. Duplicate labels are distinguished by AF3 seed or a numerical suffix. Full paths and group identifiers are kept in `Prediction_Groups` and `Run_Log`, which also record exclusions, errors and companion metadata. Plots preserve the input folder hierarchy.

## Figures

The pocket schematic and groove map share one colour scheme: canonical anchors, relaxed A/T anchors, a light-blue supplemental off-register P0, and dashed grey non-anchor occupants. Schematic distances are measured from the residue side-chain centroid to the pocket centroid (Cα if there are no side-chain atoms).
