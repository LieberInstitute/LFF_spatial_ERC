# LFF ERC apps

All paths below are relative to the `LFF_spatial_ERC` project root. Input files are the files read directly by each current `app.R`; each app expects them in its own app directory. Names below are the intended deployment names, not a statement that existing deployments or app titles have been renamed.

## LFF_ERC_snRNAseq

Single-cell / single-nucleus RNA-seq explorer using iSEE.

- App: `code/06_iSEE_app/app.R`
- Data preparation: `code/06_iSEE_app/01_prep_iSEE.R`

| Input | Relative path |
| --- | --- |
| SingleCellExperiment | `code/06_iSEE_app/sce_ERC_iSEE.qs2` |
| Cell-type color palettes | `code/06_iSEE_app/sn_colors.qs2` |

## LFF_ERC_Visium_QC

Visium quality-control explorer using spatialLIBD.

- App: `code/02_build_spe/02_QC_app/app.R`
- Data preparation: `code/02_build_spe/02_QC_app/01_prep_data.R`
- Documentation/assets: `code/02_build_spe/02_QC_app/www/`

| Input | Relative path |
| --- | --- |
| SpatialExperiment with QC annotations | `code/02_build_spe/02_QC_app/spe_raw.rds` |

## LFF_ERC_Visium

Final annotated Visium explorer using spatialLIBD.

- App: `code/07_spatialLIBD_app/app.R`
- Data preparation: `code/07_spatialLIBD_app/01_prep_data.R` (previous workflow: `code/07_spatialLIBD_app/01_prep_data_old.R`)
- Documentation/assets: `code/07_spatialLIBD_app/www/`
- Legacy loader: `code/07_spatialLIBD_app/app_old.R`

| Input | Relative path |
| --- | --- |
| Prepared disk-backed SpatialExperiment (deploy the whole directory) | `code/07_spatialLIBD_app/spe_ERC_app-vSpD/` |
| Spatial-domain pseudobulk object (symlink) | `code/07_spatialLIBD_app/spe_pseudobulk-SpD.rds` |
| Spatial-domain modeling results (symlink) | `code/07_spatialLIBD_app/modeling-results-SpD.rds` |
| Significant-gene table (symlink) | `code/07_spatialLIBD_app/sig_genes_SpD.rds` |

The pseudobulk object is read from the upstream file and uses the `vSpD` column (`default_cluster = "vSpD"`). `app.R` adds `vSpD_colors` to it from the prepared SpatialExperiment so the enrichment and registration plots use the SpD palette. The prepared dataset is created by `prepare_app_inputs()` and does not contain modeling data. The three symlinks point into `processed-data/05_spe_correct_cluster/20_model_pseudobulk_anno/`; the significant-gene file is written there by the prep script.

## LFF_ERC_Xenium

Xenium explorer using spatialLIBD.

- App: `code/23_spatialLIBD_app_Xenium/app.R`
- Data preparation: `code/21_Xenium/16_xenium_app_prep.R`
- Documentation/assets: `code/23_spatialLIBD_app_Xenium/www/`

| Input | Relative path |
| --- | --- |
| Xenium SpatialExperiment | `code/23_spatialLIBD_app_Xenium/spe_xenium_app.qs2` |
| Spatial-domain pseudobulk object | `code/23_spatialLIBD_app_Xenium/spe_xenium_pseudobulk-xSpD.rds` |
| Spatial-domain modeling results | `code/23_spatialLIBD_app_Xenium/xenium_modeling_results-xSpD.rds` |

The Xenium app calculates its significant-gene table at startup from the pseudobulk object and modeling results; it does not load a separate significant-gene file.

## Export and deployment notes

- The iSEE prep script must be rerun on the cluster to generate the newly added qs2 exports before using the updated app. The final Visium prep script must be rerun to create `spe_ERC_app-vSpD/`; it no longer writes modeling qs2 files.
- The final Visium app relies on symlinks in its app directory. Confirm that the deployment step follows them (see `deploy.R`) before publishing.
- Existing RDS and HDF5 exports are retained where already produced, but the tables list only the formats currently loaded by each app.
- QC Visium and Xenium retain the mixed input formats shown above; they were not converted as part of the iSEE/final Visium qs2 update.
- Paths were checked against the app and preparation scripts. Large data files were not loaded or regenerated.
