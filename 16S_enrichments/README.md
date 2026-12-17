# 16S rRNA gene amplicon enrichments

| Folder | Experiment | OTU table + metadata used for the figures |
|---|---|---|
| `pH5.5_select_carbon/` | Targeted CAZyme-guided carbon screen | `Enrichment_otu_table_fixed.txt` + `Enrichment_metadata.txt` |
| `carbon_array_Hans_2021/` | Untargeted carbon array, Angelo soil inoculum | `Hans_otu_table_fixed.txt` + `Hans_metadata.txt` |
| `followup_20220916/` | Regrowth and storage follow-ups | `20220916ASVtable.txt` |
| `20250527_figures/` | Figure notebook | `Manuscript_Figures.Rmd` loads datasets 1, 2, 3, and 5 (`otu_table_fixed.txt`, `_2`, `_3`, `_5` and matching metadata). `otu_table_fixed_4.txt` and `metadata_4.txt` are in the folder and are not used by the notebook. |

Raw reads for every sample are in NCBI SRA BioProject PRJNA1555148. `SRA_sample_table_PRJNA1555148.tsv` links SRA sample names to the sample IDs used in these tables (run, 926R inline index, IT index).
