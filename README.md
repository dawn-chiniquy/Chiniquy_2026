# Chiniquy_2026

Code, OTU/ASV tables and metadata for:

Chiniquy D, Diamond S, Carlson H, Kazakov A, Coleman-Derr D, Northen TR, Banfield JF, Deutschbauer AM. *Metagenome-guided substrate selection enriches Terriglobus, reveals co-occurring taxa, and enables isolation of a novel species.* (in revision)

## Raw data

- 16S rRNA gene amplicon reads and Terriglobus isolate genome reads: NCBI SRA, BioProject [PRJNA1555148](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1555148)
- `16S_enrichments/SRA_sample_table_PRJNA1555148.tsv` maps every SRA sample name to its MiSeq run, plate (926R inline index), well (515F IT index), dataset and treatment, so OTU table column IDs can be matched to SRA records.
- Longitudinal enrichment metagenomes and MAGs: Figshare (DOI to be added)

## Layout

```
16S_enrichments/
  pH5.5_select_carbon/        Targeted carbon screen (Enrichments 2.0): OTU table, metadata, analysis scripts
  carbon_array_Hans_2021/     Untargeted carbon array on Angelo soil: OTU tables, metadata, analysis scripts
  followup_20220916/          Regrowth and storage follow-up: Zotu table and analysis
  20250527_figures/           Figure notebook (Manuscript_Figures.Rmd); loads datasets 1, 2, 3, and 5
metagenome_coreMB/            Longitudinal metagenomes: relative abundance, diversity, core microbiome, network and tree scripts (01 to 09) with input tables in data/
CAZyme/
  scripts/                    CAZyme analysis of soil MAGs
  tables/                     Genome metadata, CAZyme counts and supplementary tables
  tables_core_guild/          Hemicellulose GH counts for the 106 MAG set
```

## Notes

- 16S tables are exact sequence variant (Zotu) or OTU tables from the iTagger/usearch pipeline described in the Methods, not DADA2 ASVs.
- File paths in the scripts are relative. Run each script from the folder it sits in (for `CAZyme/scripts/`, inputs are read from `CAZyme/tables/`). The R Markdown files in `16S_enrichments/` expect their input tables in the same folder.
- MAG FASTA files and large protein/feature tables are not included here because of size; they are deposited with the metagenomes on Figshare.
