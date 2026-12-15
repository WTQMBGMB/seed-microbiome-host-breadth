# Data / 输入数据

This directory (about 3.1 GB) is not tracked by Git. Download `seed_meta_v2_data.tar.gz` from
the archived release (Zenodo/OSF), verify its SHA256 against
`manifests/data_download.tsv`, and extract it here. The extraction recreates the
tree below. / 本目录不入 Git；从 Zenodo/OSF 下载压缩包，核对 SHA256 后解压到此处。

## Layout / 目录

```text
data/
├─ filtered_merge/{16S,ITS}/        filtered ASV tables, rep-seqs, taxonomy
├─ filtered_region/{6 regions}/     filtered per-region tables
├─ standard_merge/                  CSS-normalised merged tables (prepared)
├─ standard_region/{6 regions}/     CSS-normalised region tables (prepared)
├─ metadata/                        metadata_16S.txt, metadata_ITS.txt
├─ function_prediction/             BugBase, FAPROTAX2, metaTraits, PICRUSt2 KO
├─ db/                              KO level and PGPG annotation tables
├─ plant_tree/                      TimeTree export and derived host trees
├─ gis/                             Natural Earth 1:110m boundaries + Chinese standard national boundary (Ch1 world map)
├─ manual/                          fixed phylum colour map
└─ precomputed/                     alpha-diversity caches, integrated trait table
```

## Raw vs prepared / 原始与预计算

- **Raw**: `filtered_*`, `metadata/`, `function_prediction/`, `db/`,
  `plant_tree/species_all.nwk`, `gis/`, `manual/`.
- **Prepared**: `standard_*` (CSS tables) and `precomputed/` (alpha caches and
  `taxonomy_16s_traits.txt`). They are shipped for speed and exact reproduction;
  `00_preprocessing.Rmd` and Chapter 5 can regenerate them when absent.
- β distances and Chapter 2 adonis objects are server results and live in
  `server_result/ch2/`, not here.

`MANIFEST.tsv` lists every file with size and SHA256. Files not listed are not
used by the pipeline.

## Host fields in v2.0.2

The original 18-column schema is preserved. The species field holds the analytical host taxon. Host_species is derived during import for species counts only. The four Brassica oleracea varieties remain distinct for analysis. Foeniculum vulgare and Nothofagus obliqua retain the genus-level TimeTree keys available in the source tree. Changes are recorded in metadata/host_taxonomy_corrections.tsv, and plant_tree/genus_representatives.tsv freezes the displayed representatives.
