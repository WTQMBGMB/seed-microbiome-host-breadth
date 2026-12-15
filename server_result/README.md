# Archived server results / 服务器结果存档

This directory is read-only. The default run copies the required files into
`result/` and skips the corresponding computation. Missing files stop the run
with a pointer to `scripts/server/`. `MANIFEST.tsv` records the source, size,
SHA256, generating step and parameters.

本目录只读。默认运行把所需文件复制到 `result/` 并跳过对应计算；缺失时停止并
指向 `scripts/server/`。`MANIFEST.tsv` 记录来源、大小、SHA256、生成步骤与参数。

## Contents / 内容

| Path | Content | Used by |
|---|---|---|
| `ch1/host_overview_tree.pdf` | Fig1C; manual/iTOL export, no generating code | Ch1 |
| `ch2/beta/bray_dist_{v4,v5_v7,its1}.rds` | per-region Bray-Curtis distances | Ch2, Ch3 |
| `ch2/adonis/{partA_units,partB_pools}.rds` | within-study and per-pool adonis/alpha objects | Ch2 |
| `ch2/mixed_pool_adonis.rds` | mixed-pool adonis2, 1999 permutations, 200 threads | Ch2 |
| `ch2/mixed_pool_raw/` | raw mixed-pool design and adonis outputs | provenance |
| `ch3/asv_ref_silva.nwk` | SILVA 138.2 all-ASV tree (22,845 tips) | Ch3 |
| `ch3/boot_lambda_samples.rds` | 500 species-bootstrap λ samples | Ch3 |
| `ch3/asv_host_phylo/` | mapped-bin Mantel/MRM/sensitivity and 999-permutation null | Ch3 |
| `ch4/gos_hostn_pos_16s_midpoint.nwk` | microbial tree (host breadth ≥ 1) | Ch4 |
| `ch4/Tab_4_tree_{phylosig,generalist_D}.tsv` | λ/K and Fritz–Purvis D statistics | Ch4 |
| `ch4/server_raw/` | build logs and raw phylosig/D tables | provenance |
| `ch4/itol_annotation/` | iTOL annotation for Fig4A | manuscript assembly |

## Archived results

The pipeline reads these files as inputs. Version 2.0.2 provides a 112-genus overview tree and recomputed Figure S6 results. See the repository README for rebuild options. Figure 4A uses iTOL annotations.
