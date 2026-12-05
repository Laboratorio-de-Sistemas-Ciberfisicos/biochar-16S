# biochar-16S

Reproducible R pipeline for 16S rRNA gene (V3–V4) amplicon analysis of anaerobic digestion
communities under two temperature regimes and five biochar doses (DADA2 + SILVA 138.2).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24877872.svg)](https://doi.org/10.5281/zenodo.24877872)

> **Status of this version (v1.0.0):** code, configuration and sample metadata only.
> Processed data, derived tables and figures will be released in a later version.

## 1. Experimental design
| Item | Value |
|---|---|
| Samples | 20: 2 temperatures (mesophilic 37 °C [TO CONFIRM], thermophilic 55 °C) × 2 stages (initial, final) × 5 biochar doses (0, 1, 5, 10, 15 % of total solids); one DNA sample per condition |
| DNA extraction | MP FastDNA SPIN Kit for Soil |
| Amplicon | 16S rRNA V3–V4, primers 341F `CCTACGGGNGGCWGCAG` / 805R `GACTACHVGGGTATCTAATCC`; Nextera XT v2 indices |
| Sequencing | Core Lab Genomics, Tecnológico de Monterrey; Illumina [TO CONFIRM: MiSeq i100], 2 × 250 cycles; demultiplexed with BCL Convert |
| Raw data | Not included. Accession [TO CONFIRM]. SHA256 of every FASTQ in `data/sources.csv` |
| Reference | SILVA SSU r138.2, DADA2-formatted (`silva_nr99_v138.2_toGenus_trainset.fa`, `silva_v138.2_assignSpecies.fa`; https://zenodo.org/records/14169026). SHA256 in `data/sources.csv` |

Sample code: `[T|M]t[0|f]BCH<dose>` — T = thermophilic, M = mesophilic, t0 = initial, tf = final, BCH = biochar dose (% TS).

## 2. Repository structure
```
biochar-16S/
├─ run_all.R      runs the whole analysis in order
├─ config/        config.R (all paths and parameters), samples_design.csv (only hand-written input)
├─ src/           utils.R, 00_inventory … 06_figures, 99_environment
├─ validation/    inspection and comparison scripts (each writes a PASS/FAIL log with expected values)
├─ data/          sources.csv (SHA256), metadata/samples.csv
└─ docs/          package_versions.csv, sessionInfo.txt, packages.bib
```

## 3. How to reproduce
**Software:** R 4.5.2, Bioconductor 3.22 (exact versions in `docs/package_versions.csv`).
```r
install.packages(c("BiocManager", "vegan", "ggplot2", "gplots", "here", "digest", "pbapply"))
BiocManager::install(version = "3.22")
BiocManager::install(c("dada2", "phyloseq", "Biostrings", "ShortRead"))
```
1. Obtain the FASTQ files and the two SILVA files; verify them against `data/sources.csv`.
2. Set the paths in `config/config.R` (`RAW_RUN_DIR`, `SILVA_TRAIN`, `SILVA_SPECIES`).
3. Open `biochar-16S.Rproj` and run `source("run_all.R")` (~2.5 h on 16 cores / 32 GB RAM).
   Heavy steps save checkpoints in `data/intermediate/` and are skipped on re-runs.

## 4. Processing rules
| Step | Rule | Justification |
|---|---|---|
| Filtering | `trimLeft = 17/21`, `truncLen = 245/245`, `maxEE = 2/2`, `truncQ = 2`, `maxN = 0`, PhiX removed | BCL Convert trims 1–4 nt matching the adapter start (reads 246–250 nt); a longer `truncLen` discards those reads in a taxon-dependent way |
| Error model | `learnErrors` (fixed seed); each substitution curve forced to be non-increasing with quality | Binned quality scores produce a non-monotonic loess fit |
| Denoising | Pseudo-pooling run one sample per core; variants found in ≥ 2 samples are priors for the second pass | Same method as `dada(pool = "pseudo")`, parallelised for Windows |
| Merging | `minOverlap = 12`, `maxMismatch = 0` | — |
| Length filter | 370–435 bp | Archaeal V3–V4 amplicons are shorter than bacterial ones |
| Chimeras | `removeBimeraDenovo(method = "consensus")` | — |
| Taxonomy | Naive Bayesian classifier, SILVA 138.2 (fixed seed); species by exact matching | — |
| Lineage filters | Eukaryota, unassigned phylum, chloroplast and mitochondria removed | Non-target sequences |
| Alpha diversity | Rarefied to the smallest library (fixed seed); Chao1 not reported | DADA2 removes singletons |
| Beta diversity | Bray–Curtis; PERMANOVA (`adonis2`, 9,999 permutations) and `betadisper` | — |

## 5. Limitations
No biological replicates (n = 1 per condition): biochar dose is analysed as a continuous gradient and its effects are exploratory.
Abundances are relative (compositional). Sample-to-library correspondence was transcribed from the laboratory sheet;
index sequences were verified against BCL Convert.

## 6. How to cite
Cortés O., Rivera A., Chairez I., García-García C.E., Buentello-Montoya D.A., Coronado-Apodaca K.G. (2026). *biochar-16S* (v1.0.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.24877873

## 7. License
MIT (see `LICENSE`).