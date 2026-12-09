# PMBB REGENIE GWAS pipeline

Step-by-step pipelines for running a binary-trait genome-wide association study (GWAS) with [REGENIE](https://rgcgithub.github.io/regenie/) on the Penn Medicine BioBank (PMBB) Release 4.0 imputed data, for the EUR and AFR ancestry groups.

> **PMBB data access is required to run these pipelines.** This repository contains code and instructions only: no PMBB data, sample IDs or sample counts. It is not an official PMBB product.

## Which document to use

| Document | Covers | Use it when |
|---|---|---|
| [`autosomes.md`](autosomes.md) | Chromosomes 1–22 | You only need autosomal results |
| [`chrX.md`](chrX.md) | Chromosomes 1–22 and chrX (non-PAR) | You also want chrX results |

Both documents run the whole analysis from start to finish. The chrX version adds genetic sex checks, chrX-specific QC and a chrX step 2, and its step 1 includes chrX, so the two versions produce slightly different samples. Pick one rather than combining them.

## What the pipeline does

1. Builds ancestry lists from PMBB's within-ancestry PCA files.
2. Builds the regenie step 1 genotype set from very well-imputed variants (R2 and WEIGHTED_R2 > 0.99), since PMBB's genotyping platforms share few variants, then runs sample and variant QC within each ancestry group.
3. Builds covariates: age, sex, age×sex, age², age²×sex, genotyping batch and 10 within-ancestry PCs.
4. Builds the phenotype from ICD codes (alcoholic liver disease is the worked example).
5. Runs regenie step 1.
6. Filters imputed variants for step 2 within each ancestry group (MAF ≥ 0.01, MAC ≥ 50, R² ≥ 0.8).
7. Runs regenie step 2 with Firth correction, one job per imputed chunk.
8. Merges results, adds rsIDs, flags variants with low expected case counts, and checks λGC, QQ and Manhattan plots.

Each step ends with checks that compare outputs against each other (for example, one file's line count against another's) instead of fixed numbers, so they still work on later PMBB releases.

## Requirements

- PMBB data access on the PMBB HPC, with LSF (`bsub`) job submission
- plink2 (20240804 build); plink 1.9 for the chrX sex check
- REGENIE v4.1
- bcftools 1.21
- R with `data.table` and `qqman`
- An rsID lookup table for step 8b (format described in the pipeline documents)

## Quick start

1. Open the document you need and work through it in order, from one working folder on a compute node.
2. Copy each code block. Blocks introduced with "Create *filename*" are scripts: save them under that name first.
3. Before running, edit the lines marked `edit`: the path to regenie (`REGENIE=/path/to/regenie`) and the rsID lookup folder (`LOOKUP_DIR=/path/to/rsid_lookup`).
4. For a new phenotype, change the codes and names in step 4, the `PHENO_FILE` and `PHENO_COLS` lines in steps 5 and 7, the `_ald.regenie` file names in the step 7 checks, and `PHENO`/`pheno` in step 8.
5. Test one chunk before submitting all chunks. Each step 2 script has a commented-out line for this.

## Limitations

- Written for PMBB Release 4.0. File paths, column names and chunk numbers may differ in later releases.
- Binary traits only, for the EUR and AFR ancestry groups.
- chrX results cover the non-pseudoautosomal region only, because PMBB's imputed data have no PAR genotypes for genotyping batch 1.
- Job settings (queue, memory, threads) are for the PMBB HPC and may need adjusting.

## Credits

Adapted for PMBB from a REGENIE GWAS pipeline by Dr. Christal Davis.

If you use these pipelines, please cite the tools they rely on:

- **REGENIE:** Mbatchou J, et al. Computationally efficient whole-genome regression for quantitative and binary traits. *Nature Genetics* 53, 1097–1103 (2021).
- **PLINK:** Chang CC, et al. Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience* 4, 7 (2015).
- **bcftools:** Danecek P, et al. Twelve years of SAMtools and BCFtools. *GigaScience* 10, giab008 (2021).
- **qqman:** Turner SD. qqman: an R package for visualizing GWAS results using Q-Q and manhattan plots. *Journal of Open Source Software* 3, 731 (2018).
- **chrX sex-difference filter:** Wang Z, Sun L, Paterson AD. Major sex differences in allele frequencies for X chromosomal variants in both the 1000 Genomes Project and gnomAD. *PLOS Genetics* 18, e1010231 (2022).

## Contact

Questions or problems: open an issue on this repository.
