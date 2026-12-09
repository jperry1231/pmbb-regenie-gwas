# Running GWAS in PMBB using REGENIE (autosomes)

A step-by-step pipeline for a binary-trait GWAS with REGENIE on the Penn Medicine BioBank (PMBB) Release 4.0 imputed data, for the EUR and AFR ancestry groups. This version covers the autosomes only; a separate document adds chromosome X.

> **PMBB data access is required to run this pipeline.** This repository contains no PMBB data, sample IDs or sample counts. It is not an official PMBB product.

Adapted for PMBB from a REGENIE GWAS pipeline by Dr. Christal Davis.

## How to use this document

- Run every command from one working folder (for example, `/path/to/working_folder`), on a compute node.
- Work through the steps in order, copying each code block. Blocks introduced with "Create *filename*" are scripts: save them under that name before running them.
- Jobs are submitted with LSF (`bsub`) on the PMBB HPC. Adjust queues, memory and threads for your account if needed.
- Each step ends with checks. Rather than fixed numbers, the checks say what each output should match (for example, another file's line count), since counts change between PMBB releases. Keep the counts the logs report: you will need them for your methods section.

### Software

| Tool | Version used | Set in scripts as |
|---|---|---|
| plink2 | 2.0 (20240804 build) | `PLINK2=/appl/plink2-20240804/plink2` (from `module load plink/2.0-20240804; which plink2`) |
| REGENIE | v4.1 | `REGENIE=/path/to/regenie` (**edit this** in steps 5 and 7) |
| bcftools | 1.21 | `module load bcftools/1.21` |
| R | 4.5, with `data.table` and `qqman` | `module load R/4.5` |

You also need an rsID lookup table for step 8b (format described there).

### PMBB files used

Root: `/project/pmbb_all/PMBB-Release-2026-4.0/Imputed`

- Imputed PGEN chunks: `chunked_pgen_files/`
- Sites-only VCFs: `chunked_pVCF_sites_only/`
- Chunk manifest: `metadata/imputed_variant_chunked_input_manifest.tsv` (one row per chunk, autosomal and chrX)
- Ancestry PCs: `PCA/by_ancestry/`

Several checks below compare against the number of chunks in the manifest. Count them once:

```sh
MANIFEST=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/metadata/imputed_variant_chunked_input_manifest.tsv
awk '$1 ~ /^[0-9]+$/' ${MANIFEST} | wc -l                     # all chunks
awk '$1 ~ /^[0-9]+$/ && $2 != "chrX"' ${MANIFEST} | wc -l     # autosomal chunks
```

## 1. Create lists of each ancestry group

IDs come from the `person_id` column of that ancestry group's PCA eigenvectors file. Each list is one column of IIDs with no header, because PMBB `.psam` files have no FID.

*PMBB's `.psam` files have no sex, so a chrX analysis needs genetic sex added (see the chrX document).*

Start R:

```sh
module load R/4.5
R
```

Then, in R:

```r
library(data.table)
anc <- "EUR"   # repeat for AFR
pc_path <- paste0("/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/PCA/by_ancestry/",
                  "PMBB-Release-2026-4.0_genetic_imputed.no1KG.eigenvectors.", anc, ".tsv")
pcs <- fread(pc_path, sep = "\t", colClasses = c(person_id = "character"))
fwrite(pcs[, .(person_id)], paste0(anc, ".list"), col.names = FALSE)
```

Check with `wc -l EUR.list AFR.list`: each list should have one line per person in its eigenvectors file. The lists come from the imputed PCA files, so they can be slightly smaller than PMBB's published ancestry totals.

## 2. Perform QC for each ancestry group (step 1 genotype input)

PMBB has no single genotype dataset that covers everyone: the GSA and GxS genotyping platforms share relatively few variants. So the step 1 SNPs are built from the imputed data:

- Keep only very well-imputed variants.
- Split by ancestry.
- QC within each group, with a heterozygosity check and, for AFR, LD pruning.

### 2a. Make a list of high-quality imputed variants (shared by all ancestry groups)

Keeps autosomal variants with R2 > 0.99 and WEIGHTED_R2 > 0.99 (both, so quality is high under either way of averaging across imputation batches). This loops through every sites-only file, so it takes a while.

```sh
mkdir -p step1_input
module load bcftools/1.21
SITES=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/chunked_pVCF_sites_only

> step1_input/r2w_99.snplist
for f in ${SITES}/*.vcf.gz; do
  bcftools query -i 'CHROM!="chrX" && INFO/R2>0.99 && INFO/WEIGHTED_R2>0.99' \
    -f '%ID\n' "$f" >> step1_input/r2w_99.snplist
done

wc -l step1_input/r2w_99.snplist
```

*chrX: a chrX variant list would be made here (see the chrX document).*

### 2b. Pull the high-quality variants from each chunk (per ancestry group)

This extracts the high-quality imputed variants for one ancestry group from each autosomal chunk as `.bed` files. `--maf` and `--mac` are applied here only to make the files smaller (they're applied again after merging).

Create `extract_step1_chunks.sh`:

```sh
#!/bin/bash

#define path to plink2 (from: module load plink/2.0-20240804; which plink2)
PLINK2=/appl/plink2-20240804/plink2

#define directory containing PGEN files, file prefix, and chunk manifest
PGEN_DIR=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/chunked_pgen_files
PREFIX=PMBB-Release-2026-4.0_genetic_imputed
MANIFEST=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/metadata/imputed_variant_chunked_input_manifest.tsv

# ancestry group and variant list
ANC=EUR
SNPLIST=step1_input/r2w_99.snplist
OUT_DIR=step1_input/${ANC}_chunks
mkdir -p ${OUT_DIR}

while read -r CHUNK_INDEX CHRID CHR_CHUNK START STOP NVAR; do

# skip the header row
[ "$CHUNK_INDEX" = "chunk_index" ] && continue

# autosomes only (chrX option: a separate chrX track would branch here)
[ "$CHRID" = "chrX" ] && continue

# to test a single chunk first, uncomment the next line (925 is a mid-chr22 chunk)
# [ "$CHUNK_INDEX" != "925" ] && continue

# construct input and output file names
CHUNK_ID=${CHUNK_INDEX}_${CHRID}_chunk${CHR_CHUNK}_${START}_${STOP}
PFILE=${PGEN_DIR}/${PREFIX}.${CHUNK_ID}
OUT_FILE=${OUT_DIR}/${ANC}_${CHUNK_ID}

# construct the command
CMD="${PLINK2} \
--pfile ${PFILE} \
--keep ${ANC}.list \
--extract ${SNPLIST} \
--maf 0.01 \
--mac 50 \
--make-bed \
--out ${OUT_FILE} \
--memory 12000 \
--threads 1"

# < /dev/null stops bsub from reading the manifest that the loop is reading
bsub -q rhel9 -n 1 -M 16000 -R "rusage[mem=16000]" -o ${OUT_FILE}.log -e ${OUT_FILE}.error "${CMD}" < /dev/null

done < ${MANIFEST}
```

Submit, then repeat with `ANC=AFR`:

```sh
chmod +x extract_step1_chunks.sh
./extract_step1_chunks.sh
```

Once all jobs are done, check that every chunk finished:

```sh
ls step1_input/EUR_chunks/*.bed | wc -l                        # should equal the number of autosomal chunks
cat step1_input/EUR_chunks/*.error                             # should print nothing
grep -L "Successfully completed" step1_input/EUR_chunks/*.log  # lists any chunk that didn't finish
```

### 2c. Merge the chunks into one file per ancestry group

This merges the autosomal chunk files into one `.bed` (`00_{ANC}_merged`), which the QC below starts from. Run it for EUR, then AFR.

Make the merge list and check the chunks:

```sh
ANC=EUR
MANIFEST=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/metadata/imputed_variant_chunked_input_manifest.tsv

# merge list in chunk order, built from the manifest (skips a header row and chrX)
awk -v anc=${ANC} '$1 ~ /^[0-9]+$/ && $2 != "chrX" {print "step1_input/" anc "_chunks/" anc "_" $1 "_" $2 "_chunk" $3 "_" $4 "_" $5}' ${MANIFEST} > step1_input/${ANC}_mergelist.txt
wc -l step1_input/${ANC}_mergelist.txt                              # should equal the number of autosomal chunks

# total variants across chunks, and any variant appearing in more than one chunk
cat step1_input/${ANC}_chunks/*.bim | wc -l
cut -f2 step1_input/${ANC}_chunks/*.bim | sort | uniq -d | wc -l    # should be 0
```

Create `merge_step1_chunks.sh`:

```sh
#!/bin/bash

#define path to plink2 (from: module load plink/2.0-20240804)
PLINK2=/appl/plink2-20240804/plink2

# ancestry group
ANC=EUR

OUT_FILE=step1_input/00_${ANC}_merged

CMD="${PLINK2} \
--pmerge-list step1_input/${ANC}_mergelist.txt bfile \
--make-bed \
--out ${OUT_FILE} \
--memory 30000 \
--threads 4"

bsub -q rhel9 -n 4 -M 32000 -R "rusage[mem=32000]" -o ${OUT_FILE}.log -e ${OUT_FILE}.error "${CMD}"
```

Submit, then repeat with `ANC=AFR`:

```sh
chmod +x merge_step1_chunks.sh
./merge_step1_chunks.sh
```

Once the job is done, check the merged file:

```sh
cat step1_input/00_${ANC}_merged.error      # should print nothing
wc -l step1_input/00_${ANC}_merged.fam      # should equal the lines in ${ANC}.list
wc -l step1_input/00_${ANC}_merged.bim      # should equal the total variants across chunks (above)
```

plink2 also writes temporary `00_{ANC}_merged-merge.*` files. Once the `.bed` checks out, you can delete them.

### 2d. QC within each ancestry group

Only samples with excess heterozygosity are removed.

Create `step1_qc.sh`:

```sh
#!/bin/bash
# Step 1 genotype QC for one ancestry group
# usage: sh step1_qc.sh EUR   (or AFR)
set -e   # stop if any step fails, so later steps never run on a missing file

ANC=$1
PLINK2=/appl/plink2-20240804/plink2
DIR=step1_input
OPTS="--threads 4 --memory 30000"

# 01: sample missingness
${PLINK2} --bfile ${DIR}/00_${ANC}_merged --chr 1-22 --mind 0.05 --make-bed --out ${DIR}/01_${ANC}_mind ${OPTS}

# 02: heterozygosity (autosomes only)
${PLINK2} --bfile ${DIR}/01_${ANC}_mind --chr 1-22 --het --out ${DIR}/02_${ANC}_het ${OPTS}

# flag only samples with excess heterozygosity (F more than 3 SD below the mean), a sign of contamination.
# High-F outliers are kept: in AFR they reflect admixture, and ancestry is handled by PCs and regenie step 1.
awk '
NR==1 {
  for (c=1; c<=NF; c++) { if ($c=="F") fcol=c; if ($c=="IID") icol=c }
  hdr=$1; for (c=2; c<=icol; c++) hdr=hdr "\t" $c
  next
}
{
  id[NR]=$1; for (c=2; c<=icol; c++) id[NR]=id[NR] "\t" $c
  f[NR]=$fcol
  sum+=$fcol
  sumsq+=($fcol)^2
  n++
}
END {
  mean=sum/n
  sd=sqrt((sumsq - (sum^2)/n)/n)
  lower=mean-3*sd
  upper=mean+3*sd
  print hdr
  for (i in f) {
    if (f[i] < lower) print id[i]
  }
}' ${DIR}/02_${ANC}_het.het > ${DIR}/02_${ANC}_het_outliers.txt

# 03: remove heterozygosity outliers
${PLINK2} --bfile ${DIR}/01_${ANC}_mind --remove ${DIR}/02_${ANC}_het_outliers.txt --chr 1-22 --make-bed --out ${DIR}/03_${ANC}_sampleQC ${OPTS}

# 04: variant QC
${PLINK2} --bfile ${DIR}/03_${ANC}_sampleQC --chr 1-22 --geno 0.05 --maf 0.01 --mac 50 --hwe 1e-15 keep-fewhet --make-bed --out ${DIR}/04_${ANC}_variantQC ${OPTS}

# 05: AFR only, LD prune
if [ "${ANC}" = "AFR" ]; then
  ${PLINK2} --bfile ${DIR}/04_AFR_variantQC --indep-pairwise 1000 100 0.9 --out ${DIR}/AFR_step1_ld ${OPTS}
  ${PLINK2} --bfile ${DIR}/04_AFR_variantQC --extract ${DIR}/AFR_step1_ld.prune.in --make-bed --out ${DIR}/05_AFR_LDprune ${OPTS}
fi
```

Submit for each group. `-oo` and `-eo` overwrite old log and error files, so a rerun only shows its own errors:

```sh
bsub -q rhel9 -n 4 -M 32000 -R "rusage[mem=32000]" -oo step1_input/step1_qc_EUR.log -eo step1_input/step1_qc_EUR.error sh step1_qc.sh EUR
bsub -q rhel9 -n 4 -M 32000 -R "rusage[mem=32000]" -oo step1_input/step1_qc_AFR.log -eo step1_input/step1_qc_AFR.error sh step1_qc.sh AFR
```

Once the jobs are done, check each group:

```sh
ANC=EUR
cat step1_input/step1_qc_${ANC}.error                          # should print nothing
grep -h -E "removed|remaining" step1_input/0[1-5]_${ANC}*.log    # what each step removed
tail -n +2 step1_input/02_${ANC}_het_outliers.txt | wc -l       # heterozygosity outliers
wc -l step1_input/04_${ANC}_variantQC.fam step1_input/04_${ANC}_variantQC.bim
wc -l step1_input/05_AFR_LDprune.bim                            # AFR only
```

The people and variants left should match what the logs report after each step. Record the outliers removed and the final people and variant counts for each group.

**Step 1 genotype file: EUR uses `04_EUR_variantQC`; AFR uses `05_AFR_LDprune`.**

Set FID = IID in the step 1 `.fam` files (regenie matches people on FID and IID, and the covariate and phenotype files use FID = IID).

```sh
for f in step1_input/04_EUR_variantQC step1_input/05_AFR_LDprune; do
  cp ${f}.fam ${f}.fam.bak
  awk 'BEGIN {OFS="\t"} {$1=$2; print}' ${f}.fam.bak > ${f}.fam
done
awk '$1 != $2' step1_input/04_EUR_variantQC.fam step1_input/05_AFR_LDprune.fam | wc -l   # should be 0
```

*chrX: a QC'd chrX set would be merged into the step 1 file here (see the chrX document).*

## 3. Create covariates file for each ancestry group

Covariates are age, sex, age×sex, age², age²×sex, genotyping batch and 10 within-ancestry PCs. Regenie needs FID and IID as the first two columns, and missing values written as NA. Anyone with a missing covariate is dropped from the analysis.

- Sex is coded male = 0, female = 1.
- Batch (1/2/3) is passed to regenie with `--catCovarList batch`, so it is treated as categorical.

Create `build_regenie_covar.R`:

```r
library(data.table)

# ---- Settings (edit these) ----
anc <- "EUR"   # ancestry group: EUR or AFR

# labels used in sequenced_gender (check with the table printed below)
male_label   <- "Male"
female_label <- "Female"

# ---- Paths ----
pc_path  <- paste0("/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/PCA/by_ancestry/",
                   "PMBB-Release-2026-4.0_genetic_imputed.no1KG.eigenvectors.", anc, ".tsv")
cov_path <- "/project/pmbb_all/PMBB-Release-2026-4.0/Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_covariates.txt"

pc_in  <- paste0("imputed_PC_", anc, 1:10)
pc_out <- paste0("pc", 1:10)

# ---- Covariates file ----
pcs <- fread(pc_path, sep = "\t", colClasses = c(person_id = "character"))
pcs <- pcs[, c("person_id", pc_in), with = FALSE]

cov <- fread(cov_path, sep = "\t",
             select = c("person_id", "sample_age", "sequenced_gender", "batch"),
             colClasses = c(person_id = "character", batch = "character"))

# batch stays 1/2/3; regenie treats it as categorical via --catCovarList batch
cov[, batch := ifelse(is.na(batch) | batch == "", NA, batch)]

covar <- merge(pcs, cov, by = "person_id")
setnames(covar,
         c("person_id", "sample_age", "sequenced_gender", pc_in),
         c("IID", "age", "gender", pc_out))

# sex as 0/1 (male = 0, female = 1) and the age-sex terms
covar[, sex := ifelse(gender == male_label, 0L, ifelse(gender == female_label, 1L, NA_integer_))]
covar[, age_sex  := age * sex]
covar[, age2     := age^2]
covar[, age2_sex := age2 * sex]

# regenie needs FID; FID = IID (matches the step 1 .fam)
covar[, FID := IID]

out_cols <- c("FID", "IID", "age", "sex", "age_sex", "age2", "age2_sex", "batch", pc_out)
fwrite(covar[, ..out_cols], paste0(anc, "_covar.txt"), sep = "\t", quote = FALSE, na = "NA")

cat("People in", paste0(anc, "_covar.txt:"), nrow(covar), "\n")
cat("Values of gender:\n"); print(table(covar$gender, useNA = "ifany"))
cat("Missing sex after recoding:", sum(is.na(covar$sex)), "\n")
cat("Missing age:", sum(is.na(covar$age)), "\n")
cat("Values of batch:\n"); print(table(covar$batch, useNA = "ifany"))
```

Run for EUR, then set `anc <- "AFR"` and run again. Checks:

- The number of people should equal the lines in that group's `.list`. The file covers the whole ancestry list (regenie uses only people who are also in the step 1 `.bed`).
- Missing sex after recoding should be 0. If it isn't, check `male_label` and `female_label` against the printed table of gender values.
- A few people may be missing age; regenie drops them.
- Batch should show 1, 2 and 3.

Note: some batches can be small within an ancestry group (AFR batch 2 in particular). Once a phenotype is defined, check how many cases fall in each batch.

## 4. Create phenotype file

One phenotype file covers all ancestry groups (regenie only uses people who are also in that group's genotype and covariate files). Binary traits are coded 0 = control, 1 = case, and NA = missing.

**Example: alcoholic liver disease (ALD).** Codes are matched exactly against `condition_source_value`, so list every subcode, with the decimal point.

Create `build_regenie_pheno.R`:

```r
library(data.table)

# ---- Settings (edit these) ----
pheno_name <- "ald"
pheno_file <- "ald_pheno.txt"
# Phenotype definition (alcohol-specific liver disease codes)
pheno_codes <- c(
  # ICD-10: K70 alcoholic liver disease
  "K70", "K70.0", "K70.1", "K70.10", "K70.11", "K70.2", "K70.3", "K70.30", "K70.31",
  "K70.4", "K70.40", "K70.41", "K70.9",
  # ICD-9: alcoholic liver disease only (571.0-571.3; the rest of 571 is non-alcoholic)
  "571.0", "571.1", "571.2", "571.3"
)

# ---- Paths ----
cov_path  <- "/project/pmbb_all/PMBB-Release-2026-4.0/Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_covariates.txt"
cond_path <- "/project/pmbb_all/PMBB-Release-2026-4.0/Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_condition_occurrence.txt"

# ---- Phenotype file ----
cond <- fread(cond_path, sep = "\t", colClasses = "character",
              select = c("person_id", "condition_source_value"))
cond[, code := toupper(trimws(condition_source_value))]

# cases: at least one record matching a listed code (change definition as needed)
cases <- unique(cond[code %in% pheno_codes, person_id])

# controls: everyone else in the phenotype covariates file (change definition as needed)
all_ids <- unique(fread(cov_path, sep = "\t", select = "person_id",
                        colClasses = "character")$person_id)

pheno <- data.table(FID = all_ids, IID = all_ids)   # regenie needs FID, FID = IID
pheno[, (pheno_name) := as.integer(IID %in% cases)]
fwrite(pheno, pheno_file, sep = "\t", quote = FALSE, na = "NA")

cat("Listed codes not found in data:",
    paste(setdiff(pheno_codes, unique(cond$code)), collapse = ", "), "\n")
print(table(pheno[[pheno_name]]))

# cases and controls within each ancestry group, by batch
for (anc in c("EUR", "AFR")) {
  ids   <- fread(paste0(anc, ".list"), header = FALSE, colClasses = "character")$V1
  covar <- fread(paste0(anc, "_covar.txt"), colClasses = c(FID = "character", IID = "character"))
  sub   <- merge(pheno[IID %in% ids], covar[, .(IID, batch)], by = "IID")
  cat("\n", anc, "\n"); print(table(case = sub[[pheno_name]], batch = sub$batch))
}
```

Run it from the working folder; it needs `EUR.list`, `AFR.list` and the covariate files from step 3.

Checks:

- "Listed codes not found in data" should list only codes PMBB doesn't record, e.g., parent codes such as K70 when only subcodes are used.
- If a group has few cases, very rare variants have only a few copies among cases, which makes their estimates unstable. Firth (step 7) keeps these tests calibrated, and step 8 flags variants expected to have fewer than 10 minor-allele copies in cases.
- Separately, a batch with zero or almost zero cases in a group can stop the batch covariate from being estimated; small but nonzero counts are fine. If regenie reports a convergence problem, merge batches 2 and 3 (both GxS).

## 5. Run regenie step 1

Set the path to regenie and the phenotype file and columns at the top of the script.

Create `submit_regenie_step_1.sh`:

```sh
#!/bin/bash
# Regenie step 1 for one ancestry group
# usage: sh submit_regenie_step_1.sh EUR   (or AFR)

ANC=$1
REGENIE=/path/to/regenie   # edit: path to your regenie v4.1 executable

# phenotype file and columns (edit for each phenotype)
PHENO_FILE=ald_pheno.txt
PHENO_COLS=ald

# step 1 genotype file from step 2 of this pipeline (AFR uses the LD-pruned file)
if [ "${ANC}" = "AFR" ]; then
  BED=step1_input/05_AFR_LDprune
else
  BED=step1_input/04_${ANC}_variantQC
fi

${REGENIE} \
--step 1 \
--bt --loocv --write-null-firth \
--bed ${BED} \
--covarFile ${ANC}_covar.txt \
--covarColList age,sex,age_sex,age2,age2_sex,pc{1:10} \
--catCovarList batch \
--phenoFile ${PHENO_FILE} \
--phenoColList ${PHENO_COLS} \
--bsize 1000 \
--threads 16 \
--out step1_results/${ANC}
```

Submit each group. The two jobs write separate files, so they can run at the same time.

```sh
mkdir -p step1_results
bsub -q rhel9 -n 16 -M 40000 -R "rusage[mem=40000] span[hosts=1]" -oo step1_results/step1_EUR.lsf.log -eo step1_results/step1_EUR.error sh submit_regenie_step_1.sh EUR
bsub -q rhel9 -n 16 -M 40000 -R "rusage[mem=40000] span[hosts=1]" -oo step1_results/step1_AFR.lsf.log -eo step1_results/step1_AFR.error sh submit_regenie_step_1.sh AFR
```

Checks:

```sh
cat step1_results/step1_EUR.error                                  # should print nothing
grep -i -E "individuals|variants|warning|error" step1_results/EUR.log
ls step1_results/*_pred.list step1_results/*_firth.list
```

- People used should equal the step 1 `.fam` count, minus anyone missing a covariate or the phenotype.
- Variants should equal the step 1 `.bim` count.
- Each group gets `{ANC}_pred.list`, `{ANC}_1.loco`, `{ANC}_firth.list` and `{ANC}_1.firth`.

Run step 2 from the same folder.

## 6. Get lists of QC'd imputed variants for step 2 (each ancestry group)

One variant list per chunk, for each ancestry group. The lists don't depend on the phenotype, and can be reused for every phenotype. Filters within the ancestry group: MAF ≥ 0.01, MAC ≥ 50, and imputation R² ≥ 0.8.

- R² is computed within the ancestry group with plink2's `--mach-r2-filter`. This measures ancestry-specific R², which PMBB doesn't provide; PMBB's WEIGHTED_R2 is cohort-wide. In a test chunk, the two filters agreed on nearly all variants in EUR and AFR.
- `--mac 50` has no effect in EUR or AFR, but matters for groups under 2,500 people (50 copies at MAF 0.01 needs at least 2,500 people).

Create `qc_imputed_data.sh`:

```sh
#!/bin/bash
# QC'd imputed variant lists for regenie step 2
# usage: sh qc_imputed_data.sh EUR   (or AFR) -- run directly, submits one job per chunk

ANC=$1

#define path to plink2
PLINK2=/appl/plink2-20240804/plink2

#define directory containing PGEN files, file prefix, and chunk manifest
PGEN_DIR=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/chunked_pgen_files
PREFIX=PMBB-Release-2026-4.0_genetic_imputed
MANIFEST=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/metadata/imputed_variant_chunked_input_manifest.tsv

OUT_DIR=qc_pass_imputed/${ANC}
mkdir -p ${OUT_DIR}

while read -r CHUNK_INDEX CHRID CHR_CHUNK START STOP NVAR; do

# skip the header row
[ "$CHUNK_INDEX" = "chunk_index" ] && continue

# autosomes only (chrX chunks would need their own QC here)
[ "$CHRID" = "chrX" ] && continue

# to test a single chunk first, uncomment the next line (925 is a mid-chr22 chunk)
# [ "$CHUNK_INDEX" != "925" ] && continue

# construct input and output file names
CHUNK_ID=${CHUNK_INDEX}_${CHRID}_chunk${CHR_CHUNK}_${START}_${STOP}
PFILE=${PGEN_DIR}/${PREFIX}.${CHUNK_ID}
OUT_FILE=${OUT_DIR}/qc_pass_imputed_${ANC}_${CHUNK_ID}

# construct the command
CMD="${PLINK2} \
--pfile ${PFILE} \
--keep ${ANC}.list \
--maf 0.01 \
--mac 50 \
--mach-r2-filter 0.8 \
--write-snplist --write-samples --no-id-header \
--out ${OUT_FILE} \
--memory 12000 \
--threads 1"

bsub -q rhel9 -n 1 -M 16000 -R "rusage[mem=16000]" -oo ${OUT_FILE}.lsf.log -eo ${OUT_FILE}.error "${CMD}" < /dev/null

done < ${MANIFEST}
```

Run for each group, then check once all jobs finish:

```sh
sh qc_imputed_data.sh EUR
sh qc_imputed_data.sh AFR

ANC=EUR
ls qc_pass_imputed/${ANC}/*.snplist | wc -l          # should equal the number of autosomal chunks
cat qc_pass_imputed/${ANC}/*.error                   # should print nothing
cat qc_pass_imputed/${ANC}/*.snplist | wc -l         # total variants for step 2
```

Record the total for each group; step 7e checks the GWAS output against it.

## 7. Run regenie step 2 (GWAS)

### 7a. Keep files

Keep people who have step 1 predictions, from the step 1 `.fam` (FID IID). The ancestry lists have IID only, and regenie needs both.

```sh
for ANC in EUR AFR; do
  if [ "${ANC}" = "AFR" ]; then FAM=step1_input/05_AFR_LDprune.fam; else FAM=step1_input/04_${ANC}_variantQC.fam; fi
  cut -f1,2 ${FAM} > ${ANC}_step1.keep
  wc -l ${ANC}_step1.keep        # should equal the lines in the step 1 .fam
done
```

### 7b. Link folder with corrected .psam files

Regenie requires a `.psam` header that starts with `#FID`, but PMBB's imputed `.psam` files start with `#IID` (columns `#IID SEX`). `step2_input/pgen_links/` links each chunk's `.pgen` and `.pvar` to PMBB's files, and its `.psam` to a fixed copy with FID added. PMBB's `.psam` files can come in more than one version with the same people in a different order, so one fixed copy is made per version and each chunk links to the one it's built from.

```sh
PGEN_DIR=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/chunked_pgen_files
PREFIX=PMBB-Release-2026-4.0_genetic_imputed
LINK_DIR=step2_input/pgen_links
mkdir -p ${LINK_DIR}

for f in ${PGEN_DIR}/${PREFIX}.*.pgen; do
  base=$(basename ${f} .pgen)

  # one corrected .psam (FID = IID added in front) per distinct PMBB .psam
  h=$(md5sum ${PGEN_DIR}/${base}.psam | cut -c1-32)
  fixed=${LINK_DIR}/fixed_${h}.psam
  [ -f ${fixed} ] || awk 'BEGIN {OFS="\t"} NR==1 {$1="IID"; print "#FID", $0; next} {print $1, $0}' ${PGEN_DIR}/${base}.psam > ${fixed}

  # link .pgen and .pvar to PMBB's files, and .psam to the matching corrected version
  ln -sf ${PGEN_DIR}/${base}.pgen ${LINK_DIR}/${base}.pgen
  ln -sf ${PGEN_DIR}/${base}.pvar ${LINK_DIR}/${base}.pvar
  ln -sf $(pwd)/${fixed} ${LINK_DIR}/${base}.psam
done

ls ${LINK_DIR}/fixed_*.psam | wc -l        # one per distinct PMBB .psam version
head -1 ${LINK_DIR}/fixed_*.psam           # each should read: #FID  IID  SEX
ls ${LINK_DIR}/*.pgen | wc -l              # should equal the number of chunks in the manifest (all, including chrX)
```

### 7c. Create the step 2 script

Create `run_regenie_step2.sh`:

```sh
#!/bin/bash
# Regenie step 2 for one ancestry group: one job per imputed chunk
# usage: sh run_regenie_step2.sh EUR   (or AFR) -- run directly; it submits one job per chunk

ANC=$1
REGENIE=/path/to/regenie   # edit: path to your regenie v4.1 executable

# phenotype file and columns (must match step 1)
PHENO_FILE=ald_pheno.txt
PHENO_COLS=ald

# link folder from step 7b (PMBB .pgen/.pvar plus corrected .psam), file prefix, and chunk manifest
PGEN_DIR=step2_input/pgen_links
PREFIX=PMBB-Release-2026-4.0_genetic_imputed
MANIFEST=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/metadata/imputed_variant_chunked_input_manifest.tsv

OUT_DIR=step2_results/${ANC}
mkdir -p ${OUT_DIR}

while read -r CHUNK_INDEX CHRID CHR_CHUNK START STOP NVAR; do

# skip the header row
[ "$CHUNK_INDEX" = "chunk_index" ] && continue

# autosomes only (chrX option: chrX chunks would run here)
[ "$CHRID" = "chrX" ] && continue

# to test a single chunk first, uncomment the next line (925 is a mid-chr22 chunk)
# [ "$CHUNK_INDEX" != "925" ] && continue

# construct input file names
CHUNK_ID=${CHUNK_INDEX}_${CHRID}_chunk${CHR_CHUNK}_${START}_${STOP}
PFILE=${PGEN_DIR}/${PREFIX}.${CHUNK_ID}
SNPLIST=qc_pass_imputed/${ANC}/qc_pass_imputed_${ANC}_${CHUNK_ID}.snplist

# construct output file name (regenie adds _{phenotype}.regenie)
OUT_FILE=${OUT_DIR}/${ANC}_${CHUNK_ID}

# construct the command
CMD="${REGENIE} \
--step 2 \
--bt --firth --approx --firth-se \
--use-null-firth step1_results/${ANC}_firth.list \
--pgen ${PFILE} \
--extract ${SNPLIST} \
--keep ${ANC}_step1.keep \
--covarFile ${ANC}_covar.txt \
--covarColList age,sex,age_sex,age2,age2_sex,pc{1:10} \
--catCovarList batch \
--phenoFile ${PHENO_FILE} \
--phenoColList ${PHENO_COLS} \
--bsize 400 \
--af-cc \
--print-pheno \
--threads 4 \
--pred step1_results/${ANC}_pred.list \
--out ${OUT_FILE}"

bsub -q rhel9 -n 4 -M 20000 -R "rusage[mem=20000] span[hosts=1]" -oo ${OUT_FILE}.lsf.log -eo ${OUT_FILE}.error "${CMD}" < /dev/null

done < ${MANIFEST}
```

### 7d. Test one chunk, then run all chunks

Test chunk 925 first (uncomment its line), for EUR and then AFR. Check that the `.error` file is empty and that the log shows the expected counts. Then comment the line back out and run all chunks:

```sh
grep -i -E "individuals|samples|variants|warning|error" step2_results/EUR/EUR_925_*.log
# chunk 925 expected: variants tested = lines in qc_pass_imputed/EUR/qc_pass_imputed_EUR_925_*.snplist;
# people used = the number used in regenie step 1 (step 5)

sh run_regenie_step2.sh EUR
sh run_regenie_step2.sh AFR
```

### 7e. Check the output

Once all jobs finish, check each group:

```sh
ANC=EUR
ls step2_results/${ANC}/*_ald.regenie | wc -l                      # should equal the number of autosomal chunks
cat step2_results/${ANC}/*.error | head                            # should print nothing
grep -L "Successfully completed" step2_results/${ANC}/*.lsf.log    # lists any job that didn't finish
awk 'FNR > 1' step2_results/${ANC}/*_ald.regenie | wc -l           # should equal the step 6 total
```

Run step 2 from the same folder as step 1!

## 8. Combine, annotate and check the GWAS results (each ancestry group)

### 8a. Merge and sort

Every copy of a duplicated variant ID is dropped. A variant can be duplicated when it spans a chunk boundary (e.g., a deletion), and the two copies are not guaranteed to have identical genotype data, so neither copy is kept.

```sh
for ANC in EUR AFR; do
  PHENO=ald
  OUT=step2_results/${ANC}_${PHENO}_merged.regenie

  # merge: keep one header, skip any "##" lines
  awk '/^##/ {next} $1=="CHROM" {if (seen++) next} {print}' step2_results/${ANC}/${ANC}_*_${PHENO}.regenie > ${OUT}.unsorted

  # sort by chromosome, then position
  (head -n 1 ${OUT}.unsorted && tail -n +2 ${OUT}.unsorted | sort -T . -S 8G -k1,1V -k2,2n) > ${OUT}.sorted

  # drop every copy of any variant ID that appears more than once
  awk 'NR == FNR { if (FNR > 1) n[$3]++; next } FNR == 1 || n[$3] == 1' ${OUT}.sorted ${OUT}.sorted > ${OUT}
  rm ${OUT}.unsorted ${OUT}.sorted

  wc -l ${OUT}                                            # variants tested + 1 header line
  awk '$NF ~ /TEST_FAIL/' ${OUT} | wc -l                  # failed tests (expect 0 or few)
done
```

### 8b. Add rsIDs

This step needs a lookup table that maps PMBB variant IDs to dbSNP rsIDs (GRCh38; the original analysis used dbSNP build 157). The code expects one gzipped, tab-separated file per chromosome, named `pmbb_imputed_rsid_lookup_chr*.txt.gz`, with the PMBB variant ID in column 1 and the rsID in column 2. If column 2 lists several rsIDs separated by commas, the first is used. This repository doesn't include code to build the lookup.

This holds every variant ID in memory, so run it on a compute node with about 32 GB.

```sh
LOOKUP_DIR=/path/to/rsid_lookup   # edit: folder with the pmbb_imputed_rsid_lookup_chr*.txt.gz files
for ANC in EUR AFR; do
  PHENO=ald
  GWAS=step2_results/${ANC}_${PHENO}_merged.regenie
  awk 'BEGIN { print "ID\tSNP" }
       NR == FNR { if (FNR > 1) keep[$3]; next }
       ($1 in keep) { split($2, a, ","); print $1 "\t" a[1] }' \
      FS=' ' ${GWAS} FS='\t' <(zcat ${LOOKUP_DIR}/pmbb_imputed_rsid_lookup_chr*.txt.gz) \
      > step2_results/${ANC}_${PHENO}_rsids.txt
done
```

### 8c. Format in R

Computes P from regenie's LOG10P, adds rsIDs, and flags variants with fewer than 10 expected minor-allele copies in cases. Flagged variants are kept and marked, not removed, because Firth keeps them calibrated; whether to drop them depends on the analysis plan. Variants without an rsID are dropped. A1 is the effect allele (ALT in PMBB's `.pvar`).

```r
library(data.table)

anc   <- "EUR"   # EUR or AFR
pheno <- "ald"

gwas <- fread(paste0("step2_results/", anc, "_", pheno, "_merged.regenie"))
snps <- fread(paste0("step2_results/", anc, "_", pheno, "_rsids.txt"))

# add rsIDs
gwas <- merge(gwas, snps, by = "ID", all.x = TRUE, sort = FALSE)
gwas[!grepl("^rs", SNP), SNP := NA]

# P from regenie's -log10(P)
gwas[, P := 10^(-LOG10P)]

# expected minor-allele count in cases, from the overall frequency
gwas[, EXP_CASE_MAC := 2 * N_CASES * pmin(A1FREQ, 1 - A1FREQ)]
gwas[, LOW_CASE_MAC := as.integer(EXP_CASE_MAC < 10)]

out <- gwas[, .(CHR = CHROM, POS = GENPOS, ID, A0 = ALLELE0, A1 = ALLELE1,
                A1FREQ, A1FREQ_CASES, A1FREQ_CONTROLS, INFO,
                N, N_CASES, N_CONTROLS, BETA, SE, P, LOG10P,
                EXP_CASE_MAC, LOW_CASE_MAC, SNP)]
setorder(out, CHR, POS)

cat("Variants:", nrow(out), "\n")
cat("Without an rsID:", sum(is.na(out$SNP)), "\n")
cat("Flagged LOW_CASE_MAC:", sum(out$LOW_CASE_MAC), "\n")

# keep only variants with an rsID
out <- out[!is.na(SNP)]
fwrite(out, paste0(anc, "_", pheno, "_GWAS_rsids.txt"), sep = "\t", quote = FALSE, na = "NA")
```

Check: 'Variants' should equal the merged file's line count minus 1, and variants minus 'Without an rsID' should equal the rsID file's line count minus 1. If they don't, look for a duplicated variant ID.

### 8d. Check the results: λGC, QQ plot and Manhattan plot

λGC is computed for all variants and for subsets, so any problem can be traced to a group of variants. Plots are drawn from thinned points to keep the files small.

```r
library(data.table)
library(qqman)

anc   <- "EUR"   # EUR or AFR
pheno <- "ald"

gwas <- fread(paste0(anc, "_", pheno, "_GWAS_rsids.txt"))
maf  <- pmin(gwas$A1FREQ, 1 - gwas$A1FREQ)

# lambda GC from LOG10P
lam <- function(lp) {
  chisq <- qchisq(-lp * log(10), df = 1, lower.tail = FALSE, log.p = TRUE)
  median(chisq, na.rm = TRUE) / qchisq(0.5, df = 1)
}
res <- data.table(
  set    = c("all", "MAF >= 0.05", "MAF 0.01-0.05", "not flagged", "LOW_CASE_MAC flagged"),
  n      = c(nrow(gwas), sum(maf >= 0.05), sum(maf < 0.05), sum(gwas$LOW_CASE_MAC == 0), sum(gwas$LOW_CASE_MAC == 1)),
  lambda = c(lam(gwas$LOG10P), lam(gwas$LOG10P[maf >= 0.05]), lam(gwas$LOG10P[maf < 0.05]),
             lam(gwas$LOG10P[gwas$LOW_CASE_MAC == 0]), lam(gwas$LOG10P[gwas$LOW_CASE_MAC == 1])))
print(res)

# lambda scaled to 1,000 cases and 1,000 controls
ncase <- median(gwas$N_CASES); nctrl <- median(gwas$N_CONTROLS)
cat("lambda_1000:", round(1 + (res$lambda[1] - 1) * (1/ncase + 1/nctrl) * 500, 3), "\n")

gws <- gwas$LOG10P > -log10(5e-8)
cat("Genome-wide significant (P < 5e-8):", sum(gws), "  of which LOW_CASE_MAC:", sum(gws & gwas$LOW_CASE_MAC == 1), "\n")

# QQ plot: computed on all variants, only visually distinct points are drawn
obs  <- sort(gwas$LOG10P, decreasing = TRUE)
expd <- -log10(ppoints(length(obs)))
keep <- !duplicated(cbind(round(expd, 2), round(obs, 2)))
png(paste0(anc, "_", pheno, "_QQ.png"), width = 800, height = 800)
plot(expd[keep], obs[keep], pch = 20, cex = 0.6,
     xlab = "Expected -log10(P)", ylab = "Observed -log10(P)",
     main = paste0(anc, " ", pheno, "  (lambda = ", round(res$lambda[1], 3), ")"))
abline(0, 1, col = "red")
dev.off()

# Manhattan plot: all variants with P < 0.01, plus a random 5% of the rest (thinning is only for drawing)
set.seed(1)
plot_dat <- gwas[LOG10P > 2 | runif(.N) < 0.05]
png(paste0(anc, "_", pheno, "_Manhattan.png"), width = 1600, height = 800)
manhattan(plot_dat, chr = "CHR", bp = "POS", p = "P", snp = "SNP",
          main = paste0(anc, " ", pheno, " Manhattan"))
dev.off()
```

To list the genome-wide significant variants from the shell:

```sh
F=EUR_ald_GWAS_rsids.txt
awk -F'\t' 'NR > 1 && $16 > 7.30103 {print $1}' ${F} | sort -n | uniq -c        # hits per chromosome
awk -F'\t' 'NR > 1 && $16 > 7.30103' ${F} | sort -t$'\t' -k16,16gr | head -10 | cut -f1,2,13,16,19
```
