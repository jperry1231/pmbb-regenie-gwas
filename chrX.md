# Running GWAS in PMBB using REGENIE (autosomes and chromosome X)

A step-by-step pipeline for a binary-trait GWAS with REGENIE on the Penn Medicine BioBank (PMBB) Release 4.0 imputed data, for the EUR and AFR ancestry groups, covering the autosomes and chromosome X. It is the autosome pipeline with chrX steps added; chrX steps are marked **(chrX)**.

> **PMBB data access is required to run this pipeline.** This repository contains no PMBB data, sample IDs or sample counts. It is not an official PMBB product.

Adapted for PMBB from a REGENIE GWAS pipeline by Dr. Christal Davis.

**chrX coverage.** chrX results cover the non-pseudoautosomal (non-PAR) region only: PMBB's imputed data have no PAR genotypes for genotyping batch 1 (most EUR and AFR participants), so PAR variants are not analyzed. Including chrX also removes people whose genetic sex doesn't match their recorded sex, so the sample is slightly smaller than in an autosome-only run.

## How to use this document

- Run every command from one working folder (for example, `/path/to/working_folder`), on a compute node.
- Work through the steps in order, copying each code block. Blocks introduced with "Create *filename*" are scripts: save them under that name before running them.
- Jobs are submitted with LSF (`bsub`) on the PMBB HPC. Adjust queues, memory and threads for your account if needed.
- Each step ends with checks. Rather than fixed numbers, the checks say what each output should match (for example, another file's line count), since counts change between PMBB releases. Keep the counts the logs report: you will need them for your methods section.

### Software

| Tool | Version used | Set in scripts as |
|---|---|---|
| plink2 | 2.0 (20240804 build) | `PLINK2=/appl/plink2-20240804/plink2` (from `module load plink/2.0-20240804; which plink2`) |
| plink 1.9 | 1.90 beta 6.18 (sex check only) | `PLINK19=/appl/plink-1.90Beta6.18/plink` |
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
awk '$1 ~ /^[0-9]+$/ && $2 == "chrX"' ${MANIFEST} | wc -l     # chrX chunks
```

## 1. Create lists of each ancestry group

IDs come from the `person_id` column of that ancestry group's PCA eigenvectors file. Each list is one column of IIDs with no header, because PMBB `.psam` files have no FID.

*PMBB's `.psam` files have no sex; for chrX, genetic sex is added in step 2c and checked in step 2d (chrX parts).*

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

#### (chrX) Make a list of high-quality chrX variants

Same filter as for the autosomes (R2 > 0.99 and WEIGHTED_R2 > 0.99), applied to the chrX chunks.

```sh
module load bcftools/1.21
ROOT=/project/pmbb_all/PMBB-Release-2026-4.0
SITES=${ROOT}/Imputed/chunked_pVCF_sites_only
PREFIX=PMBB-Release-2026-4.0_genetic_imputed
MANIFEST=${ROOT}/Imputed/metadata/imputed_variant_chunked_input_manifest.tsv

# chrX chunk IDs from the manifest
awk '$2=="chrX" {print $1"_"$2"_chunk"$3"_"$4"_"$5}' ${MANIFEST} > step1_input/chrX_chunks.txt
wc -l step1_input/chrX_chunks.txt                                   # should equal the number of chrX chunks

# ID and position of chrX variants with R2 and WEIGHTED_R2 > 0.99
> step1_input/r2w_99_chrX.pos
while read id; do
  bcftools query -i 'INFO/R2>0.99 && INFO/WEIGHTED_R2>0.99' -f '%ID\t%POS\n' \
    ${SITES}/${PREFIX}.sites_only.${id}.vcf.gz >> step1_input/r2w_99_chrX.pos
done < step1_input/chrX_chunks.txt
cut -f1 step1_input/r2w_99_chrX.pos > step1_input/r2w_99_chrX.snplist

wc -l step1_input/r2w_99_chrX.snplist                               # total
cut -f1 step1_input/r2w_99_chrX.pos | sort | uniq -d | wc -l        # duplicate IDs, should be 0
# count by region (GRCh38 PARs: PAR1 <= 2,781,479; PAR2 >= 155,701,383)
awk '{ r = ($2 <= 2781479) ? "PAR1" : (($2 >= 155701383) ? "PAR2" : "nonPAR"); n[r]++ }
     END { for (r in n) print r, n[r] }' step1_input/r2w_99_chrX.pos
```

Expected: no duplicate IDs, and the region counts add up to the total. Keep the region counts; step 2c checks against them.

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
 
# autosomes only (chrX chunks are extracted separately)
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

#### (chrX) Extract the chrX variants from each chunk (per ancestry group)

Same as the autosomal extraction above, but only chrX chunks are kept.

Create `extract_step1_chunks_chrX.sh`:

```sh
#!/bin/bash
# chrX: extract the high-quality chrX variants (r2w_99_chrX.snplist) for one ancestry group
# usage: set ANC below, then ./extract_step1_chunks_chrX.sh

#define path to plink2 (from: module load plink/2.0-20240804; which plink2)
PLINK2=/appl/plink2-20240804/plink2

#define directory containing PGEN files, file prefix, and chunk manifest
PGEN_DIR=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/chunked_pgen_files
PREFIX=PMBB-Release-2026-4.0_genetic_imputed
MANIFEST=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/metadata/imputed_variant_chunked_input_manifest.tsv

# ancestry group and variant list
ANC=EUR
SNPLIST=step1_input/r2w_99_chrX.snplist
OUT_DIR=step1_input/${ANC}_chrX_chunks
mkdir -p ${OUT_DIR}

while read -r CHUNK_INDEX CHRID CHR_CHUNK START STOP NVAR; do

# skip the header row
[ "$CHUNK_INDEX" = "chunk_index" ] && continue

# chrX only
[ "$CHRID" != "chrX" ] && continue

# to test a single chunk first, uncomment the next line (956 is a mid-chrX chunk)
# [ "$CHUNK_INDEX" != "956" ] && continue

# construct input and output file names
CHUNK_ID=${CHUNK_INDEX}_${CHRID}_chunk${CHR_CHUNK}_${START}_${STOP}
PFILE=${PGEN_DIR}/${PREFIX}.${CHUNK_ID}
OUT_FILE=${OUT_DIR}/${ANC}_${CHUNK_ID}

# construct the command (no --maf/--mac: sex isn't set yet, and the files are small)
CMD="${PLINK2} \
--pfile ${PFILE} \
--keep ${ANC}.list \
--extract ${SNPLIST} \
--make-bed \
--out ${OUT_FILE} \
--memory 12000 \
--threads 1"

bsub -q rhel9 -n 1 -M 16000 -R "rusage[mem=16000]" -oo ${OUT_FILE}.lsf.log -eo ${OUT_FILE}.error "${CMD}" < /dev/null

done < ${MANIFEST}
```

Submit, then change `ANC` to AFR and submit again.

```sh
chmod +x extract_step1_chunks_chrX.sh 
./extract_step1_chunks_chrX.sh 
```

To test first, uncomment the chunk 956 line. For the test chunk, the log should show the people in that group's `.list`, and every sample reported as ambiguous sex (the `.psam` has no sex yet).

Once all jobs are done, check:

```sh
for ANC in EUR AFR; do
  echo "== ${ANC}"
  ls step1_input/${ANC}_chrX_chunks/*.bed | wc -l                              # should equal the number of chrX chunks
  cat step1_input/${ANC}_chrX_chunks/*.error                                   # should print nothing
  grep -L "Successfully completed" step1_input/${ANC}_chrX_chunks/*.lsf.log    # lists any chunk that didn't finish
  cat step1_input/${ANC}_chrX_chunks/*.bim | wc -l                             # should equal the lines in r2w_99_chrX.snplist
  cut -f2 step1_input/${ANC}_chrX_chunks/*.bim | sort | uniq -d | wc -l        # should be 0
done
```

Expected: every chrX chunk in both groups, the same number of variants in both groups, no duplicates and no errors.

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

#### (chrX) Merge the chrX chunks and add sex

Same merge as the autosomal one above, plus sex is added for everyone from `sequenced_gender` in PMBB's covariate file (1 = male, 2 = female).

```sh
MANIFEST=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/metadata/imputed_variant_chunked_input_manifest.tsv
for ANC in EUR AFR; do
  awk -v anc=${ANC} '$1 ~ /^[0-9]+$/ && $2 == "chrX" {print "step1_input/" anc "_chrX_chunks/" anc "_" $1 "_" $2 "_chunk" $3 "_" $4 "_" $5}' \
    ${MANIFEST} > step1_input/${ANC}_chrX_mergelist.txt
  wc -l step1_input/${ANC}_chrX_mergelist.txt                         # should equal the number of chrX chunks
done
```

Create `merge_step1_chunks_chrX.sh`:

```sh
#!/bin/bash
# chrX: merge the chrX chunk files for one ancestry group

#define path to plink2 (from: module load plink/2.0-20240804)
PLINK2=/appl/plink2-20240804/plink2

# ancestry group
ANC=EUR

OUT_FILE=step1_input/00_${ANC}_chrX_merged

CMD="${PLINK2} \
--pmerge-list step1_input/${ANC}_chrX_mergelist.txt bfile \
--make-bed \
--out ${OUT_FILE} \
--memory 12000 \
--threads 1"

bsub -q rhel9 -n 1 -M 16000 -R "rusage[mem=16000]" -oo ${OUT_FILE}.lsf.log -eo ${OUT_FILE}.error "${CMD}"
```

Submit for EUR, then change `ANC` to AFR and submit again:

```sh
chmod +x merge_step1_chunks_chrX.sh
./merge_step1_chunks_chrX.sh
```

Make the sex file from the covariate file:

```sh
COV=/project/pmbb_all/PMBB-Release-2026-4.0/Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_covariates.txt
awk -F'\t' 'BEGIN { OFS = "\t"; print "#FID", "IID", "SEX" }
  NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "person_id") p = i; if ($i == "sequenced_gender") s = i }; next }
  { sx = ($s == "Male") ? 1 : (($s == "Female") ? 2 : 0); print $p, $p, sx }' ${COV} > step1_input/sex_sequenced.txt
head -3 step1_input/sex_sequenced.txt
cut -f3 step1_input/sex_sequenced.txt | sort | uniq -c
```

Once the merge jobs are done, set FID = IID and add sex (run on a compute node):

```sh
for ANC in EUR AFR; do
  echo "== ${ANC}"
  cat step1_input/00_${ANC}_chrX_merged.error                                  # should print nothing
  wc -l step1_input/00_${ANC}_chrX_merged.fam step1_input/00_${ANC}_chrX_merged.bim

  # FID = IID (keep a backup)
  cp step1_input/00_${ANC}_chrX_merged.fam step1_input/00_${ANC}_chrX_merged.fam.bak
  awk 'BEGIN { OFS = "\t" } { $1 = $2; print }' step1_input/00_${ANC}_chrX_merged.fam.bak > step1_input/00_${ANC}_chrX_merged.fam

  # add sex
  /appl/plink2-20240804/plink2 \
    --bfile step1_input/00_${ANC}_chrX_merged \
    --update-sex step1_input/sex_sequenced.txt \
    --make-bed \
    --out step1_input/01_${ANC}_chrX_sex \
    --threads 1
done
```

Checks:

```sh
for ANC in EUR AFR; do
  echo "== ${ANC}"
  wc -l step1_input/01_${ANC}_chrX_sex.fam step1_input/01_${ANC}_chrX_sex.bim   # people = lines in ${ANC}.list; variants = lines in r2w_99_chrX.snplist
  cut -f5 step1_input/01_${ANC}_chrX_sex.fam | sort | uniq -c                 # 1 = male, 2 = female, 0 = unknown
  cut -f1 step1_input/01_${ANC}_chrX_sex.bim | sort | uniq -c                 # chromosome codes
  grep -i -E "sex|haploid|warning" step1_input/01_${ANC}_chrX_sex.log
done
```

Expected: no unknown sex (no 0s). The chromosome codes X, PAR1 and PAR2 should match the non-PAR, PAR1 and PAR2 counts from step 2a.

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

**Autosomal step 1 files: EUR uses `04_EUR_variantQC`; AFR uses `05_AFR_LDprune`.** The chrX part below adds chrX to them, giving the final step 1 files `04_EUR_variantQC_withX` and `05_AFR_LDprune_withX`.

Set FID = IID in the step 1 `.fam` files (regenie matches people on FID and IID, and the covariate and phenotype files use FID = IID). Do this before the chrX part of this step: its keep lists and merged files are built from these `.fam` files.

```sh
for f in step1_input/04_EUR_variantQC step1_input/05_AFR_LDprune; do
  cp ${f}.fam ${f}.fam.bak
  awk 'BEGIN {OFS="\t"} {$1=$2; print}' ${f}.fam.bak > ${f}.fam
done
awk '$1 != $2' step1_input/04_EUR_variantQC.fam step1_input/05_AFR_LDprune.fam | wc -l   # should be 0
```

#### (chrX) Sex check

The sex check removes anyone whose genetic sex doesn't match their recorded sex, or is unclear. Genetic sex comes from plink 1.9's `--check-sex` (F < 0.2 = female, F > 0.8 = male), computed within each ancestry group on non-PAR variants with MAF ≥ 0.05, loosely LD-pruned.

```sh
#define paths to plink2 and plink 1.9 (plink 1.9 is used only for the sex check)
PLINK2=/appl/plink2-20240804/plink2
PLINK19=/appl/plink-1.90Beta6.18/plink

for ANC in EUR AFR; do
  # non-PAR, MAF >= 0.05 within the group, loosely LD-pruned
  ${PLINK2} --bfile step1_input/01_${ANC}_chrX_sex \
    --chr X --maf 0.05 \
    --indep-pairwise 20000 2000 0.5 \
    --out step1_input/02_${ANC}_chrX_sexprune --threads 1

  # non-PAR-only file for plink 1.9
  ${PLINK2} --bfile step1_input/01_${ANC}_chrX_sex \
    --extract step1_input/02_${ANC}_chrX_sexprune.prune.in \
    --make-bed --out step1_input/02_${ANC}_chrX_sexcheck_input --threads 1

  # sex check (F < 0.2 female, F > 0.8 male)
  ${PLINK19} --bfile step1_input/02_${ANC}_chrX_sexcheck_input \
    --check-sex 0.2 0.8 \
    --out step1_input/03_${ANC}_chrX_sexcheck
done
```

Anyone is removed who:

1. has genotype sex different from `sequenced_gender`,
2. has F between 0.2 and 0.8 (ambiguous sex), or
3. has EHR sex (`gender_source_value`) different from genetic sex.

```r
library(data.table)
per <- fread("/project/pmbb_all/PMBB-Release-2026-4.0/Phenotype/4.0/PMBB-Release-2026-4.0_phenotype_person.txt",
             select = c("person_id", "gender_source_value"), colClasses = c(person_id = "character"))

for (anc in c("EUR", "AFR")) {
  sc <- fread(paste0("step1_input/03_", anc, "_chrX_sexcheck.sexcheck"),
              colClasses = c(FID = "character", IID = "character"))
  m <- merge(sc, per, by.x = "IID", by.y = "person_id", all.x = TRUE)
  m[, ehr := fifelse(gender_source_value == "Male", 1L,
               fifelse(gender_source_value == "Female", 2L, 0L), na = 0L)]
  m[, rule1 := SNPSEX != 0 & SNPSEX != PEDSEX]                 # genotype sex vs sequenced_gender
  m[, rule2 := SNPSEX == 0]                                    # ambiguous F
  m[, rule3 := SNPSEX != 0 & ehr != 0 & ehr != SNPSEX]         # EHR sex vs genetic sex
  m[, remove := rule1 | rule2 | rule3]
  cat("\n==", anc, "\n")
  print(m[, .(rule1 = sum(rule1), rule2 = sum(rule2), rule3 = sum(rule3), remove = sum(remove))])

  # removal list (FID IID, no header)
  fwrite(m[remove == TRUE, .(FID, IID)], paste0("step1_input/03_", anc, "_chrX_sexcheck.remove"),
         sep = "\t", col.names = FALSE)
}
```

Record how many people each rule removes in each group.

Make the withX keep lists (the step 1 sample minus the removals). This is the sample for the rest of the pipeline.

```sh
for ANC in EUR AFR; do
  [ ${ANC} = EUR ] && S1=step1_input/04_EUR_variantQC.fam || S1=step1_input/05_AFR_LDprune.fam
  awk 'NR == FNR { rm[$2] = 1; next } !($2 in rm) { print $1 "\t" $2 }' \
    step1_input/03_${ANC}_chrX_sexcheck.remove ${S1} > step1_input/${ANC}_withX.keep
  wc -l step1_input/${ANC}_withX.keep
done
```

Expected: each keep list has the step 1 `.fam` count minus the people removed by the sex check.

#### (chrX) Variant QC

Same thresholds as the autosomal QC, plus chrX-specific steps:

- withX sample and non-PAR variants only (`--chr X`). Batch 1 has no PAR genotypes, so every PAR variant would fail `--geno`.
- Heterozygous calls in males are set to missing first.
- Variants with a male–female difference in allele frequency or missingness are removed.

```sh
#define path to plink2
PLINK2=/appl/plink2-20240804/plink2

for ANC in EUR AFR; do
  # pass 1: withX sample, non-PAR only, blank heterozygous calls in males
  ${PLINK2} --bfile step1_input/01_${ANC}_chrX_sex \
    --keep step1_input/${ANC}_withX.keep \
    --chr X \
    --set-invalid-haploid-missing \
    --make-bed --out step1_input/04_${ANC}_chrX_mask --threads 1 --memory 16000

  # pass 2: same thresholds as the autosomal QC
  ${PLINK2} --bfile step1_input/04_${ANC}_chrX_mask \
    --geno 0.05 --maf 0.01 --mac 50 --hwe 1e-15 keep-fewhet \
    --make-bed --out step1_input/05_${ANC}_chrX_variantQC --threads 1 --memory 16000
  wc -l step1_input/05_${ANC}_chrX_variantQC.bim
done
```

Allele counts and missingness by sex:

```sh
mkdir -p step1_input/chrX_qc
for ANC in EUR AFR; do
  for SEX in males females; do
    ${PLINK2} --bfile step1_input/05_${ANC}_chrX_variantQC --keep-${SEX} \
      --freq counts --missing variant-only \
      --out step1_input/chrX_qc/${ANC}_${SEX} --threads 1 --memory 16000 > /dev/null
  done
done
```

Test the male–female differences and write the exclusion lists in R:

```r
library(data.table)
for (anc in c("EUR", "AFR")) {
  rd <- function(sex, ext) fread(paste0("step1_input/chrX_qc/", anc, "_", sex, ".", ext))
  am <- rd("males", "acount"); af <- rd("females", "acount")
  mm <- rd("males", "vmiss");  mf <- rd("females", "vmiss")
  stopifnot(identical(am$ID, af$ID), identical(am$ID, mm$ID), identical(am$ID, mf$ID))
  thr <- 0.05 / nrow(am)   # Bonferroni

  # allele frequency difference (chi-square on allele counts) and missingness difference (Fisher's exact)
  p_freq <- suppressWarnings(mapply(function(a1, o1, a2, o2)
    chisq.test(matrix(c(a1, o1 - a1, a2, o2 - a2), 2), correct = FALSE)$p.value,
    am$ALT_CTS, am$OBS_CT, af$ALT_CTS, af$OBS_CT))
  p_miss <- mapply(function(m1, o1, m2, o2)
    fisher.test(matrix(c(m1, o1 - m1, m2, o2 - m2), 2))$p.value,
    mm$MISSING_CT, mm$OBS_CT, mf$MISSING_CT, mf$OBS_CT)

  flag <- p_freq < thr | p_miss < thr
  cat(anc, " variants:", nrow(am), "  flagged:", sum(flag), "\n")
  fwrite(data.table(am$ID[flag]), paste0("step1_input/05_", anc, "_chrX_sexdiff.exclude"), col.names = FALSE)
}
```

Remove the flagged variants:

```sh
for ANC in EUR AFR; do
  ${PLINK2} --bfile step1_input/05_${ANC}_chrX_variantQC \
    --exclude step1_input/05_${ANC}_chrX_sexdiff.exclude \
    --make-bed --out step1_input/06_${ANC}_chrX_sexdiffQC --threads 1 --memory 16000 > /dev/null
  wc -l step1_input/06_${ANC}_chrX_sexdiffQC.bim
done
```

Expected: the variants left equal the variants after variant QC minus the number flagged. Record the counts after each part for each group.

#### (chrX) AFR LD pruning and merge into the step 1 files

AFR chrX is pruned. Then each group's chrX set is merged into its autosomal step 1 file, restricted to the withX sample, with sex added.

```sh
#define path to plink2
PLINK2=/appl/plink2-20240804/plink2
${PLINK2} --bfile step1_input/06_AFR_chrX_sexdiffQC \
  --indep-pairwise 1000 100 0.9 \
  --out step1_input/AFR_chrX_step1_ld --threads 1 --memory 16000
${PLINK2} --bfile step1_input/06_AFR_chrX_sexdiffQC \
  --extract step1_input/AFR_chrX_step1_ld.prune.in \
  --make-bed --out step1_input/07_AFR_chrX_LDprune --threads 1 --memory 16000
wc -l step1_input/07_AFR_chrX_LDprune.bim
```

Create `merge_step1_withX.sh`:

```sh
#!/bin/bash
# withX: autosomal step 1 file + chrX step 1 set, withX sample, sex added

#define path to plink2 (from: module load plink/2.0-20240804)
PLINK2=/appl/plink2-20240804/plink2

# ancestry group
ANC=EUR

if [ ${ANC} = EUR ]; then
  AUTO=step1_input/04_EUR_variantQC;  CHRX=step1_input/06_EUR_chrX_sexdiffQC; OUT_FILE=step1_input/04_EUR_variantQC_withX
else
  AUTO=step1_input/05_AFR_LDprune;    CHRX=step1_input/07_AFR_chrX_LDprune;   OUT_FILE=step1_input/05_AFR_LDprune_withX
fi
printf "%s\n%s\n" ${AUTO} ${CHRX} > step1_input/${ANC}_withX_mergelist.txt

CMD="${PLINK2} \
--pmerge-list step1_input/${ANC}_withX_mergelist.txt bfile \
--keep step1_input/${ANC}_withX.keep \
--update-sex step1_input/sex_sequenced.txt \
--make-bed \
--out ${OUT_FILE} \
--memory 30000 \
--threads 4"

bsub -q rhel9 -n 4 -M 32000 -R "rusage[mem=32000]" -oo ${OUT_FILE}.lsf.log -eo ${OUT_FILE}.error "${CMD}"
```

Submit for EUR, then change `ANC` to AFR and submit again:

```sh
chmod +x merge_step1_withX.sh
./merge_step1_withX.sh
```

Once the jobs are done, check:

```sh
wc -l step1_input/04_EUR_variantQC_withX.fam step1_input/04_EUR_variantQC_withX.bim
wc -l step1_input/05_AFR_LDprune_withX.fam step1_input/05_AFR_LDprune_withX.bim
```

Expected: people equal the lines in that group's `{ANC}_withX.keep`. Variants equal the autosomal step 1 `.bim` plus the chrX set's `.bim` (`06_EUR_chrX_sexdiffQC` for EUR, `07_AFR_chrX_LDprune` for AFR).

**Step 1 files: EUR uses `04_EUR_variantQC_withX`; AFR uses `05_AFR_LDprune_withX`.**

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

For chrX, regenie reads sex from the step 1 `.fam`, which also comes from `sequenced_gender`.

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

The step 1 files are the withX files, so step 1 includes chrX. Regenie codes non-PAR variants in males 0/2 by default, so no extra options are needed.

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

# step 1 genotype file with chrX, from step 2d (AFR uses the LD-pruned file)
if [ "${ANC}" = "AFR" ]; then
  BED=step1_input/05_AFR_LDprune_withX
else
  BED=step1_input/04_${ANC}_variantQC_withX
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
--out step1_results_withX/${ANC}
```

Submit each group. The two jobs write separate files, so they can run at the same time.

```sh
mkdir -p step1_results_withX
bsub -q rhel9 -n 16 -M 40000 -R "rusage[mem=40000] span[hosts=1]" -oo step1_results_withX/step1_EUR.lsf.log -eo step1_results_withX/step1_EUR.error sh submit_regenie_step_1.sh EUR
bsub -q rhel9 -n 16 -M 40000 -R "rusage[mem=40000] span[hosts=1]" -oo step1_results_withX/step1_AFR.lsf.log -eo step1_results_withX/step1_AFR.error sh submit_regenie_step_1.sh AFR
```

Checks:

```sh
cat step1_results_withX/step1_EUR.error                            # should print nothing
grep -i -E "individuals|variants|warning|error" step1_results_withX/EUR.log
ls step1_results_withX/*_pred.list step1_results_withX/*_firth.list
cut -d' ' -f1 step1_results_withX/EUR_1.loco | tail -1             # 23 (chrX)
```

- People used should equal the withX sample (`{ANC}_withX.keep`), minus anyone missing a covariate or the phenotype.
- Variants should equal the withX step 1 `.bim` count.
- Each group gets `{ANC}_pred.list`, `{ANC}_1.loco` (rows for chromosomes 1–23), `{ANC}_firth.list` and `{ANC}_1.firth`.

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
 
# autosomes only (chrX chunks have their own QC, below)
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

#### (chrX) QC'd variant lists for step 2

One list per chrX chunk for each ancestry group, shared across phenotypes. Filters, within each group's withX sample:

- non-PAR variants only;
- MAF ≥ 0.01 and MAC ≥ 50, with male alleles counted once;
- PMBB's R2 ≥ 0.8 and WEIGHTED_R2 ≥ 0.8. plink2's `--mach-r2-filter` (within ancestry) can't be used. It computes no R² on chrX, so it would silently filter nothing (cause unknown);
- variants with a genome-wide significant male–female allele frequency difference (p < 5 × 10⁻⁸) are removed (the threshold used for sex differences in chrX allele frequency by [Wang et al. 2022](https://doi.org/10.1371/journal.pgen.1010231)).

First, make a chrX link folder with sex filled in the `.psam` (plink2 and regenie need sex on chrX). Sex is filled for the withX sample and left NA for everyone else.

```sh
PGEN_DIR=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/chunked_pgen_files
PREFIX=PMBB-Release-2026-4.0_genetic_imputed
LINK_DIR=step2_input/pgen_links_chrX
mkdir -p ${LINK_DIR}

# sex for the withX sample (EUR + AFR): IID and 1 = male / 2 = female, from the withX step 1 .fam files
awk '{ print $2 "\t" $5 }' step1_input/04_EUR_variantQC_withX.fam step1_input/05_AFR_LDprune_withX.fam > ${LINK_DIR}/withX_sex.txt

while read id; do
  base=${PREFIX}.${id}

  # one corrected .psam (FID = IID added in front, sex filled for the withX sample) per distinct PMBB .psam
  h=$(md5sum ${PGEN_DIR}/${base}.psam | cut -c1-32)
  fixed=${LINK_DIR}/fixed_chrX_${h}.psam
  [ -f ${fixed} ] || awk 'BEGIN { OFS = "\t" } NR == FNR { sex[$1] = $2; next }
    FNR == 1 { print "#FID", "IID", "SEX"; next }
    { print $1, $1, (($1 in sex) ? sex[$1] : "NA") }' ${LINK_DIR}/withX_sex.txt ${PGEN_DIR}/${base}.psam > ${fixed}

  # link .pgen and .pvar to PMBB's files, and .psam to the corrected version
  ln -sf ${PGEN_DIR}/${base}.pgen ${LINK_DIR}/${base}.pgen
  ln -sf ${PGEN_DIR}/${base}.pvar ${LINK_DIR}/${base}.pvar
  ln -sf $(pwd)/${fixed} ${LINK_DIR}/${base}.psam
done < step1_input/chrX_chunks.txt

ls ${LINK_DIR}/fixed_chrX_*.psam | wc -l     # one per distinct .psam version among the chrX chunks
head -1 ${LINK_DIR}/fixed_chrX_*.psam        # #FID  IID  SEX
ls ${LINK_DIR}/*.pgen | wc -l                # should equal the number of chrX chunks
```

R2 lists, one per chunk:

```sh
module load bcftools/1.21
SITES=/project/pmbb_all/PMBB-Release-2026-4.0/Imputed/chunked_pVCF_sites_only
PREFIX=PMBB-Release-2026-4.0_genetic_imputed
mkdir -p qc_pass_imputed_chrX/r2
while read id; do
  bcftools query -i 'INFO/R2>=0.8 && INFO/WEIGHTED_R2>=0.8' -f '%ID\n' \
    ${SITES}/${PREFIX}.sites_only.${id}.vcf.gz > qc_pass_imputed_chrX/r2/${id}.r2pass
done < step1_input/chrX_chunks.txt
ls qc_pass_imputed_chrX/r2/*.r2pass | wc -l                            # should equal the number of chrX chunks
```

Create `qc_chrX_chunk.sh` (QC for one chunk; submitted by the script below):

```sh
#!/bin/bash
# chrX step 2 variant QC for one chunk and one ancestry group
# usage: sh qc_chrX_chunk.sh ANC CHUNK_ID   (submitted by qc_imputed_data_chrX.sh)

ANC=$1
CHUNK_ID=$2
PLINK2=/appl/plink2-20240804/plink2
PREFIX=PMBB-Release-2026-4.0_genetic_imputed
LINK=step2_input/pgen_links_chrX/${PREFIX}.${CHUNK_ID}
KEEP=step1_input/${ANC}_withX.keep
R2LIST=qc_pass_imputed_chrX/r2/${CHUNK_ID}.r2pass
OUT=qc_pass_imputed_chrX/${ANC}/qc_pass_imputed_${ANC}_${CHUNK_ID}

# 1. non-PAR, withX sample, R2 and WEIGHTED_R2 >= 0.8, then MAF/MAC (sex is set, so males count once)
${PLINK2} --pfile ${LINK} --keep ${KEEP} --chr X --extract ${R2LIST} \
  --maf 0.01 --mac 50 --write-snplist --out ${OUT}.base --memory 12000 --threads 1

# chunks with no non-PAR variants passing (e.g. the PAR1-only chunk): write an empty list and stop
if [ ! -s ${OUT}.base.snplist ]; then : > ${OUT}.snplist; echo "no variants pass in ${CHUNK_ID}"; exit 0; fi

# 2. dosage-based allele counts by sex
for SEX in males females; do
  ${PLINK2} --pfile ${LINK} --keep ${KEEP} --keep-${SEX} --extract ${OUT}.base.snplist \
    --freq counts --out ${OUT}.${SEX} --memory 12000 --threads 1
done

# 3. male vs female allele frequency: Pearson chi-square (1 df) on allele counts
#    exclude p < 5e-8, i.e. chi-square > 29.716 (Wang et al. 2022 genome-wide threshold)
awk 'BEGIN { OFS = "\t"; print "ID", "AF_MALE", "AF_FEMALE", "CHISQ" }
  FNR == 1 { for (i = 1; i <= NF; i++) { if ($i == "ID") id = i; if ($i == "ALT_CTS") a = i; if ($i == "OBS_CT") o = i }; next }
  NR == FNR { ma[$id] = $a; mo[$id] = $o; next }
  ($id in ma) {
    a1 = ma[$id]; b1 = mo[$id] - a1; a2 = $a; b2 = $o - a2
    r1 = a1 + b1; r2 = a2 + b2; c1 = a1 + a2; c2 = b1 + b2; n = r1 + r2
    chi = (r1 * r2 * c1 * c2 > 0) ? n * (a1 * b2 - b1 * a2)^2 / (r1 * r2 * c1 * c2) : 0
    print $id, a1 / r1, a2 / r2, chi }' ${OUT}.males.acount ${OUT}.females.acount > ${OUT}.sexdiff.tsv

awk 'NR > 1 && $4 <= 29.716 { print $1 }' ${OUT}.sexdiff.tsv > ${OUT}.snplist
awk 'NR == 1 || $4 > 29.716' ${OUT}.sexdiff.tsv > ${OUT}.sexdiff_fail.tsv
echo "${CHUNK_ID}: base $(wc -l < ${OUT}.base.snplist), removed $(($(wc -l < ${OUT}.sexdiff_fail.tsv) - 1)), final $(wc -l < ${OUT}.snplist)"
```

Create `qc_imputed_data_chrX.sh` (submits one job per chrX chunk):

```sh
#!/bin/bash
# chrX QC'd imputed variant lists for regenie step 2
# usage: sh qc_imputed_data_chrX.sh EUR   (or AFR) -- run directly; submits one job per chrX chunk

ANC=$1
mkdir -p qc_pass_imputed_chrX/${ANC}

while read CHUNK_ID; do

# to test a single chunk first, uncomment the next line (956 is a mid-chrX chunk)
# [ "${CHUNK_ID%%_*}" != "956" ] && continue

OUT=qc_pass_imputed_chrX/${ANC}/qc_pass_imputed_${ANC}_${CHUNK_ID}
bsub -q rhel9 -n 1 -M 16000 -R "rusage[mem=16000]" -oo ${OUT}.lsf.log -eo ${OUT}.error \
  "sh qc_chrX_chunk.sh ${ANC} ${CHUNK_ID}" < /dev/null

done < step1_input/chrX_chunks.txt
```

Run for each group, then check once all jobs finish:

```sh
bash qc_imputed_data_chrX.sh EUR
bash qc_imputed_data_chrX.sh AFR

for ANC in EUR AFR; do
  D=qc_pass_imputed_chrX/${ANC}
  grep -L "Successfully completed" ${D}/*.lsf.log                       # lists any chunk that didn't finish
  cat $(ls ${D}/*.snplist | grep -v '\.base\.snplist$') | wc -l         # total variants for step 2
done
```

Record the total for each group, and how many variants the frequency test removed (each job's log prints base, removed and final counts). The PAR1-only chunk (932 in Release 4.0) gets an empty list, since PAR variants are excluded.

## 7. Run regenie step 2 (GWAS)

### 7a. Keep files

Step 2 keeps the same people as in the step 1 files, using the withX keep lists (`step1_input/{ANC}_withX.keep`) for the autosomes and chrX. The ancestry lists have IID only, and regenie needs both IID and FID.

```sh
wc -l step1_input/EUR_withX.keep step1_input/AFR_withX.keep      # should equal the withX step 1 .fam counts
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

#### (chrX) Link folder

chrX uses its own link folder, `step2_input/pgen_links_chrX/`, made in step 6 (chrX). Its `.psam` has sex filled in, which regenie needs on chrX.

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
 
# autosomes only (chrX chunks run in run_regenie_step2_chrX.sh) 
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
--use-null-firth step1_results_withX/${ANC}_firth.list \
--pgen ${PFILE} \
--extract ${SNPLIST} \
--keep step1_input/${ANC}_withX.keep \
--covarFile ${ANC}_covar.txt \
--covarColList age,sex,age_sex,age2,age2_sex,pc{1:10} \
--catCovarList batch \
--phenoFile ${PHENO_FILE} \
--phenoColList ${PHENO_COLS} \
--bsize 400 \
--af-cc \
--print-pheno \
--threads 4 \
--pred step1_results_withX/${ANC}_pred.list \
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

### 7f. (chrX) Run step 2 on chrX

Create `run_regenie_step2_chrX.sh`. It's the same step 2 command as the autosomes, with the chrX link folder and variant lists. It loops over `step1_input/chrX_chunks.txt` and skips chunks with an empty list (the PAR1-only chunk).

```sh
#!/bin/bash
# regenie step 2 on chrX (non-PAR) for one ancestry group, using the withX step 1 predictions
# usage: sh run_regenie_step2_chrX.sh EUR   (or AFR) -- run directly; submits one job per chrX chunk

ANC=$1
REGENIE=/path/to/regenie   # edit: path to your regenie v4.1 executable
PREFIX=PMBB-Release-2026-4.0_genetic_imputed
PGEN_DIR=step2_input/pgen_links_chrX

# phenotype file and columns (edit for each phenotype)
PHENO_FILE=ald_pheno.txt
PHENO_COLS=ald

OUT_DIR=step2_results_chrX/${ANC}
mkdir -p ${OUT_DIR}

while read CHUNK_ID; do

# to test a single chunk first, uncomment the next line (956 is a mid-chrX chunk)
# [ "${CHUNK_ID%%_*}" != "956" ] && continue

SNPLIST=qc_pass_imputed_chrX/${ANC}/qc_pass_imputed_${ANC}_${CHUNK_ID}.snplist
# skip chunks with no variants to test (the PAR1-only chunk)
[ -s ${SNPLIST} ] || continue

PFILE=${PGEN_DIR}/${PREFIX}.${CHUNK_ID}
OUT_FILE=${OUT_DIR}/${ANC}_${CHUNK_ID}

CMD="${REGENIE} \
--step 2 \
--bt --firth --approx --firth-se \
--use-null-firth step1_results_withX/${ANC}_firth.list \
--pgen ${PFILE} \
--extract ${SNPLIST} \
--keep step1_input/${ANC}_withX.keep \
--covarFile ${ANC}_covar.txt \
--covarColList age,sex,age_sex,age2,age2_sex,pc{1:10} \
--catCovarList batch \
--phenoFile ${PHENO_FILE} \
--phenoColList ${PHENO_COLS} \
--bsize 400 \
--af-cc \
--print-pheno \
--threads 4 \
--pred step1_results_withX/${ANC}_pred.list \
--out ${OUT_FILE}"

bsub -q rhel9 -n 4 -M 20000 -R "rusage[mem=20000] span[hosts=1]" -oo ${OUT_FILE}.lsf.log -eo ${OUT_FILE}.error "${CMD}" < /dev/null

done < step1_input/chrX_chunks.txt
```

Test chunk 956 the same way in `run_regenie_step2_chrX.sh`, then run all chunks:

```sh
grep -i -E "individuals|samples|variants|warning|error" step2_results_chrX/EUR/EUR_956_*.log
# chunk 956 expected: variants tested = lines in qc_pass_imputed_chrX/EUR/qc_pass_imputed_EUR_956_*.snplist (not the .base list);
# people used = the number used in regenie step 1 (step 5)

bash run_regenie_step2_chrX.sh EUR
bash run_regenie_step2_chrX.sh AFR
```

Same checks for chrX. There is one job per chrX chunk, except the PAR1-only chunk:

```sh
ANC=EUR
ls step2_results_chrX/${ANC}/*_ald.regenie | wc -l                 # should equal the number of chrX chunks minus 1 (the PAR1-only chunk)
grep -L "Successfully completed" step2_results_chrX/${ANC}/*.lsf.log
awk 'FNR > 1' step2_results_chrX/${ANC}/*_ald.regenie | wc -l      # should equal the step 6 (chrX) total
```

Run step 2 from the same folder as step 1!

## 8. Combine, annotate and check the GWAS results (each ancestry group)

### 8a. Merge and sort

The autosomal and chrX results are merged into one file per ancestry group (chrX is coded 23). Every copy of a duplicated variant ID is dropped. A variant can be duplicated when it spans a chunk boundary (e.g., a deletion), and the two copies are not guaranteed to have identical genotype data, so neither copy is kept.

```sh
for ANC in EUR AFR; do
  PHENO=ald
  OUT=step2_results/${ANC}_${PHENO}_merged.regenie

  # merge autosomal and chrX results: keep one header, skip any "##" lines
  awk '/^##/ {next} $1=="CHROM" {if (seen++) next} {print}' \
    step2_results/${ANC}/${ANC}_*_${PHENO}.regenie step2_results_chrX/${ANC}/${ANC}_*_${PHENO}.regenie > ${OUT}.unsorted

  # sort by chromosome, then position
  (head -n 1 ${OUT}.unsorted && tail -n +2 ${OUT}.unsorted | sort -T . -S 8G -k1,1V -k2,2n) > ${OUT}.sorted

  # drop every copy of any variant ID that appears more than once
  awk 'NR == FNR { if (FNR > 1) n[$3]++; next } FNR == 1 || n[$3] == 1' ${OUT}.sorted ${OUT}.sorted > ${OUT}
  rm ${OUT}.unsorted ${OUT}.sorted

  wc -l ${OUT}                                            # variants tested + 1 header line
  awk '$1 == 23' ${OUT} | wc -l                           # chrX variants
  awk '$NF ~ /TEST_FAIL/' ${OUT} | wc -l                  # failed tests (expect 0 or few)
done
```

### 8b. Add rsIDs

This step needs a lookup table that maps PMBB variant IDs to dbSNP rsIDs (GRCh38; the original analysis used dbSNP build 157). The code expects one gzipped, tab-separated file per chromosome, including chrX, named `pmbb_imputed_rsid_lookup_chr*.txt.gz`, with the PMBB variant ID in column 1 and the rsID in column 2. If column 2 lists several rsIDs separated by commas, the first is used. This repository doesn't include code to build the lookup.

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

On chrX, each male case has one X, so the expected count uses (2 × female cases + male cases) instead of 2 × cases; the script counts cases by sex in the analysis sample (it assumes 1 = case, 0 = control). regenie's A1FREQ, A1FREQ_CASES and A1FREQ_CONTROLS count each male twice on chrX (males are coded 0/2); analyses that need chrX allele frequencies with males counted once must recalculate them.

```r
library(data.table)
 
anc   <- "EUR"   # EUR or AFR
pheno <- "ald"
pheno_file <- "ald_pheno.txt"   # phenotype file from step 4
 
gwas <- fread(paste0("step2_results/", anc, "_", pheno, "_merged.regenie"))
snps <- fread(paste0("step2_results/", anc, "_", pheno, "_rsids.txt"))
 
# add rsIDs 
gwas <- merge(gwas, snps, by = "ID", all.x = TRUE, sort = FALSE)
gwas[!grepl("^rs", SNP), SNP := NA]
 
# P from regenie's -log10(P)
gwas[, P := 10^(-LOG10P)]
 
# cases by sex in the analysis sample (withX .fam sex, phenotype present, complete covariates), for chrX
covs <- c("age", "sex", "age_sex", "age2", "age2_sex", paste0("pc", 1:10), "batch")
fam  <- if (anc == "AFR") "step1_input/05_AFR_LDprune_withX.fam" else paste0("step1_input/04_", anc, "_variantQC_withX.fam")
fam  <- fread(fam, header = FALSE, colClasses = "character")[, .(IID = V2, SEX = V5)]
ph   <- fread(pheno_file, colClasses = c(IID = "character"))[, .(IID, y = get(pheno))]
cv   <- fread(paste0(anc, "_covar.txt"), colClasses = c(IID = "character"))
s    <- merge(fam, ph, by = "IID")[IID %in% cv[complete.cases(cv[, ..covs]), IID] & !is.na(y)]
m_cases <- s[y == 1 & SEX == "1", .N]
f_cases <- s[y == 1 & SEX == "2", .N]
cat("Cases: male", m_cases, " female", f_cases, "\n")
stopifnot(m_cases + f_cases == max(gwas$N_CASES))

# expected minor-allele count in cases, from the overall frequency
# (2 copies per case on the autosomes; on chrX, male cases have one copy)
x_copies <- (2 * f_cases + m_cases) / (f_cases + m_cases)
gwas[, EXP_CASE_MAC := ifelse(CHROM == 23, x_copies, 2) * N_CASES * pmin(A1FREQ, 1 - A1FREQ)]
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

λGC is computed for all variants and for subsets (including chromosome X), so any problem can be traced to a group of variants. Suggestive chrX variants in the X–Y homologous regions are counted, because male genotypes there are error-prone; check any hit there. Plots are drawn from thinned points to keep the files small.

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
  set    = c("all", "MAF >= 0.05", "MAF 0.01-0.05", "not flagged", "LOW_CASE_MAC flagged", "chrX"),
  n      = c(nrow(gwas), sum(maf >= 0.05), sum(maf < 0.05), sum(gwas$LOW_CASE_MAC == 0), sum(gwas$LOW_CASE_MAC == 1),sum(gwas$CHR == 23)),
  lambda = c(lam(gwas$LOG10P), lam(gwas$LOG10P[maf >= 0.05]), lam(gwas$LOG10P[maf < 0.05]),
lam(gwas$LOG10P[gwas$LOW_CASE_MAC == 0]), lam(gwas$LOG10P[gwas$LOW_CASE_MAC == 1]),
lam(gwas$LOG10P[gwas$CHR == 23])))
print(res)
 
# lambda scaled to 1,000 cases and 1,000 controls
ncase <- median(gwas$N_CASES); nctrl <- median(gwas$N_CONTROLS)
cat("lambda_1000:", round(1 + (res$lambda[1] - 1) * (1/ncase + 1/nctrl) * 500, 3), "\n")

gws <- gwas$LOG10P > -log10(5e-8)
cat("Genome-wide significant (P < 5e-8):", sum(gws), "  of which LOW_CASE_MAC:", sum(gws & gwas$LOW_CASE_MAC == 1), "\n")

# chrX: suggestive variants in the X-Y homologous regions (XTR ~89-93 Mb, Xp22.31 ~8-9 Mb)
xy <- gwas[CHR == 23 & LOG10P > 5 & ((POS >= 89e6 & POS <= 93e6) | (POS >= 8e6 & POS <= 9e6))]
cat("chrX P < 1e-5 in X-Y homologous regions:", nrow(xy), "\n")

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
manhattan(plot_dat, chr = "CHR", bp = "POS", p = "P", snp = "SNP", chrlabs = c(1:22, "X"),
          main = paste0(anc, " ", pheno, " Manhattan"))
dev.off() 
```

To list the genome-wide significant variants from the shell:

```sh
F=EUR_ald_GWAS_rsids.txt
awk -F'\t' 'NR > 1 && $16 > 7.30103 {print $1}' ${F} | sort -n | uniq -c        # hits per chromosome
awk -F'\t' 'NR > 1 && $16 > 7.30103' ${F} | sort -t$'\t' -k16,16gr | head -10 | cut -f1,2,13,16,19
```
