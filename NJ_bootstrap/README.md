# Neighbor-joining analysis and genomic block bootstrap

Scripts for the Fukushima inland threespine stickleback population genomic study.

## Requirements

- Python 3 with NumPy and bed-reader (`python -m pip install numpy bed-reader`)
- R with ape (version 5.8.1 used in the study; `install.packages("ape")`)

## Input

A PLINK binary dataset (.bed, .bim, .fam), with unique individual IDs in column 2 of the FAM file. The scripts assume diploid biallelic SNPs and do not perform variant filtering. In the study, the input comprised 2,691,812 polymorphic SNPs from 20 autosomes in 51 individuals. Genotypes with DP < 5 were set to missing; sites with QUAL >= 30 and at least 90% callable genotypes were retained, without MAF filtering or LD pruning. Preserve the original BIM and FAM order to reproduce the seeded bootstrap.

## Run in order

From this directory, using example paths (replace with actual paths):

```sh
python calculate_IBS_blocks.py /path/to/NJ_DP5_51samples_bed results/blocks
python bootstrap_IBS_1000.py results/blocks/IBS_1Mb_blocks.npz results/replicates
Rscript run_NJ_bootstrap_1000.R results/replicates Akkeshi_PO_JR1_DRR032276
```

Optionally append a metadata TSV path to the R command for population colors. It must contain `sample_id` and `population` columns; supported population labels are Inawashiro, Kitakata, Tajima, Hakusan, Kashira, AgaRiv and Akkeshi_PO. Without metadata, tips are black.

## Method and outputs

SNPs are assigned to chromosome-specific 1-Mb physical blocks using `(position - 1) // 1000000`. Only blocks containing SNPs are represented (424 in the study). Pairwise mismatch scores are absolute allele dosage differences divided by two; missing genotypes are excluded pairwise. Distances are sums of mismatch scores divided by sums of jointly callable SNP counts, not means of block-specific distances.

The first script saves blockwise mismatch and count matrices, block names and sample IDs in `IBS_1Mb_blocks.npz`. The genome-wide distance matrix is saved separately as `IBS_genomewide_flat_missing.mdist`. The second draws the original number of blocks with replacement in each of 1,000 replicates using NumPy's default_rng with seed 20261015. It writes `original.mdist`, `rep001.mdist` through `rep1000.mdist`, and `sample_ids.txt` in matrix order. Both scripts stop if a genome-wide or replicate sample pair has no jointly callable SNPs.

The R script reconstructs NJ trees using ape::nj, roots the original and replicate trees on the specified outgroup, and calculates support using ape::prop.clades. It writes `WGS_NJ_bootstrap1000.nwk` (support percentages rounded to one decimal) and a rooted phylogram PDF. Undefined support values and the trivial root support label are omitted from the Newick file and PDF without changing the support calculations. The PDF is not the final unrooted publication figure.

These scripts are portable adaptations of the study scripts: paths are arguments, sample IDs are transferred directly, and zero-callable-pair checks are added. The distance and bootstrap algorithms are unchanged for valid input. Use a fresh output directory for each run.
