# Ancestry and genomic diversity in Brazilian Indigenous populations

Data preparation pipeline for allele frequency comparisons across Indigenous
groups of the Americas (Mesoamerica, Amazonia, Chaco/Southern Cone,
Guarani-Mbya and Tupiniquim).

## Input data

| Dataset | Description | n |
|---|---|---|
| PSI | WGS of Tupiniquim and Guarani-Mbya individuals (Espirito Santo, Brazil) with >=70% Indigenous ancestry | 141 |
| pops_397 | WGS of Amazonian peoples (Munduruku, Kayapo, Xikrin, Parakana, Arawete, Xipaya, Juruna) | 397 |
| IAGDP | Reference panel (1000 Genomes, HGDP, SGDP, NatWGS), PLINK format | - |

Reference genome: GRCh38 (hg38), chr-prefixed contig names.

## Sample selection

PSI individuals were filtered by global Indigenous ancestry proportion
(anc_amr_corrected >= 0.70). Prior to merging, 69 samples were removed from the
IAGDP panel: 34 PSI individuals present in both datasets and 35 flagged as
Exclude in the original metadata (SGDP / 1000 Genomes duplicates).

## Pipeline steps

The script 01_merge_fase_plink.sh runs the following, parallelised by chromosome:

0. Extraction of target samples from the WGS VCFs
1. Conversion of the IAGDP panel to VCF (plink2 --export vcf --ref-from-fa)
2. Sanity checks: contig naming and absence of duplicate sample IDs
3. Normalisation against the reference genome (bcftools norm -m -any -c s),
   keeping biallelic SNPs only
4. Merge of both datasets, restricted to the intersection of sites
5. Quality filters (F_MISSING < 0.05, MAF > 0.01)
6. Statistical phasing (SHAPEIT5)
7. Concatenation and conversion to PLINK format

## Output

    analise/06_plink/nat_psi_merged.bed / .bim / .fam
    analise/06_plink/all.vcf.gz

## Metadata

- metadados_merged.tsv: sample ID, ethnicity, Indigenous ancestry, village, coordinates
- grupos_comparacao.tsv: regional and linguistic grouping used in the comparisons

## Dependencies

bcftools, htslib (tabix, bgzip), PLINK 2, SHAPEIT5, samtools

## Usage

    bash 01_merge_fase_plink.sh

Adjust the paths in the script header (BASE, FA, IAGDP) before the first run.

## Ethics statement

Genomic data from Indigenous participants are not publicly available. Access
follows the terms of community consent and the ethics approval granted to the
project. This repository contains code only.

## Citation

(to be completed upon publication)

## License

MIT
