# Mitochondrial DNA, the gut microbiome and type 2 diabetes in AWI-Gen 2

R code for a study of whether mitochondrial DNA (mtDNA) variation is associated with the gut microbiome and with
type 2 diabetes (T2D) in women from six sites in four African countries (AWI-Gen 2). mtDNA variation is measured
in two ways: **haplogroups** (L0–L3) and **individual imputed mtDNA variants** (SNPs). Gut microbiome profiles are
shotgun metagenomic mOTUs v3 species and genus tables. The code accompanies the manuscript prepared for BMC Genomics.

**In short:** haplogroup explains only a small share of overall microbiome variation, and no haplogroup or mtDNA
variant association with a species or genus survives multiple-testing or family-wise correction. A few leads
(for example *Barnesiella* and *Lachnospira*) are reported as exploratory only. T2D is associated with several taxa,
mainly among treated cases, but not with mtDNA haplogroup or variants. See the paper for the numbers.

## Scripts

| Script | Question | Method |
|---|---|---|
| `Haplogroup significance to overall microbiome.R` | Does haplogroup explain variation in overall microbiome composition? | PERMANOVA (`vegan::adonis2`) on Bray–Curtis distances, 999 permutations, haplogroup shuffled within site |
| `Alpha-diversity & haplogroups.R` | Does haplogroup change within-person diversity? | Shannon and richness (unfiltered tables), linear model, overall F-test |
| `Abundance between haplogroups.R` | Does the abundance of a species or genus differ between haplogroups? | MaAsLin2 (TSS, LOG, LM, site fixed), all four reference haplogroups; Agincourt-only runs |
| `Haplogroup results tables.R` | Final haplogroup results table (all six pairwise contrasts) | Within-run BH q and BH q across all six contrasts, fold change with 95% CI |
| `Haplogroup top 3 per reference.R` | Top 3 results for each reference haplogroup | Within-run BH q |
| `PCA inclusion vs Exclusion.R` | Does adding nuclear ancestry PCs change the haplogroup results? | PLINK2 PCA, MaAsLin2 with and without PC1–PC3 |
| `Power Analysis.R` | Is the null result due to no effect or to low power? | Confidence intervals, minimum detectable effect (80% power), sample size needed |
| `mtSNP and Species abundance.R` | Is any mtDNA tag SNP associated with a species or genus (set `LEVEL`)? | Linear regression per tag SNP × taxon: Run 1 Agincourt, Run 2 per-site + meta-analysis, Run 3 pooled |
| `mtSNP & Abundance-Freedman-Lane permutation.R` | Do the top mtSNP–taxon results survive a family-wise test (set `LEVEL`)? | Freedman–Lane permutation (1,000 shuffles within site), max-T family-wise p, per-test permutation p, BH q |
| `T2D and Haplogroup association.R` | Is T2D associated with the microbiome or with haplogroup? | MaAsLin2 species and genus vs T2D, treated vs untreated cases; logistic regression of T2D on haplogroup |
| `mtSNP and T2D.R` | Is any mtDNA tag SNP associated with T2D? | Logistic regression per tag SNP: Model A pooled (site fixed), Model B per-site + meta-analysis |

## Suggested running order
1. Prepare the objects below (genotype and metadata preparation is described in the paper; the quality-control code
   for imputation and haplogroup assignment is **not included in this repository yet**).
2. `Haplogroup significance to overall microbiome.R` and `Alpha-diversity & haplogroups.R`
3. `Abundance between haplogroups.R`, then `Haplogroup results tables.R`, `Haplogroup top 3 per reference.R`,
   `PCA inclusion vs Exclusion.R` and `Power Analysis.R`
4. `mtSNP and Species abundance.R` (once with `LEVEL <- "species"`, once with `"genus"`), then
   `mtSNP & Abundance-Freedman-Lane permutation.R` (same two levels)
5. `T2D and Haplogroup association.R` and `mtSNP and T2D.R`

## Objects the scripts expect in the R session
| Object | Content |
|---|---|
| `species_t_all`, `genus_t_all` | Unfiltered mOTUs counts, people as rows (a `general_sample_id` column is fine) |
| `species_filtered`, `genus_filtered` | The same tables restricted to taxa detected in ≥ 10% of people |
| `maaslin_metadata_filtered`, `maaslin_genus_metadata_filtered` | One row per person: `Haplogroup_group` (L0–L3), `demographic_age`, `anthropometric_bmi`, `antibiotics_collapsed`, `general_site` |
| `All_with_haplogroup` | Full phenotype and haplogroup table (`general_sample_id`, `Haplogroup`, glucose and diabetes variables) |
| `geno` | Imputed mtDNA genotypes, rows = `general_sample_id`, 0/1 (or 0/1/2 with 1 = heterozygous = set to missing) |
| `meta_all` | Covariates for the SNP analyses, including `PC1`–`PC3` |
| `lst.motus` | mOTUs taxon lists (used to find taxon columns in the Agincourt-only runs) |

## Analysis conventions (as in the manuscript)
- **Population:** women with microbiome data; haplogroups L0–L3 only (rarer lineages excluded).
- **Site** is always a fixed effect (dummy variables), never one numeric code. Agincourt-only runs have no site term.
- **Microbiome model:** TSS-normalised relative abundance, log transform (zeros replaced by half the smallest non-zero value of that taxon), linear model. Taxa must be detected in ≥ 10% of people (main analysis) or ≥ 25% (sensitivity).
- **Covariates:** haplogroup analyses adjust for age, BMI, antibiotic use and site; mtSNP analyses add PC1–PC3; the T2D microbiome model adjusts for haplogroup, age, BMI, antibiotic use and site. Treatment is **not** a covariate in case–control comparisons (it exists only in cases).
- **mtDNA variants:** minor allele frequency ≥ 5%, ≥ 15 carriers (≥ 10 within a site), call rate ≥ 95%, heterozygous calls set to missing. Variants in linkage disequilibrium (r² ≥ 0.8) are grouped and **one tag SNP per group (highest MAF)** is tested; "SNPs represented" is the size of the group. An association with a tag cannot be assigned to one variant of its group.
- **Multiple testing:** Benjamini–Hochberg q alongside raw p. For haplogroup contrasts, q is calculated within each reference run; the table scripts also give a stricter q across all six pairwise contrasts. q-values from different reference runs are not directly comparable. Permutation (Freedman–Lane) family-wise p-values are the robustness check for mtSNP results.
- **T2D definition:** recorded diabetes status, or fasting glucose > 7 mmol/L, or random glucose > 11.1 mmol/L, or diabetes medication. Controls meet none of these.
- **Effect sizes** are shown as β (log₂) with the fold change (2^β) and 95% CI. Power is described by detectable effect size, not observed power.
- **Seeds** are set inside the scripts, so permutation results are reproducible.

## Requirements
- R 4.x with `vegan`, `permute`, `Maaslin2`, `lme4`, `dplyr`, `ggplot2`
- PLINK 2 (only for the PCA step in `PCA inclusion vs Exclusion.R`)
- Please record `sessionInfo()` with your results to document package versions.

## Data
Input data are not distributed in this repository.
- Gut microbiome sequencing: Maghini et al., *Nature* 2025 (SRA BioProject PRJNA115737; processed profiles on Zenodo, doi:10.5281/zenodo.13761309).
- Restricted phenotypes: EGA dataset EGAD00001015440, available through the H3Africa Data and Biospecimen Access Committee.
- Genotype array data: [accession to be added].

## Contact
Aya Mohamed (MSc, University of the Witwatersrand). Supervisors: Scott Hazelhurst and Luicer Olubayo.
