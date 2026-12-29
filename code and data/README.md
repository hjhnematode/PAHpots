# Pot experiment on planting, PAH attenuation and the soil micro-food web

This repository contains the core analysis data and R code for a factorial pot experiment with camphor trees (*Cinnamomum camphora*) at three PAH levels. Raw metagenomic sequencing data have been deposited under CNCB BioProject PRJCA084233.

## Data

| File | Content | Manuscript |
|---|---|---|
| PAHs.csv | Eight individual PAHs in each of 36 pots (288 records); initial and residual concentrations, apparent removal and HPCD-extractable concentrations and percentages. | Fig. 2, Fig. S1, Tables S1 and S4 |
| Soil_taxa.csv | Genus-level bacterial read counts for 36 pots, including 1,243 genera. | Fig. 3a |
| Soil_species.csv | Species-level bacterial read counts for 36 pots, including 3,056 taxonomic entries used to calculate alpha diversity. | Fig. 3b-c |
| KO_TPM.csv | Full community abundance matrix of 8,162 KOs in 36 pots. | Figs. 3-5 and functional analyses in the supplement |
| Functional_sets.csv | Fixed catalogue of 47 target KOs, F1-F8 membership, gene symbols and functional annotations. | Fig. 4, Table S2 |
| MAG_TPM.csv | All 93 recovered MAGs, GTDB taxonomy, quality estimates, 95% ANI cluster and sample TPM values. | Figs. 4-5, Figs. S2 and S5-S11, S14 |
| MAG_KO.csv | Target KO copy counts in the 93 MAGs. | Fig. 4, Figs. S2 and S5-S9 and S11, Table S3 |
| Gene_annotations.csv | All 455 target CDS records and three neighbouring CDS, with original contig coordinates, strand, Prodigal partial status and plotted region. | Fig. 4b-e, Fig. S9, Table S3 |
| Root_untargeted.csv | 2,239 annotated metabolite features and log10-normalized signals in 18 planted pots; includes the 728 company differential features and the 42 aromatic candidates. | Figs. 3e and 5a, Fig. S12 |
| Nematodes.csv | Genus-level densities and feeding guilds of 16 nematode genera in 36 pots (576 records). | Figs. 3f-h and 5b-d, Figs. S13-S15 |
| Traits.csv | Sample identity, treatment, soil physicochemical properties and EPS, and fresh plant phenotypes. | Fig. 5b, Fig. S13, Tables S5-S6 |

Values and sample labels follow the analysis inputs. Individual pot measurements are retained.

## Analysis

Set the R working directory to this folder and run `source("code.R")`. Required packages are **vegan**, **dplyr** and **MicrobiomeStat**. The analysis was tested in R 4.5.1 with vegan 2.7-1, dplyr 1.1.4 and MicrobiomeStat 1.2. `functions.r` contains shared statistical calculations.

The main script includes:

1. Concentration-weighted PAH removal, planting gains, pollutant ring classes, Welch ANOVA, Games-Howell and factorial and permutation tests.
2. Bacterial and KO PCoA, alpha diversity, exudate PCA, PERMANOVA and dispersion tests, and nematode and soil trait comparisons.
3. Functional-set and individual-KO effects, MAG LinDA analysis, carrier shares, Bray-Curtis decomposition, and intact reaction-module and contig-level screening.
4. Stratified RV tests, chemical-class correlations, dbRDA and permutation-based Spearman associations.
5. Functional breadth, effective MAG number, ANI and genome-quality sensitivity, and regressions relating functional features, nematodes and PAH removal.

Results remain as named R objects, including `pah_monomer_gains`, `alpha`, `ko_effects`, `linda_results`, `carrier_composition`, `branch_counts`, `rv_KO`, `dbRDA_marginal`, `breadth_sensitivity` and `association_results`. The code contains core statistical calculations. Multiple-testing families, data transformations and permutation seeds are specified in the scripts.

## Treatments and measurement scales

- **Treatments:** L, unspiked background; M and H, nominal total PAH additions of 40 and 200 mg/kg. B, unplanted; R, planted. LB, LR, MB, MR, HB and HR each contain six independent pots. Root exudates and plant traits correspond to the 18 planted pots.
- **PAHs:** Concentrations are mg/kg dry soil. The initial concentrations used for weighting match Table S1 (total concentrations of 0.75, 37.96 and 184.09 mg/kg). The residual concentrations are the corresponding calculation values retained in the plotting inputs. Apparent removal is calculated from the decline in parent-compound concentrations. HPCD_percent is the terminal HPCD-extractable fraction of the residual concentration.
- **Metagenomes:** Soil_taxa.csv and Soil_species.csv contain read counts. KO and MAG TPM represent DNA-based relative genetic potential. MAG_KO.csv contains integer counts of annotated target CDS. ANI95_cluster identifies the secondary clusters used for the 95% ANI sensitivity analysis (81 clusters). Prodigal_partial is the original two-digit prediction status; CDS_complete marks partial=00. Gene coordinates are in base pairs.
- **Exudates:** The sample columns contain company-normalized log10 peak signals. DEM_LM, DEM_LH and DEM_MH mark membership in the company differential lists (181, 524 and 382 entries respectively); the union comprises 728 distinct feature IDs. VIP, Log2FC, P and Adjusted_P are company-reported values; blank comparison fields identify features absent from the corresponding list. QC_RSD is the raw-QC coefficient of variation (a fraction). Aromatic_candidate marks the 42 structurally deduplicated aromatic features used in the RV analyses. Chemical-class scores use the differential-feature union.
- **Nematodes and traits:** Density is individuals per 100 g dry soil. Ba, Fu, OP and He indicate bacterivores, fungivores, omnivores/predators and herbivores. SWC is soil water content (%), TOC and TN are g/kg, and EPS components and total EPS are micrograms per g dry soil. Plant height is in cm and root and leaf fresh mass in g; plant fields are empty for unplanted pots.
