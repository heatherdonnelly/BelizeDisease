[README.md](https://github.com/user-attachments/files/36979801/README.md)
# BelizeDisease

This repository contains the data and code associated with the manuscript "Corallite density is associated with disease across lineages of a stress-tolerant coral" by Donnelly and Schipfer et al. (in preparation).

**Authors:** Heather A. Donnelly\*, James Schipfer\*, Benjamin H. Glass, Aden Nagree, Ally Swank, Greta S. Aeby, Valerie J. Paul, Sarah W. Davies (\*co-first authors)

**Abstract associated with the manuscript:** <br />
Diseases have caused widespread coral mortality across the Caribbean, yet disease susceptibility often varies among neighboring colonies of the same species. On the Belize Barrier Reef, an outbreak of stony coral tissue loss disease (SCTLD) was followed by the emergence of chronic tissue loss disease (cTLD) in *Siderastrea siderea*, a stress-tolerant reef-builder that comprises multiple cryptic lineages. We tested whether host lineage, skeletal morphology, and symbiotic partners distinguish cTLD-infected colonies. We sampled 30 apparently healthy and 30 cTLD-affected *S. siderea* across five sites near Carrie Bow Cay, Belize, assigned host lineage with genomic sequencing, characterized Symbiodiniaceae (ITS2) and bacterial (16S) communities, and measured corallite density from photographs. Consistent with findings previously described in Panama, we identified two co-occurring lineages (L1 and L2), and L1 colonies had higher corallite densities than L2. Colonies were dominated by *Cladocopium*, with more C3 in L2 and more C1 in L1. Health state explained 4% of the variation in Symbiodiniaceae composition, but no symbiont group or ITS2 variant differed between healthy and diseased colonies. Bacterial communities differed among sites but not by lineage or health state. Neither lineage nor symbioses predicted disease. Instead, the odds of disease increased by 1.33-fold with each additional corallite cm<sup>-2</sup>, and this effect was consistent across lineages. Corallite density, measurable from standard photographs, offers a practical indicator of cTLD risk for monitoring and restoration of *S. siderea*. This study positions skeletal traits alongside host genetics and symbioses as components of coral disease susceptibility.

This repository is organized by data type. Each folder has a README that goes from the raw data to the R analysis, a `data` folder with the input files, and R code to recreate the statistics, main figures and supplementary figures in the manuscript:

| Folder | Contents | Manuscript items |
| --- | --- | --- |
| [`1_Host_Genetics`](1_Host_Genetics) | 2bRAD and whole-genome sequencing: raw reads to genetic distances, lineage assignment, site map | Figure 1a, Supp. Figure 1 |
| [`2_ITS2_16S`](2_ITS2_16S) | ITS2 and 16S metabarcoding: splitting the combined reads, SymPortal and DADA2 processing, community composition, diversity and differential abundance | Figures 3, 4 and 5, Supp. Figures 2, 3 and 4, read and ASV counts in Supp. Table 2 |
| [`3_Corallite`](3_Corallite) | Corallite density and the mixed models of lineage, density and disease | Table 2, Figure 2 |

Analyses were run in R v4.4.0. The packages each script needs are listed at its top. Before running a script, change the `setwd()` line to the location of that folder on your computer. Results are saved to an `output` folder.

Raw sequencing files are in NCBI's SRA (2bRAD and whole-genome BioProject ID = [ADD ID], ITS2/16S BioProject ID = [PRJNA1583544](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1583544)). *Siderastrea siderea* reference samples from Panama used for lineage assignment are from Aichelman et al. (2025) and Swank et al. (2026).

For any questions, please contact Heather Donnelly (hdonnell @ bu.edu) or Sarah Davies (daviessw @ bu.edu).
