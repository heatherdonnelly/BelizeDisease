############################################################################################################################################################
#BZDZ Paper - Script 3 of 4: 16S bacterial community analysis
#Benjamin Glass (Belize_disease_16S_analysis.Rmd)
#Converted from Rmd to an R script by Heather Donnelly, 11/30/2026; analysis unchanged.

#Sections:
#  1. Load data, build phyloseq object, remove host/organelle reads
#  2. Relative abundance + abundant-taxa filter
#  3. Stats: PERMANOVA + PCoA, betadisper, ANCOM-BC2 differential abundance, ASV richness
#  4. Plots: PCoA (lineage, disease, disease by lineage), bar plots, DA heatmap

setwd("~/Documents/Postdoc/Belize/Disease/R/3. 16S Script")

#Load in Packages: ####
library(plyr)        # load before dplyr/tidyverse to avoid masking
library(tidyverse)   # dplyr, tidyr, ggplot2
library(lme4)
library(car)         # Anova()
library(emmeans)
library(vegan)       # adonis2()
library(phyloseq)
library(Biostrings)  # DNAStringSet() for ASV sequences
library(ggh4x)       # coloured facet strips (same style as Figs 2 and 3)
library(ANCOMBC)     # loads CVXR itself (needs CVXR 1.0-15 on R 4.4; see 02_ITS2 script)
library(patchwork)   # stacking for combined bar plot figure (same as combined Fig 3)
library(ggnewscale)  # new_scale_color()/new_scale_fill(): PCoA legend and bar plot annotation rows
library(permute)     # installed with vegan; no longer needed for the reverted PERMANOVA

set.seed(2026)       # makes PERMANOVA p-values repeat run to run
# library(multcomp); library(sva); library(microbiome); library(DESeq2)

####Color palettes####
# Same base colors as Scripts 1, 2, 4.
col_L1       <- "#127088"   # Lineage 1 (blue)
col_L2       <- "#C85729"   # Lineage 2 (orange)
col_healthy  <- "#8D9A6B"
col_diseased <- "wheat1"

# Lineage
lincols <- c("1" = col_L1,
             "2" = col_L2)

# Health status
dzcols <- c("Healthy" = col_healthy,
            "Diseased" = col_diseased)

dzcols_pts <- c("Healthy" = col_healthy, "Diseased" = "burlywood3")   # darker tan for points only

# Site (north -> south: light grey = north, dark grey = south; same as Fig 1 map)
site_order <- c("CBC Lagoon Reef", "CBC House Reef", "CBC 30 South",
                "South Reef 30 North", "South Reef 60 Central")
sitecols <- c("CBC Lagoon Reef" = "#f0f0f0",
              "CBC House Reef" = "#bdbdbd",
              "CBC 30 South" = "#969696",
              "South Reef 30 North" = "#636363",
              "South Reef 60 Central" = "#252525")

# Site point shapes: same shape per site as Fig 2
siteshapes <- c("CBC Lagoon Reef"       = 15,   # square
                "CBC House Reef"        = 17,   # triangle
                "CBC 30 South"          = 16,   # circle
                "South Reef 30 North"   = 3,    # plus
                "South Reef 60 Central" = 7)    # boxed X

# ---- facet labels and coloured strips (match Figs 2, 3 and 6)
lin_labs  <- c("1" = "Lineage 1", "2" = "Lineage 2")
site_labs <- c("CBC Lagoon Reef"       = "Lagoon Reef",    # site labels as in Fig 3
               "CBC House Reef"        = "CBC House Reef",
               "CBC 30 South"          = "CBC 30 South",
               "South Reef 30 North"   = "South Reef 30 North",
               "South Reef 60 Central" = "S. Reef 60 C.")

strip_lineage <- strip_themed(
  background_x = elem_list_rect(fill = unname(lincols), colour = rep("black", 2)),
  text_x       = elem_list_text(colour = rep("white", 2), face = rep("bold", 2), size = rep(11, 2)))
strip_health <- strip_themed(
  background_x = elem_list_rect(fill = unname(dzcols), colour = rep("black", 2)),
  text_x       = elem_list_text(colour = rep("black", 2), face = rep("bold", 2), size = rep(11, 2)))
strip_site <- strip_themed(
  background_x = elem_list_rect(fill = unname(sitecols[site_order]), colour = rep("black", 5)),
  text_x       = elem_list_text(colour = c("black", "black", "white", "white", "white"),
                                face = rep("bold", 5), size = rep(7, 5)))   # smaller so full names fit the narrow CBC House / SR 60 panels


#1. Load data and build phyloseq object####

# ASV table
ASVtab <- read.csv("16S_ASV_table.csv",
                   header = T)
rownames(ASVtab) <- ASVtab$X
ASVtab <- subset(ASVtab,
                 !(X %in% c("B2",      # BLANK1 (no-template control)
                            "C3",      # BLANK2
                            "D4")))    # BLANK3
ASVtab <- ASVtab[,-c(1)]
rownames(ASVtab) <- trimws(rownames(ASVtab))
colnames(ASVtab) <- trimws(colnames(ASVtab))
ASVtabm <- as.matrix(ASVtab)

# Taxa table
taxtab <- read.csv("16S_taxa_table.csv",
                   header = T)
rownames(taxtab) <- taxtab$X
taxtab <- taxtab[,-c(1)]
rownames(taxtab) <- trimws(rownames(taxtab))
colnames(taxtab) <- trimws(colnames(taxtab))
taxtabm <- as.matrix(taxtab)

# Sample metadata
meta16S <- read.csv("16S_metadata.csv",
                    header = T,
                    stringsAsFactors = F)
rownames(meta16S) <- meta16S$lane
meta16S$Sample_well <- meta16S$lane
meta16S$Health_state <- factor(dplyr::recode(meta16S$health_state,
                                             "H" = "Healthy",
                                             "D" = "Diseased",
                                             .default = NA_character_),
                               levels = c("Healthy",
                                          "Diseased"))
meta16S$Lineage <- factor(dplyr::na_if(as.character(meta16S$lineage), "na"),
                          levels = c("1", "2"))
meta16S$Site <- factor(dplyr::recode(meta16S$site,
                                     "Lagoon_Reef"           = "CBC Lagoon Reef",
                                     "cbc_house_reef"        = "CBC House Reef",
                                     "House_reef"            = "CBC House Reef",
                                     "cbc_30_South"          = "CBC 30 South",
                                     "south_reef_30_North"   = "South Reef 30 North",
                                     "south_reef_60_central" = "South Reef 60 Central",
                                     .default = NA_character_),
                       levels = site_order)

# Checks: every coral sample has a health state, lineage and site; wells match the ASV table
meta_corals <- meta16S[rownames(meta16S) %in% rownames(ASVtab), ]
stopifnot(nrow(meta_corals) == nrow(ASVtab))
stopifnot(!anyNA(meta_corals$Health_state), !anyNA(meta_corals$Lineage), !anyNA(meta_corals$Site))
table(meta_corals$Health_state, meta_corals$Lineage)
table(meta_corals$Site)

# Make base phyloseq object
ps <- phyloseq(otu_table(ASVtabm,
                         taxa_are_rows = FALSE),
               sample_data(meta16S),
               tax_table(taxtabm))

# Save sequences separately
ASVseqs <- Biostrings::DNAStringSet(taxa_names(ps))
names(ASVseqs) <- taxa_names(ps)
ps <- merge_phyloseq(ps,
                     ASVseqs)
taxa_names(ps) <- paste0("ASV",
                         seq(ntaxa(ps)))

# Remove reads from eukaryotes/chloroplasts/mitochondria

keep_unassigned <- FALSE
if (keep_unassigned) {
  ps <- subset_taxa(ps, Kingdom %in% c("Bacteria", "Archaea"))   # drops Eukaryota and unclassified (NA) kingdom
  ps <- subset_taxa(ps, is.na(Order)  | Order  != "Chloroplast")
  ps <- subset_taxa(ps, is.na(Family) | Family != "Mitochondria")
} else {
  ps <- subset_taxa(ps, Kingdom != "Eukaryota")
  ps <- subset_taxa(ps, Order != "Chloroplast")
  ps <- subset_taxa(ps, Family != "Mitochondria")
}

# Remove taxa with no counts
ps <- prune_taxa(taxa_sums(ps) > 0,
                 ps)

# Make objects by lineage
psL1 <- subset_samples(ps,
                       Lineage == "1")
psL2 <- subset_samples(ps,
                       Lineage == "2")

# Make objects by disease state
psH <- subset_samples(ps,
                      Health_state == "Healthy")
psD <- subset_samples(ps,
                      Health_state == "Diseased")

# Remove taxa with no counts
psH <- prune_taxa(taxa_sums(psH) > 0,
                  psH)
psD <- prune_taxa(taxa_sums(psD) > 0,
                  psD)
HDshareASVs <- intersect(row.names(psH@tax_table),
                         row.names(psD@tax_table))
psL1 <- prune_taxa(taxa_sums(psL1) > 0,
                   psL1)
psL2 <- prune_taxa(taxa_sums(psL2) > 0,
                   psL2)


#2. Relative abundance objects + abundant-taxa filter####

psrel <- transform_sample_counts(ps,
                                 function(OTU) OTU/sum(OTU))
psHrel <- transform_sample_counts(psH,
                                  function(OTU) OTU/sum(OTU))
psDrel <- transform_sample_counts(psD,
                                  function(OTU) OTU/sum(OTU))
psL1rel <- transform_sample_counts(psL1,
                                   function(OTU) OTU/sum(OTU))
psL2rel <- transform_sample_counts(psL2,
                                   function(OTU) OTU/sum(OTU))

# Set thresholds (minabnd*100 % abundance in at least minsamp samples)
minabnd <- 0.01
minsamp <- 3

# Get taxa
keeptaxa <- apply(otu_table(psrel),
                  2,
                  function(x) {
                    sum(x >= minabnd) >= minsamp
                  })

# Prune
psrelmaj <- prune_taxa(keeptaxa,
                       psrel)

# Melt for ggplot
psreldf <- psmelt(psrel)
psrelmajdf <- psmelt(psrelmaj)


#3. Statistical analysis####

####PERMANOVA/PCoA####
# Both lineages
## Get distance matrix
psreldist <- phyloseq::distance(psrel,
                                method = "bray")

## Get sample data df
psreldistdf <- data.frame(sample_data(psrel))

## Run PERMANOVA 
psrelPERMAOV <- adonis2(psreldist ~ Health_state+Lineage+Site,
                        data = psreldistdf,
                        by = "terms")
psrelPERMAOV

# Output from the earlier run of this model (before 12/03/2026, no seed), for reference:
# Df SumOfSqs      R2      F Pr(>F)
# Health_state  1   0.5161 0.02753 1.7552  0.070 .
# Lineage       1   0.3313 0.01767 1.1265  0.313
# Site          4   2.3125 0.12337 1.9661  0.001 ***
# Residual     53  15.5847 0.83143
# Total        59  18.7446 1.00000

# Removed 12/07/2026 (12/03 additions), outputs kept for reference:
# Marginal, permutations restricted within sites (9,999):
#   Health_state F = 1.6816, R2 = 0.02638, p = 0.0763; Lineage F = 1.2056, R2 = 0.01891, p = 0.2535
# Health_state:Lineage (marginal, restricted): F = 1.0814, R2 = 0.01694, p = 0.3293
# betadisper Health_state: F = 3.7616, p = 0.0569; Lineage: F = 0.1211, p = 0.7301

## Do PCoA
psrelPCoA <- cmdscale(psreldist,
                      eig = T,
                      add = T)

## Calculate percent explained
psrelPCoApctexp <- (psrelPCoA$eig/sum(psrelPCoA$eig))*100

## Axis labels from the eigenvalues
pco1_lab <- sprintf("PCo1 (%.0f%% VE)", psrelPCoApctexp[1])
pco2_lab <- sprintf("PCo2 (%.0f%% VE)", psrelPCoApctexp[2])
pco1_lab; pco2_lab
# [1] "PCo1 (22% VE)"
# [1] "PCo2 (14% VE)"

## Add PCoAs to data frame
psrelPCoAdf <- data.frame(sample_data(psrel))
psrelPCoAdf$PCo1 <- psrelPCoA$points[,1]
psrelPCoAdf$PCo2 <- psrelPCoA$points[,2]

####Alpha diversity (Shannon index)####
# Script 4 also tests Shannon and Simpson for
# Supp Fig 2; check the two agree before reporting.
# Calculate Shannon index
shanind16S <- estimate_richness(ps,
                                measures = c("Shannon"))

# Add metadata
shanind16Sdf <- cbind(data.frame(sample_data(ps)),
                      shanind16S)

# LM/ANOVA
## Linear model
shanind16Smod <- lm(Shannon ~ Health_state*Lineage+Site,
                    data = shanind16Sdf)

## ANOVA
shanind16SAOV <- car::Anova(shanind16Smod,
                            type = "III")
shanind16SAOV

# Earlier output, for reference (treatment contrasts):
#                       Sum Sq Df F value    Pr(>F)
# (Intercept)          16.5381  1 52.9781 1.779e-09 ***
# Health_state          0.6792  1  2.1756    0.1462
# Lineage               0.3161  1  1.0126    0.3189
# Site                  1.6691  4  1.3367    0.2688
# Health_state:Lineage  0.4148  1  1.3289    0.2543
# Residuals            16.2327 52


####Differential abundance (ANCOM-BC2)####
# By disease state at ASV level
ancomhs <- ancombc2(data = psrel,
                    fix_formula = "Health_state",
                    prv_cut = 0)

# By disease state at genus level
ancomhsg <- ancombc2(data = psrel,
                     fix_formula = "Health_state",
                     tax_level = "Genus",
                     prv_cut = 0)

# Hits by health state (q < 0.05); Fig 6 uses ASV62, ASV217, ASV278, ASV774
ancomhs$res %>%
  dplyr::filter(q_Health_stateDiseased < 0.05) %>%
  dplyr::select(taxon, lfc_Health_stateDiseased, q_Health_stateDiseased) %>%
  dplyr::arrange(q_Health_stateDiseased)

ancomhsg$res %>%
  dplyr::filter(q_Health_stateDiseased < 0.05) %>%
  dplyr::select(taxon, lfc_Health_stateDiseased, q_Health_stateDiseased)


####Observed ASV richness per sample (Supp Table 2)####
# Added 12/03/2026: from the filtered object (no blanks, no chloroplast/mitochondria/
# eukaryote ASVs), so it matches Methods 2.4. Was calculated in Script 4 from unfiltered data.
asv_richness <- estimate_richness(ps, measures = "Observed")
asv_richness <- data.frame(Sample_well   = rownames(asv_richness),
                           Observed_ASVs = asv_richness$Observed)
asv_richness
write.csv(asv_richness, "SuppTable2_observed_ASVs.csv", row.names = FALSE)


#4. Plots####

####PCoA with lineage colors####
psrelPCoAplotl <- ggplot(data = psrelPCoAdf,
                         aes(x = PCo1,
                             y = PCo2)) +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "black") +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "black") +
  geom_point(aes(color = Lineage,
                 shape = Site)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_line(color = "black"),
        axis.text.x = element_text(color = "black",
                                   size = 11),
        axis.text.y = element_text(color = "black",
                                   size = 11),
        axis.title.x = element_text(color = "black",
                                    size = 11),
        axis.title.y = element_text(color = "black",
                                    size = 11),
        legend.position = "NONE",
        panel.border = element_rect(fill = NA)) +
  scale_x_continuous(name = pco1_lab,
                     limits = c(-0.6,
                                0.6)) +
  scale_y_continuous(name = pco2_lab,
                     limits = c(-0.6,
                                0.6)) +
  scale_color_manual(values = lincols) +
  scale_shape_manual(values = siteshapes)

psrelPCoAplotl
ggsave("16S PCoA plot lineage.png",
       plot = psrelPCoAplotl,
       width = 2.25,
       height = 2,
       units = "in",
       dpi = 1200)

####PCoA with disease colors####
psrelPCoAplotd <- ggplot(data = psrelPCoAdf,
                         aes(x = PCo1,
                             y = PCo2)) +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "black") +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "black") +
  geom_point(aes(color = Health_state,
                 shape = Site)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_line(color = "black"),
        axis.text.x = element_text(color = "black",
                                   size = 11),
        axis.text.y = element_text(color = "black",
                                   size = 11),
        axis.title.x = element_text(color = "black",
                                    size = 11),
        axis.title.y = element_text(color = "black",
                                    size = 11),
        legend.position = "NONE",
        panel.border = element_rect(fill = NA)) +
  scale_x_continuous(name = pco1_lab,
                     limits = c(-0.6,
                                0.6)) +
  scale_y_continuous(name = pco2_lab,
                     limits = c(-0.6,
                                0.6)) +
  scale_color_manual(values = dzcols_pts) +
  scale_shape_manual(values = siteshapes) +
  labs(color  = "Health State")

psrelPCoAplotd
ggsave("16S PCoA plot disease.png",
       plot = psrelPCoAplotd,
       width = 2.25,
       height = 2,
       units = "in",
       dpi = 1200)

####PCoA with disease colors by lineage####
psrelPCoAplotdl <- ggplot(data = psrelPCoAdf,
                          aes(x = PCo1,
                              y = PCo2)) +
  facet_wrap2(~ Lineage,
              nrow = 1,
              labeller = as_labeller(lin_labs),
              strip = strip_lineage) +
  geom_hline(yintercept = 0,
             linetype = "dashed",
             color = "black") +
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "black") +
  geom_point(aes(color = Health_state,     # Lineage in psrelPCoAplotl
                 shape = Site)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_line(color = "black"),
        axis.text.x = element_text(color = "black",
                                   size = 11),
        axis.text.y = element_text(color = "black",
                                   size = 11),
        axis.title.x = element_text(color = "black",
                                    size = 11),
        axis.title.y = element_text(color = "black",
                                    size = 11),
        legend.position = "NONE",
        panel.border = element_rect(fill = NA)) +
  scale_x_continuous(name = pco1_lab,
                     limits = c(-0.6,
                                0.6)) +
  scale_y_continuous(name = pco2_lab,
                     limits = c(-0.6,
                                0.6)) +
  scale_color_manual(values = dzcols_pts) +
  scale_shape_manual(values = siteshapes)

psrelPCoAplotdl
ggsave("16S PCoA plot disease lineage.png",
       plot = psrelPCoAplotdl,
       width = 4.5,
       height = 2.25,
       units = "in",
       dpi = 1200)

####PCoA legend (dummy plot) + combined PCoA figure####
# Legend-only plot: invisible points (alpha = 0) carry every Lineage, Health State and
# Site level, and override.aes makes the legend keys visible. ggnewscale lets lineage
# and health both use colour with separate legends. Every level is in the data, so
# every key is drawn (ggplot2 3.5+ drops keys for levels missing from the layer).
pcoa_leg_lin  <- data.frame(Lineage      = factor(c("1", "2"), levels = c("1", "2")))
pcoa_leg_dz   <- data.frame(Health_state = factor(c("Healthy", "Diseased"),
                                                  levels = c("Healthy", "Diseased")))
pcoa_leg_site <- data.frame(Site         = factor(site_order, levels = site_order))

pcoa_legend <- ggplot() +
  geom_point(data = pcoa_leg_lin,
             aes(x = 0, y = 0, color = Lineage),
             alpha = 0) +
  scale_color_manual(name = "Lineage",
                     values = lincols,
                     labels = lin_labs,
                     guide = guide_legend(order = 1,
                                          override.aes = list(alpha = 1, size = 3, shape = 16))) +
  ggnewscale::new_scale_color() +
  geom_point(data = pcoa_leg_dz,
             aes(x = 0, y = 0, color = Health_state),
             alpha = 0) +
  scale_color_manual(name = "Health",
                     values = dzcols_pts,
                     guide = guide_legend(order = 2,
                                          override.aes = list(alpha = 1, size = 3, shape = 16))) +
  geom_point(data = pcoa_leg_site,
             aes(x = 0, y = 0, shape = Site),
             alpha = 0) +
  scale_shape_manual(name = "Site",
                     values = siteshapes,
                     guide = guide_legend(order = 3,
                                          override.aes = list(alpha = 1, size = 3, color = "black"))) +
  theme_void() +
  theme(legend.position = "inside",            # legend fills the (empty) plot area
        legend.position.inside = c(0, 0.5),
        legend.justification = c(0, 0.5),
        legend.box = "vertical",
        legend.box.just = "left",
        legend.title = element_text(color = "black",
                                    size = 11,
                                    face = "bold"),
        legend.text = element_text(color = "black",
                                   size = 10),
        legend.key.size = unit(0.45, "cm"),
        legend.spacing.y = unit(0.3, "cm"))

pcoa_legend
ggsave("16S PCoA legend.png",
       plot = pcoa_legend,
       width = 2,
       height = 3.5,
       units = "in",
       dpi = 1200)

# Combined PCoA figure: A = lineage, B = health, C = health by lineage, legend on the right.
# The legend plot is tagged "" so only the three data panels get letters.
pcoa_design <- "
ABL
CCL
"
psrelPCoA_combined <- wrap_plots(A = psrelPCoAplotl,
                                 B = psrelPCoAplotd,
                                 C = psrelPCoAplotdl,
                                 L = pcoa_legend,
                                 design = pcoa_design,
                                 widths = c(1, 1, 0.8)) +
  plot_annotation(tag_levels = list(c("A.", "B.", "C.", ""))) &
  theme(plot.tag = element_text(size = 14,
                                face = "bold"))

psrelPCoA_combined
ggsave("16S PCoA combined.png",
       plot = psrelPCoA_combined,
       width = 7,
       height = 5,
       units = "in",
       dpi = 1200)

####Bar plots with annotation rows (match combined Fig 3)####
# Each panel gets two rows of coloured tiles under the bars showing the other two
# variables, as in Fig 3:
#   A (by lineage): Site, then Health
#   B (by site):    Lineage, then Health
#   C (by health):  Site, then Lineage
# Within each facet, samples are sorted by those two variables so the rows form blocks.
# ggnewscale gives each tile row its own fill scale. Panels hide their legends; one
# legend-only plot (bar_legend) supplies Genus, Site, Lineage and Health in a fixed order.

# Sample info for the annotation rows
samp16S <- data.frame(sample_data(psrel)) %>%
  dplyr::select(Sample_well, Lineage, Site, Health_state)

# Site names for the legend (as in Fig 3)
site_leg_labs <- c("CBC Lagoon Reef"       = "Lagoon Reef",
                   "CBC House Reef"        = "CBC House Reef",
                   "CBC 30 South"          = "CBC 30 South",
                   "South Reef 30 North"   = "South Reef 30 North",
                   "South Reef 60 Central" = "South Reef 60 Central")

# Fill scales (functions so every panel and the legend use identical scales)
sc_genus  <- function(...) scale_fill_hue(name = "Genus", na.value = "grey50", ...)
sc_site   <- function(...) scale_fill_manual(name = "Site", values = sitecols,
                                             limits = site_order, labels = site_leg_labs, ...)
sc_lin    <- function(...) scale_fill_manual(name = "Lineage", values = lincols,
                                             limits = c("1", "2"), labels = lin_labs, ...)
sc_health <- function(...) scale_fill_manual(name = "Health", values = dzcols,
                                             limits = c("Healthy", "Diseased"), ...)
ann_scales <- list(Site = sc_site, Lineage = sc_lin, Health_state = sc_health)

# Annotation row positions (below 0 on the y axis)
ann_h <- 0.06                   # height of each tile row
ann_y <- c(-ann_h / 2, -1.5 * ann_h)   # row 1 touches 0 (no gap, as in Fig 3); row 2 directly below

bar_theme <- theme(panel.grid.major = element_blank(),
                   panel.grid.minor = element_blank(),
                   panel.background = element_blank(),
                   axis.line = element_blank(),
                   axis.ticks.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.text.y = element_text(color = "black",
                                              size = 11),
                   axis.title.x = element_blank(),
                   axis.title.y = element_text(color = "black",
                                               size = 11),
                   legend.position = "none",
                   panel.border = element_rect(fill = NA, colour = "black"))

# Builds one panel: bars by Genus, faceted by facet_var, with two annotation rows
make_barplot <- function(facet_var, facet_labs, facet_strip, ann_vars) {
  # sample order: facet, then the two annotation variables
  well_order <- samp16S %>%
    dplyr::arrange(.data[[facet_var]], .data[[ann_vars[1]]], .data[[ann_vars[2]]]) %>%
    dplyr::pull(Sample_well)
  # one segment per Genus per sample (summing its ASVs), so the black outlines mark
  # genus boundaries instead of every ASV (same idea as the symbiont groups in Fig 3)
  bars <- psreldf %>%
    dplyr::group_by(Sample_well, Lineage, Site, Health_state, Genus) %>%
    dplyr::summarise(Abundance = sum(Abundance), .groups = "drop") %>%
    dplyr::mutate(Sample_well = factor(Sample_well, levels = well_order))
  ann  <- samp16S %>% dplyr::mutate(Sample_well = factor(Sample_well, levels = well_order))

  p <- ggplot(data = bars,
              aes(x = Sample_well,
                  y = Abundance)) +
    facet_grid2(cols = vars(.data[[facet_var]]),
                scales = "free_x",
                space = "free_x",
                labeller = if (is.null(facet_labs)) "label_value" else as_labeller(facet_labs),
                strip = facet_strip) +
    geom_col(aes(fill = Genus),
             width = 1,              # bars touch, as in Fig 3
             colour = "black",       # thin black outline, as in Fig 3
             linewidth = 0.08) +
    sc_genus()

  for (i in 1:2) {
    v <- ann_vars[i]
    p <- p +
      ggnewscale::new_scale_fill() +
      geom_tile(data = ann,
                aes(x = Sample_well,
                    y = !!ann_y[i],             # !! fixes the value for this row
                    fill = !!rlang::sym(v)),
                width = 1,
                height = ann_h,
                colour = "black",       # black outline around each cell, as in Fig 3
                linewidth = 0.2,
                inherit.aes = FALSE) +
      ann_scales[[v]]()
  }

  p +
    scale_y_continuous(breaks = seq(0, 1, 0.25)) +
    coord_cartesian(ylim = c(-2 * ann_h, 1),    # room for the two tile rows below 0
                    expand = FALSE) +           # no padding above 1.00
    labs(x = "Sample",
         y = "Relative abundance") +
    bar_theme
}

####Bar plot by lineage####
relbarplotl <- make_barplot(facet_var   = "Lineage",
                            facet_labs  = lin_labs,
                            facet_strip = strip_lineage,
                            ann_vars    = c("Site", "Health_state"))
relbarplotl
ggsave("16S barplot lineage.png",
       plot = relbarplotl,
       width = 5,
       height = 2.3,
       units = "in",
       dpi = 1200)

####Bar plot by site####
relbarplots <- make_barplot(facet_var   = "Site",
                            facet_labs  = site_labs,
                            facet_strip = strip_site,
                            ann_vars    = c("Lineage", "Health_state"))
relbarplots
ggsave("16S barplot site.png",
       plot = relbarplots,
       width = 8.5,     # wider so the full site names fit in the strips
       height = 2.5,
       units = "in",
       dpi = 1200)

####Bar plot by disease####
relbarplotd <- make_barplot(facet_var   = "Health_state",
                            facet_labs  = NULL,
                            facet_strip = strip_health,
                            ann_vars    = c("Site", "Lineage"))
relbarplotd
ggsave("16S barplot disease.png",
       plot = relbarplotd,
       width = 5,
       height = 2.3,
       units = "in",
       dpi = 1200)

####Bar plot legend (dummy plot)####
# Invisible tiles (alpha = 0) carry every level; override.aes makes the keys visible.
# Genus names in italics (guide-level theme needs ggplot2 3.5+).
leg_genus  <- data.frame(Genus = unique(psreldf$Genus))
leg_site   <- data.frame(Site = factor(site_order, levels = site_order))
leg_lin    <- data.frame(Lineage = factor(c("1", "2"), levels = c("1", "2")))
leg_health <- data.frame(Health_state = factor(c("Healthy", "Diseased"),
                                               levels = c("Healthy", "Diseased")))
leg_keys <- list(alpha = 1, colour = "black", linewidth = 0.3)   # black key outlines, as in Fig 3

bar_legend <- ggplot() +
  geom_tile(data = leg_genus, aes(x = 0, y = 0, fill = Genus), alpha = 0) +
  sc_genus(guide = guide_legend(order = 1, nrow = 3, override.aes = leg_keys,   # 3 rows = 3 columns
                                theme = theme(legend.text = element_text(face = "italic")))) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = leg_site, aes(x = 0, y = 0, fill = Site), alpha = 0) +
  sc_site(guide = guide_legend(order = 2, nrow = 3, override.aes = leg_keys)) +   # 3 rows = 2 columns
  ggnewscale::new_scale_fill() +
  geom_tile(data = leg_lin, aes(x = 0, y = 0, fill = Lineage), alpha = 0) +
  sc_lin(guide = guide_legend(order = 3, ncol = 1, override.aes = leg_keys)) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = leg_health, aes(x = 0, y = 0, fill = Health_state), alpha = 0) +
  sc_health(guide = guide_legend(order = 4, ncol = 1, override.aes = leg_keys)) +
  theme_void() +
  theme(legend.position = "inside",            # legend fills the (empty) plot area
        legend.position.inside = c(0.5, 0.5),
        legend.justification = c(0.5, 0.5),
        legend.box = "horizontal",
        legend.box.just = "top",
        legend.title = element_text(color = "black",
                                    size = 11,
                                    face = "bold"),
        legend.text = element_text(color = "black",
                                   size = 10),
        legend.key.size = unit(0.4, "cm"),
        legend.key.spacing.x = unit(0.15, "cm"),   # gap between key columns within a legend
        legend.spacing.x = unit(0.5, "cm"))        # gap between the four legends

bar_legend

####Combined bar plots (A = lineage, B = site, C = health), legend on the bottom####
# Legend plot is tagged "" so only the three panels get letters.
# wrap_elements(full = ...) lets the legend use the full figure width (including the space
# under the y-axis labels), so it is centred on the whole figure rather than on the panels.
relbarplot_combined <- (relbarplotl / relbarplots / relbarplotd / wrap_elements(full = bar_legend)) +
  plot_layout(heights = c(1, 1, 1, 0.35)) +   # legend row is shorter now (3 rows)
  plot_annotation(tag_levels = list(c("A.", "B.", "C.", ""))) &   # A. B. C. (as in Fig 3)
  theme(plot.tag = element_text(size = 14,
                                face = "bold"))

relbarplot_combined
ggsave("16S barplots combined.png",
       plot = relbarplot_combined,
       width = 250,     # same size as the combined Fig 3 (250 x 240 mm); wide enough for the
       height = 240,    #   3-column Genus + 2-column Site legend
       units = "mm",
       dpi = 1200)

####Heatmap for differentially abundant ASVs by disease state####

da_asvs <- c("ASV217", "ASV278", "ASV62", "ASV774")   # bottom to top
da_asvs

hm_well_order <- samp16S %>%
  dplyr::arrange(Health_state, Site, Lineage) %>%
  dplyr::pull(Sample_well)

hm_df <- psreldf %>%
  dplyr::filter(OTU %in% da_asvs) %>%
  dplyr::mutate(y = match(OTU, da_asvs),
                Sample_well = factor(Sample_well, levels = hm_well_order))

hm_ann <- samp16S %>%
  dplyr::mutate(Sample_well = factor(Sample_well, levels = hm_well_order))

hm_ann_h <- 0.5   # height of each annotation row (ASV rows are 1)

DAASVsplot <- ggplot() +
  facet_wrap2(~ Health_state,
              nrow = 1,
              scales = "free_x",
              strip = strip_health) +
  geom_tile(data = hm_df,
            aes(x = Sample_well,
                y = y,
                fill = Abundance)) +
  scale_fill_viridis_c(name = "Relative\nAbundance",
                       guide = guide_colourbar(order = 1,
                                               ticks.colour = "black",
                                               barheight = unit(1.1, "in"),
                                               barwidth = unit(0.15, "in"))) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = hm_ann,
            aes(x = Sample_well,
                y = hm_ann_h / 2,          # Site row, directly under the ASV rows
                fill = Site),
            height = hm_ann_h,
            colour = "black",              # black outline around each cell, as in the bar plots
            linewidth = 0.2) +
  sc_site(guide = guide_legend(order = 2, nrow = 2,       # 2 rows = 3 columns
                               position = "bottom",     # per-guide position (ggplot2 3.5+)
                               override.aes = leg_keys)) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = hm_ann,
            aes(x = Sample_well,
                y = -hm_ann_h / 2,         # Lineage row, under the Site row
                fill = Lineage),
            height = hm_ann_h,
            colour = "black",
            linewidth = 0.2) +
  sc_lin(guide = guide_legend(order = 3, nrow = 2,
                              position = "bottom",
                              override.aes = leg_keys)) +
  scale_x_discrete(expand = c(0, 0)) +   # tiles touch the panel edges (no padding)
  scale_y_continuous(breaks = c(-hm_ann_h / 2, hm_ann_h / 2, seq_along(da_asvs)),
                     labels = c("Lineage", "Site", da_asvs),
                     expand = c(0, 0)) +
  coord_cartesian(ylim = c(-hm_ann_h, length(da_asvs) + 0.5)) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(color = "black",
                                   size = 11),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        legend.box = "horizontal",                 # Site and Lineage side by side at the bottom
        legend.justification.bottom = "center",
        legend.box.just = "top",
        legend.title.position = "top",             # title above the bar
        legend.title = element_text(color = "black",
                                    size = 10,
                                    face = "bold"),
        legend.text = element_text(color = "black",
                                   size = 9),
        legend.key.size = unit(0.35, "cm"),
        legend.spacing.x = unit(0.6, "cm"),        # gap between the Site and Lineage legends
        panel.border = element_rect(fill = NA, colour = "black"))

DAASVsplot
ggsave("Heatmap healthy vs diseased all.png",
       plot = DAASVsplot,
       width = 6.5,     # colour bar on the right only
       height = 3.3,    # taller for the annotation rows and the Site/Lineage legend below
       units = "in",
       dpi = 1200)

