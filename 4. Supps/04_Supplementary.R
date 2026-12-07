############################################################################################################################################################
#BZDZ Paper - Script 4 of 4: Supplementary figures/tables and archived (not used) code
#James Schipfer, 08/28/2026
#Edited by Heather Donnelly, 11/09/2026 and 11/18/2026
#Edited 11/30/2026: split from the master script; standalone (no other script needs to run first)
#
#PART A - Supplementary
#  A1. Supp Fig 2: 16S alpha diversity (Shannon, Simpson) by lineage, site, health + stats
#  A2. Supp Table 2 ASV counts: now made in Script 3 (filtered object)
#PART B - Not used / archived (kept for reference; not reported in the manuscript)
#  B1. Host genomics dendrograms (H-clust; final version used Ally Swank's pipeline)
#  B2. Whole-genome dendrogram (Belize + Panama)
#  B3. Old corallite density -> disease glm and prediction plot (old Fig 4C)
#  B4. Depth vs corallite density scatter (old Fig 3B)
#  B5. Corallite density by disease state x site (fixed effects)
#  B6. Kernel density depth distributions by site
#  B7. Old Lineage ID Results statistics (chi-square, Wilcoxon depth tests)
#  B8. Previous Table 2 (fixed-effects models with depth)

setwd("~/Documents/Postdoc/Belize/Disease/R/4. Supps")

#Load in Packages: ####
library(tidyverse)   # ggplot2, dplyr, tidyr, stringr, readr, tibble, forcats
library(phyloseq)    # 16S phyloseq object; estimate_richness()
library(patchwork)   # combined Supp Fig 2
library(ggeffects)   # ggpredict() for B3
library(dendextend)  # labels_colors(), set() for dendrograms
# Also installed (called with ::, no library() needed): ragg

####Color palettes####
# Same base colors as Scripts 1-3.
col_L1       <- "#127088"   # Lineage 1 (blue)
col_L2       <- "#C85729"   # Lineage 2 (orange)
col_noL      <- "gray90"    # no lineage call
col_healthy  <- "#8D9A6B"
col_diseased <- "wheat1"

lineage_cols      <- c("1" = col_L1, "2" = col_L2, "NA" = col_noL)                  # Part B plots (lineage coded 1/2)
lineage_cols_its2 <- c("Lineage 1" = col_L1, "Lineage 2" = col_L2, "NA" = col_noL)  # Supp Fig 2 (lineage coded "Lineage 1/2")
health_cols       <- c("Healthy" = col_healthy, "Diseased" = col_diseased)
# Edited 12/03/2026: sites shaded by latitude, light (north) to dark (south),
# matching the site shading in Figs 1, 3 and 5. Order: Lagoon, CBC House, CBC 30 S, SR 30 N, SR 60 C.
# Names must match the SHORT site labels set further down (alpha_df_clean$site),
# not the full site names, or scale_fill_manual() finds no match and fills every box grey.
site_cols_shannon_simpson <- c("Lagoon"    = "#f0f0f0",
                               "CBC House" = "#bdbdbd",
                               "CBC 30 S"  = "#969696",
                               "SR 30 N"   = "#636363",
                               "SR 60 C"   = "#252525")            # Supp Fig 2 (greys, north to south)

# Edited 12/03/2026: box fill opacity for Supp Fig 2. Was 0.6, which lightened the lineage
# colors to teal/salmon so they no longer matched col_L1/col_L2 in the main figures.
box_alpha <- 1

#read in host data (used in Part B)####
data <- data.frame(read.csv('bz_r.csv', header = T))
data$lineage <- factor(data$lineage)
data$health.state <- factor(data$health_state,
                            levels = c("H", "D"),
                            labels = c("Healthy", "Diseased"))
data$site <- factor(data$site)


#Supp Figure 1 - dendograms####

####B1. Host genomics dendrograms (H-clust code in folder; final version used Ally Swank's pipeline)####

#Load in data
BZDZ_ANGSD_Metadata <- read.csv("BZDZ_ANGSD_Metadata_No74.csv")

bams=data.frame(read.table("bams", header=FALSE)) # list of bam files
colnames(bams)<- "bam"
head(bams)

i2p=read.table("BZDZ_ANGSD_Metadata_No74.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) # table of individual assignments to populations; must be in the same order as samples in the bam list or vcf file.
head(i2p)

i2p = i2p %>%
  unite("id_site_depth",c('SampleID',"Site","Actual_depth","lineage","health_state"), sep = "_", na.rm = FALSE, remove = FALSE)

m <- match(bams$bam, i2p$bam)

#Show BAMs that are dropped because they are not in the metadata
bams$bam[is.na(m)]

#Save logical vector for filtering matrices later
keep <- !is.na(m)

#Save matched metadata
i2p_keep <- i2p[m[keep], ]
bams_keep <- bams[keep, , drop = FALSE]

######## cluster dendrograms with ANGSD ########
# make first cluster dendrograms with all samples to figure out clones

ma = as.matrix(read.table("myresult.ibsMat"))

#Filter matrix to only samples with metadata
ma <- ma[keep, keep]

colnames(ma) <- i2p_keep$id_site_depth
rownames(ma) <- i2p_keep$id_site_depth
head(ma)

which(is.na(ma), arr.ind = TRUE)

hc=hclust(as.dist(ma),"ave")
plot(hc,cex=0.5)  # this shows how similar clones are
abline(h=0.15, col='grey', lwd=1.5, lty=2)

###############################################################################
ma2 = as.matrix(read.table("myresult2.ibsMat"))

# Filter matrix to only samples with metadata
ma2 <- ma2[keep, keep]

colnames(ma2) <- i2p_keep$id_site_depth
rownames(ma2) <- i2p_keep$id_site_depth
head(ma2)

which(is.na(ma2), arr.ind = TRUE)
#                             row col
#BZ27_south reef 30 North_7.9  46  19
#BZ35_cbc House reef_3.5       50  19
#BZ27_south reef 30 North_7.9  53  19
#BZ27_south reef 30 North_7.9  19  46
#BZ27_south reef 30 North_7.9  19  50
#BZ27_south reef 30 North_7.9  19  53

ids_to_remove <- unique(c(rownames(ma2)[which(is.na(ma2), arr.ind = TRUE)[,1]], colnames(ma2)[which(is.na(ma2), arr.ind = TRUE)[,2]]))
ids_to_remove # remove all of these from main metadata file too by putting "y" in the remove_lowquality column
# [1] "BZ27_south reef 30 North_7.9_NA_D"
# [2] "BZ35_cbc House reef_3.5_NA_D"
# [3] "BZ27_south reef 30 North_7.9_2_D"

i2p_keep$remove_lowquality[i2p_keep$id_site_depth %in% ids_to_remove] <- "y"

ma2_nona = ma2[!rownames(ma2) %in% ids_to_remove, !colnames(ma2) %in% ids_to_remove]

hc2=hclust(as.dist(ma2_nona),"ave")
plot(hc2,cex=0.5)  # this shows how similar clones are
abline(h=0.13, col='red', lwd=1.5, lty=2)

#list the samples below 0.13
clones <- rownames(ma2_nona)[hc2$height < 0.13]
clones
# [1] "BZ3_cbc 30 South_9.9_2"
# [2] "BZ2_cbc 30 South_10_2"
# [3] "BZ4_cbc 30 South_9.9_2"
# [4] "129_Cristobal Island_35_3"

#clones
grp <- cutree(hc2, h=0.13)
tab <- sort(table(grp), decreasing=TRUE)

clone_groups <- tab[tab > 1]      # groups with >1 sample
clone_groups
clone_ids <- names(grp)[grp %in% as.integer(names(clone_groups))]
clone_ids

# load("16S and H-clust environment")
# ^ Commented out 11/30/2026: loading a saved workspace here overwrites objects
#   created above (data, palettes, ps, etc.). Load it in a fresh session if needed.

###########Round 2 with no clones###########

BZDZ_ANGSD_noclones_Metadata <- read.csv("BZDZ_ANGSD_noclones_Metadata.csv")

bams=data.frame(read.table("bams.final", header=FALSE)) # list of bam files
colnames(bams)<- "bam"
head(bams)

i2p=read.table("BZDZ_ANGSD_noclones_Metadata.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) # must be in the same order as samples in the bam list or vcf file.
head(i2p)

i2p = i2p %>%
  unite("id_site_depth",c('SampleID',"Site","Actual_depth","lineage"), sep = "_", na.rm = FALSE, remove = FALSE)

i2p = i2p[match(bams$bam, i2p$bam), ]

######## cluster dendrograms with ANGSD ########
ma = as.matrix(read.table("myresult2.noclones.ibsMat"))
colnames(ma)=i2p$id_site_depth
rownames(ma)=i2p$id_site_depth
head(ma)

which(is.na(ma), arr.ind = TRUE)

hc=hclust(as.dist(ma),"ave")
plot(hc,cex=0.5)  # this shows how similar clones are

###############################################################################
ma2 = as.matrix(read.table("myresult2.noclones.ibsMat"))
colnames(ma2)=i2p$id_site_depth
rownames(ma2)=i2p$id_site_depth
head(ma2)

which(is.na(ma2), arr.ind = TRUE)

ids_to_remove <- unique(c(rownames(ma2)[which(is.na(ma2), arr.ind = TRUE)[,1]], colnames(ma2)[which(is.na(ma2), arr.ind = TRUE)[,2]]))
ids_to_remove # remove all of these from main metadata file too by putting "y" in the remove_lowquality column
#0

i2p$remove_lowquality[i2p$id_site_depth %in% ids_to_remove] <- "y"

ma2_nona = ma2[!rownames(ma2) %in% ids_to_remove, !colnames(ma2) %in% ids_to_remove]
hc2=hclust(as.dist(ma2_nona),"ave")

# color Panama labels
# Changed 11/30/2026: was i2p_keep (round 1), whose labels also include health state,
# so they never matched these round 2 labels and every leaf came out black.
# Assumes the no-clones metadata has a `region` column, like round 1.
dend <- as.dendrogram(hc2)
leaf_region <- i2p$region[match(labels(dend), i2p$id_site_depth)]
labels_colors(dend) <- ifelse(leaf_region == "Panama", "#CC79A7", "black")
dend <- set(dend, "labels_cex", 0.5)

par(mar = c(12, 4, 2, 1))
plot(dend, ylab = "Height")

floor_h <- -0.03                      # just below the lowest merge (~0.18)
dend_zoom <- dendrapply(dend, function(n) {
  if (is.leaf(n)) attr(n, "height") <- floor_h
  n
})

# Save (png() now opens BEFORE plotting; previously it opened after, producing an empty file)
png("SupFig1Adendrogram.png", width = 8, height = 3, units = "in", res = 1200)
par(mar = c(12, 4, 2, 1))
plot(dend_zoom, ylim = c(floor_h, .35), ylab = "Height")
dev.off()


####B2. Whole-genome dendrogram (Belize + Panama)####
#load in files
bams=data.frame(read.table("wgbams", header=FALSE)) # list of bam files
colnames(bams)<- "bam"
head(bams)

metadata=read.table("BZ_metadata.csv",sep=",",header=TRUE, na.strings=c(""," ", "NA")) # must be in the same order as samples in the bam list or vcf file.
metadata <- as.data.frame(metadata)
head(metadata)
str(metadata)

# sort metadata in the same order as bams
# Extract just the BAM filename from both
bams$bam_name <- basename(bams$bam)
metadata$bam_name <- basename(metadata$bam)

# Match using the filename rather than the path
metadata <- metadata[match(bams$bam_name, metadata$bam_name), ,
                     drop = FALSE]
head(metadata)

metadata = metadata %>%
  unite("id_site_depth",c('SampleID',"Site","Depth","Lineage"), sep = "_", na.rm = FALSE, remove = FALSE)

panama_sites <- c("CI", "HP", "SP")
metadata$Region <- ifelse(metadata$Site %in% panama_sites, "Panama", "Belize")

# make cluster dendrogram
ma = as.matrix(read.table("wgmyresult.ibsMat"))
colnames(ma)=metadata$id_site_depth
rownames(ma)=metadata$id_site_depth
head(ma)

which(is.na(ma), arr.ind = TRUE)

hc2=hclust(as.dist(ma),"ave")
dend <- as.dendrogram(hc2)
leaf_region <- metadata$Region[match(labels(dend), metadata$id_site_depth)]

labels_colors(dend) <- ifelse(leaf_region == "Panama", "#CC79A7", "black")
dend <- set(dend, "labels_cex", 0.5)

par(mar = c(10, 4, 2, 1))   # extra bottom margin for long labels
plot(dend, ylab = "Height")

# Save (png() now opens BEFORE plotting; previously it opened after, producing an empty file)
png("SuppFig1b_WG_dendrogram.png", width = 8, height = 3, units = "in", res = 1200)
par(mar = c(10, 4, 2, 1))
plot(dend, ylab = "Height")
dev.off()


############################################################################################################################################################
#Supp FIGURE 2 - 16S alpha diversity: Shannon and Simpson by lineage, site, health####

####Setup - rebuild 16S phyloseq + alpha diversity from CSVs####
# Edited 12/03/2026: built exactly as in Script 3 so the alpha-diversity stats use the same
# samples and ASVs as the rest of the 16S analysis:
#   - blanks are wells B2, C3, D4 (the old code dropped "BLANK1-3", which are not row names)
#   - metadata rows matched by the `lane` column (well ID), as in Script 3
#   - eukaryote, chloroplast and mitochondrial ASVs removed (Methods 2.4)
#   - all 60 colonies now have a lineage call, so none are dropped for missing lineage
#     (the old run had n = 40)
library(car)       # Anova(), Type III tests
library(emmeans)   # Tukey-adjusted site comparisons, as for ITS2 Shannon

asv <- read.csv("16S_ASV_table.csv", header = TRUE)
rownames(asv) <- trimws(asv$X)
asv <- asv[!(rownames(asv) %in% c("B2", "C3", "D4")), -1]   # drop blanks and the ID column
colnames(asv) <- trimws(colnames(asv))

taxa <- read.csv("16S_taxa_table.csv", header = TRUE)
rownames(taxa) <- trimws(taxa$X)
taxa <- taxa[, -1]
colnames(taxa) <- trimws(colnames(taxa))

meta <- read.csv("16S_metadata.csv", header = TRUE, stringsAsFactors = FALSE)
rownames(meta) <- meta$lane
meta <- meta[rownames(meta) %in% rownames(asv), ]
meta$lineage <- factor(dplyr::recode(as.character(meta$lineage), "1" = "Lineage 1", "2" = "Lineage 2"),
                       levels = c("Lineage 1", "Lineage 2"))
meta$health_state <- factor(dplyr::recode(meta$health_state, "H" = "Healthy", "D" = "Diseased"),
                            levels = c("Healthy", "Diseased"))
# Short site labels, north to south (these names must match site_cols_shannon_simpson)
meta$site <- factor(dplyr::recode(meta$site,
                                  "Lagoon_Reef"           = "Lagoon",
                                  "cbc_house_reef"        = "CBC House",
                                  "House_reef"            = "CBC House",
                                  "cbc_30_South"          = "CBC 30 S",
                                  "south_reef_30_North"   = "SR 30 N",
                                  "south_reef_60_central" = "SR 60 C"),
                    levels = c("Lagoon", "CBC House", "CBC 30 S", "SR 30 N", "SR 60 C"))
stopifnot(!anyNA(meta$lineage), !anyNA(meta$health_state), !anyNA(meta$site))

ps16 <- phyloseq(otu_table(as.matrix(asv), taxa_are_rows = FALSE),
                 sample_data(meta),
                 tax_table(as.matrix(taxa)))
ps16 <- subset_taxa(ps16, Kingdom != "Eukaryota")
ps16 <- subset_taxa(ps16, Order != "Chloroplast")
ps16 <- subset_taxa(ps16, Family != "Mitochondria")
ps16 <- prune_taxa(taxa_sums(ps16) > 0, ps16)
ps16 <- prune_samples(sample_sums(ps16) > 0, ps16)

# Outlier: Methods 2.4 says one outlier sample (B5) was removed. Set to FALSE to keep it.
# If it stays removed, the Methods should say why (e.g. very low reads after filtering).
drop_outlier <- FALSE
sample_sums(ps16)["B5"]   # check its read count after filtering

# B5 
# 83660 

if (drop_outlier) ps16 <- prune_samples(sample_names(ps16) != "B5", ps16)

# Shannon + Simpson (raw counts)
alpha_div_clean <- estimate_richness(ps16, measures = c("Shannon", "Simpson"))
alpha_df_clean  <- cbind(alpha_div_clean, data.frame(sample_data(ps16)))
nrow(alpha_df_clean)   # report this n in Methods 2.4 (60, or 59 without B5)

# [1] 60

####Supp Fig 2 stats - same model as ITS2 Shannon (Methods 2.4)####
# index ~ health state x lineage + site, Type III sums of squares.
# Sum-to-zero contrasts are needed for Type III main effects to be meaningful.
alpha_contr <- list(health_state = "contr.sum", lineage = "contr.sum", site = "contr.sum")

shan_mod <- lm(Shannon ~ health_state * lineage + site, data = alpha_df_clean, contrasts = alpha_contr)
car::Anova(shan_mod, type = "III")   # report F(df1, df2) and p for each term

# Anova Table (Type III tests)
# 
# Response: Shannon
# Sum Sq Df  F value Pr(>F)    
# (Intercept)          186.189  1 596.4383 <2e-16 ***
#   health_state           0.540  1   1.7284 0.1944    
# lineage                0.065  1   0.2078 0.6504    
# site                   1.669  4   1.3367 0.2688    
# health_state:lineage   0.415  1   1.3289 0.2543    
# Residuals             16.233 52                    
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

emmeans(shan_mod, pairwise ~ site, adjust = "tukey")

# $emmeans
# site      emmean    SE df lower.CL upper.CL
# Lagoon      2.02 0.151 52     1.72     2.33
# CBC House   2.36 0.204 52     1.95     2.77
# CBC 30 S    2.14 0.159 52     1.82     2.46
# SR 30 N     2.27 0.158 52     1.95     2.59
# SR 60 C     1.74 0.248 52     1.25     2.24
# 
# Results are averaged over the levels of: health_state, lineage 
# Confidence level used: 0.95 
# 
# $contrasts
# contrast             estimate    SE df t.ratio p.value
# Lagoon - CBC House    -0.3400 0.252 52  -1.351  0.6610
# Lagoon - CBC 30 S     -0.1155 0.223 52  -0.518  0.9851
# Lagoon - SR 30 N      -0.2470 0.219 52  -1.130  0.7899
# Lagoon - SR 60 C       0.2779 0.294 52   0.944  0.8781
# CBC House - CBC 30 S   0.2245 0.275 52   0.817  0.9241
# CBC House - SR 30 N    0.0931 0.266 52   0.350  0.9967
# CBC House - SR 60 C    0.6180 0.336 52   1.840  0.3621
# CBC 30 S - SR 30 N    -0.1315 0.204 52  -0.644  0.9670
# CBC 30 S - SR 60 C     0.3934 0.264 52   1.492  0.5723
# SR 30 N - SR 60 C      0.5249 0.279 52   1.884  0.3384
# 
# Results are averaged over the levels of: health_state, lineage 
# P value adjustment: tukey method for comparing a family of 5 estimates  

simp_mod <- lm(Simpson ~ health_state * lineage + site, data = alpha_df_clean, contrasts = alpha_contr)
car::Anova(simp_mod, type = "III")

# Anova Table (Type III tests)
# 
# Response: Simpson
# Sum Sq Df   F value Pr(>F)    
# (Intercept)          24.2774  1 1133.6989 <2e-16 ***
#   health_state          0.0131  1    0.6140 0.4368    
# lineage               0.0037  1    0.1738 0.6785    
# site                  0.0712  4    0.8318 0.5111    
# health_state:lineage  0.0001  1    0.0035 0.9532    
# Residuals             1.1135 52                     
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

emmeans(simp_mod, pairwise ~ site, adjust = "tukey")

# $emmeans
# site      emmean     SE df lower.CL upper.CL
# Lagoon     0.751 0.0397 52    0.671    0.831
# CBC House  0.799 0.0533 52    0.692    0.906
# CBC 30 S   0.758 0.0417 52    0.675    0.842
# SR 30 N    0.808 0.0413 52    0.725    0.891
# SR 60 C    0.687 0.0650 52    0.556    0.817
# 
# Results are averaged over the levels of: health_state, lineage 
# Confidence level used: 0.95 
# 
# $contrasts
# contrast             estimate     SE df t.ratio p.value
# Lagoon - CBC House   -0.04827 0.0659 52  -0.732  0.9480
# Lagoon - CBC 30 S    -0.00713 0.0584 52  -0.122  0.9999
# Lagoon - SR 30 N     -0.05693 0.0572 52  -0.995  0.8565
# Lagoon - SR 60 C      0.06437 0.0771 52   0.835  0.9184
# CBC House - CBC 30 S  0.04114 0.0719 52   0.572  0.9786
# CBC House - SR 30 N  -0.00866 0.0697 52  -0.124  0.9999
# CBC House - SR 60 C   0.11264 0.0879 52   1.281  0.7040
# CBC 30 S - SR 30 N   -0.04980 0.0535 52  -0.931  0.8834
# CBC 30 S - SR 60 C    0.07150 0.0691 52   1.035  0.8379
# SR 30 N - SR 60 C     0.12130 0.0730 52   1.663  0.4655
# 
# Results are averaged over the levels of: health_state, lineage 
# P value adjustment: tukey method for comparing a family of 5 estimates 


# Residual checks (Simpson is bounded 0-1 and left-skewed; if residuals look poor,
# say so or use a transformation/beta regression)
par(mfrow = c(2, 2)); plot(shan_mod); plot(simp_mod); par(mfrow = c(1, 1))

# Previous one-way ANOVAs (n = 40; not comparable to the ITS2 analysis), kept for reference:
# Shannon: lineage F = 0.3627, p = 0.5506; site F = 1.9807, p = 0.119; health F = 0.2798, p = 0.5999
# Simpson: lineage F = 0.1521, p = 0.6987; site F = 1.5425, p = 0.2114; health F = 0.5872, p = 0.4482

####Supp Fig 2 - Combined alpha diversity figure (A-F)####

# One boxplot panel; xvar = grouping column, yvar = "Shannon" or "Simpson"
fig6_box <- function(xvar, yvar, cols, xlab, ylab, legend_title, angle = 0) {
  p <- ggplot(alpha_df_clean,
              aes(x = .data[[xvar]], y = .data[[yvar]], fill = .data[[xvar]])) +
    geom_boxplot(alpha = box_alpha, colour = "black", outlier.shape = NA, linewidth = 0.3) +
    geom_jitter(width = 0, size = 1.5, alpha = 0.3, shape = 16) +
    scale_fill_manual(values = cols, name = legend_title) +
    labs(x = xlab, y = ylab) +
    theme_bw(base_size = 10) +
    theme(
      plot.tag        = element_text(size = 14, face = "bold"),
      axis.text       = element_text(colour = "black", size = 9),
      axis.title      = element_text(size = 10),
      legend.title    = element_text(size = 9, face = "bold"),
      legend.text     = element_text(size = 8),
      legend.key.size = unit(4, "mm"),
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      panel.grid      = element_blank()
    )
  if (angle != 0) p <- p + theme(axis.text.x = element_text(angle = angle, hjust = 1))
  p
}

# Row 1: lineage (A, B)
fig6_row1 <- fig6_box("lineage", "Shannon", lineage_cols_its2, "Lineage", "Shannon Diversity", "Lineage") +
  fig6_box("lineage", "Simpson", lineage_cols_its2, "Lineage", "Simpson Diversity", "Lineage") +
  plot_layout(guides = "collect")

# Row 2: site (C, D)
fig6_row2 <- fig6_box("site", "Shannon", site_cols_shannon_simpson, "Site", "Shannon Diversity", "Site", angle = 30) +
  fig6_box("site", "Simpson", site_cols_shannon_simpson, "Site", "Simpson Diversity", "Site", angle = 30) +
  plot_layout(guides = "collect")

# Row 3: health state (E, F)
fig6_row3 <- fig6_box("health_state", "Shannon", health_cols, "Health State", "Shannon Diversity", "Health State") +
  fig6_box("health_state", "Simpson", health_cols, "Health State", "Simpson Diversity", "Health State") +
  plot_layout(guides = "collect")

# Stack rows and tag A-F
fig6 <- fig6_row1 / fig6_row2 / fig6_row3 +
  plot_annotation(tag_levels = "A", tag_suffix = ".") &
  theme(plot.tag = element_text(size = 14))

fig6

ggsave("SuppFig2_alpha_diversity.png", fig6,
       width = 170, height = 230, units = "mm",
       dpi = 1200, device = ragg::agg_png, bg = "white")



#Sup TABLE 2 - Observed ASV counts per sample####
# Moved 12/03/2026 to Script 3, which calculates it from the filtered 16S object
# (no blanks, no chloroplast/mitochondria/eukaryote ASVs). Output: SuppTable2_observed_ASVs.csv

############################################################################################################################################################



#B3. Old corallite density -> disease glm and prediction plot (old Fig 4C)####
#Step 1: make health status binary (0,1)
data_binary <- na.omit(data) %>%
  mutate(disease_binary = ifelse(health.state == "Diseased", 1, 0))

#Step 2: create model
model <- glm(disease_binary ~ lineage + den_avg_cm,
             data = data_binary,
             family = binomial)
summary(model)
# Coefficients:
#   Estimate Std. Error z value Pr(>|z|)
# (Intercept)  -2.5564     1.2426  -2.057   0.0396 *
#   lineage2     -0.5703     0.6250  -0.913   0.3615
# den_avg_cm    0.2884     0.1122   2.570   0.0102 *

#Step 3 - Generate predictions across corallite density for each lineage
pred_cm <- ggpredict(model, terms = c("den_avg_cm [all]", "lineage"))

#Step 4 - Plot
disease_density_model_plot_cm <- ggplot() +
  geom_jitter(
    data = data_binary,
    aes(x = den_avg_cm, y = disease_binary, color = lineage),
    width = 0,
    height = 0.025,
    alpha = 0.3,
    size = 2.3
  ) +
  geom_ribbon(
    data = pred_cm,
    aes(x = x, ymin = conf.low, ymax = conf.high, fill = group),
    alpha = 0.1,
    color = NA
  ) +
  geom_line(
    data = pred_cm,
    aes(x = x, y = predicted, color = group),
    linewidth = 1.4
  ) +
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = c(0, 0.25, 0.50, 0.75, 1)
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_color_manual(values = lineage_cols, name = "Lineage") +
  scale_fill_manual(values = lineage_cols, name = "Lineage") +
  labs(
    x = "Corallite Density",
    y = "Probability of Being Diseased"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 10),
    legend.text = element_text(size = 11),
    legend.title = element_text(size = 12),
    panel.border = element_rect(color = "black", fill = NA, linewidth = .5)
  )
disease_density_model_plot_cm

ggsave("fig4c.png", disease_density_model_plot_cm, width = 170, height = 85, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")


#B4. Depth vs corallite density scatter (old Fig 3B)####
p_depth_density <- ggplot(na.omit(data),
                          aes(x = colony_depth_m, y = den_avg_cm, color = factor(lineage))) +
  geom_point(size = 2.3, alpha = 0.9) +
  geom_smooth(method = "lm", color = "black", se = TRUE, linewidth = 1, alpha = 0.2) +
  scale_color_manual(values = lineage_cols, name = "Lineage") +
  labs(
    x = "Depth (m)",
    y = "Corallite Density"
  ) +
  theme_bw() +
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 14),
    legend.text = element_text(size = 11),
    legend.title = element_text(size = 12),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  )
p_depth_density
ggsave("Fig3B.png", p_depth_density, width = 150, height = 85, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")


#B5. Corallite density by disease state x site (fixed effects)####
#Removed from Results 3.2 when site became a random intercept in Table 2 models.
mod_density_site <- lm(den_avg_cm ~ health.state * site,
                       data = na.omit(data) %>% tidyr::drop_na(health.state, den_avg_cm, site))
anova(mod_density_site)
# Response: den_avg_cm
# Df Sum Sq Mean Sq F value   Pr(>F)
# health.state       1 104.62 104.623  9.6318 0.003144 **
#   site               4  37.28   9.320  0.8581 0.495589
# health.state:site  4  20.43   5.108  0.4702 0.757306
# Residuals         50 543.11  10.862
summary(mod_density_site)


#B6. Kernel density depth distributions by site (old Fig 2C-G)####
########Make lineage x depth plot for each site, setting depth range limits to +/- maximums and minimums########
make_lineage_depth_plot <- function(site_name, data, lineage_cols) {
  site_data <- na.omit(subset(data, site == site_name))
  site_xlims <- c(min(site_data$colony_depth_m) - 2,
                  max(site_data$colony_depth_m) + 2)

  ggplot(
    site_data,
    aes(x = colony_depth_m, fill = factor(lineage), group = factor(lineage))
  ) +
    geom_density(alpha = 0.5, adjust = 1.2) +
    scale_fill_manual(values = lineage_cols) +
    coord_cartesian(xlim = site_xlims, ylim = c(0.0, 1.6)) +
    labs(
      x = "Depth (m)",
      y = "Lineage Density",
      title = site_name
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 10),
      panel.border = element_rect(color = "black", fill = NA, linewidth = .5),
      legend.position = "none"
    )
}

lineage_depth_CBC_30_South <- make_lineage_depth_plot("CBC 30 South", data, lineage_cols)
lineage_depth_South_Reef_30_North <- make_lineage_depth_plot("South Reef 30 North", data, lineage_cols)
lineage_depth_CBC_House_Reef <- make_lineage_depth_plot("CBC House Reef", data, lineage_cols)
lineage_depth_CBC_Lagoon_Reef <- make_lineage_depth_plot("CBC Lagoon Reef", data, lineage_cols)
lineage_depth_South_Reef_60_Central <- make_lineage_depth_plot("South Reef 60 Central", data, lineage_cols)

lineage_depth_CBC_30_South
ggsave("lineage_depth_CBC_30_South.png", lineage_depth_CBC_30_South, width = 85, height = 85, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")
lineage_depth_South_Reef_30_North
ggsave("lineage_depth_South_Reef_30_North.png", lineage_depth_South_Reef_30_North, width = 85, height = 85, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")
lineage_depth_CBC_House_Reef
ggsave("lineage_depth_CBC_House_Reef.png", lineage_depth_CBC_House_Reef, width = 85, height = 85, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")
lineage_depth_CBC_Lagoon_Reef
ggsave("lineage_depth_CBC_Lagoon_Reef.png", lineage_depth_CBC_Lagoon_Reef, width = 85, height = 85, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")
lineage_depth_South_Reef_60_Central
ggsave("lineage_depth_South_Reef_60_Central.png", lineage_depth_South_Reef_60_Central, width = 85, height = 85, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")


#B7. Old Lineage ID Results statistics####
#Disease by lineage: NOW TABLE 2, MODEL 1 (ldmod, chi-square = 1.89, p = 0.169).
#The chi-square test below is no longer reported; kept for reference only.
table_disease_lineage <- table(data$lineage, data$health.state)
chisq.test(table_disease_lineage)
#X-squared = 1.2323, df = 1, p-value = 0.267

#Site-specific variation in depth between lineages:
site_depth_lineage_tests <- data %>%
  select(site, colony_depth_m, lineage) %>%
  na.omit() %>%
  group_by(site) %>%
  filter(n_distinct(lineage) == 2) %>%   # only keep sites with both lineages present
  group_modify(~{
    test <- wilcox.test(colony_depth_m ~ lineage, data = .x, exact = FALSE)

    tibble(
      n = nrow(.x),
      n_lineage1 = sum(.x$lineage == levels(.x$lineage)[1]),
      n_lineage2 = sum(.x$lineage == levels(.x$lineage)[2]),
      median_depth_lineage1 = median(.x$colony_depth_m[.x$lineage == levels(.x$lineage)[1]]),
      median_depth_lineage2 = median(.x$colony_depth_m[.x$lineage == levels(.x$lineage)[2]]),
      statistic = unname(test$statistic),
      p_value = test$p.value
    )
  }) %>%
  ungroup() %>%
  mutate(p_adjusted = p.adjust(p_value, method = "BH"))

site_depth_lineage_tests
summary(site_depth_lineage_tests)
# p_value range 0.124-0.569; BH-adjusted p 0.346-0.569 (no site significant)



