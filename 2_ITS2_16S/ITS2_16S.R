####################################################################################################
# Donnelly & Schipfer et al. - Corallite density is associated with disease across lineages of a
# stress-tolerant coral (Siderastrea siderea, Carrie Bow Cay, Belize)
#
# Script 2: Symbiodiniaceae (ITS2) and bacterial (16S) communities
# Heather Donnelly, Benjamin Glass, and James Schipfer
#
# Makes:
#   Figure 3        ITS2: relative abundance of symbiont groups by lineage, site and health state
#   Figure 4        16S: PCoA by lineage and health state
#   Figure 5        16S: relative abundance of bacterial genera by lineage, site and health state
#   Supp Figure 2   ITS2: PCoA of DIVs by health state, lineage and site
#   Supp Figure 3   16S: relative abundance of the ASVs that differ between healthy and diseased colonies
#   Supp Figure 4   16S: Shannon and Simpson diversity by lineage, site and health state
#   Supp Table 2    ITS2 reads, 16S reads and observed ASVs per colony
# Input (data/):
#   765_20261020T151801_DBV_20261021T195350.seqs.absolute.abund_and_meta.txt   ITS2: SymPortal post-MED counts
#   Belize_disease_SymPortal_metadata_BHG_HD_20261019.xlsx                     ITS2: sample metadata
#   16S_ASV_table.csv                                                          16S: ASV counts from DADA2
#   16S_taxa_table.csv                                                         16S: SILVA taxonomy of each ASV
#   16S_metadata.csv                                                           16S: sample metadata
#   README.md explains how these were made from the raw reads.
# Output (output/):
#   Fig3, Fig4, Fig5, SuppFig2, SuppFig3, SuppFig4 (.tiff and .png); SuppTable2_reads.csv
#   ITS2_ANCOMBC2_symbiont_groups.csv, ITS2_ANCOMBC2_DIVs.csv, ITS2_symbiont_group_GLMMs.csv,
#   16S_ANCOMBC2_ASVs.csv
#   ancom_its2_group.rds, ancom_its2_div.rds, ancom_16S_asv.rds (saved ANCOM-BC2 results, reloaded on later runs)
#
# In every section ITS2 comes first, then 16S. ITS2 data and results have "its2" in their names;
# 16S ones have "16S" or "asv".
#
# Sections (the same in every script):
#   0. Setup    1. Load data    2. Statistics    3. Main figures    4. Supplementary figures and tables
#
# Run each script from the top in a fresh R session (Session > Restart R). R v4.4.0.
####################################################################################################

#0. Setup####
setwd("~/Documents/Postdoc/Belize/Disease/R/BelizeDisease/2_ITS2_16S")   # change to this folder on your computer
dir.create("output", showWarnings = FALSE)

####Packages####
library(tidyverse)   # ggplot2, dplyr, tidyr, stringr, readr, tibble, forcats
library(readxl)      # read_excel()
library(janitor)     # clean_names()
library(phyloseq)    # phyloseq object, estimate_richness()
library(vegan)       # adonis2() PERMANOVA, betadisper()
library(ANCOMBC)     # ancombc2() differential abundance
# ANCOMBC needs CVXR 1.0-15 on R 4.4 (newer CVXR breaks it). If ANCOMBC stops loading, check
# packageVersion("CVXR") and reinstall 1.0-15 with:
#   remotes::install_version("CVXR", version = "1.0-15", repos = "https://cloud.r-project.org", upgrade = "never")
library(lme4)        # glmer()
library(car)         # Anova()
library(emmeans)     # pairwise site comparisons
library(ggh4x)       # facet_grid2(), facet_wrap2(), strip_themed()
library(ggnewscale)  # new_scale_color(), new_scale_fill()
library(patchwork)   # assembles figures
# Also installed (called with ::, no library() needed): ragg

# Some of these packages mask dplyr's select(), rename(), etc. Re-attaching dplyr puts its versions in front.
detach("package:dplyr", character.only = TRUE, force = TRUE)
library(dplyr)

####Figure settings for Coral Reefs####
# Printed size is 174 mm (full page) wide and at most 234 mm tall, at least 600 dpi, 8-12 pt text,
# lines at least 0.3 pt, lowercase panel letters. Figs 4 and 5 and Supp Figs 3 and 4 are drawn at
# that size. Fig 3 and Supp Fig 2 are drawn larger and shrink to it in print, so they set their own text sizes.
col2_mm  <- 174                  # full-page width
tiff_dpi <- c(600, 900, 1200)    # each figure is saved once at each of these
fs_text  <- 8                    # axis numbers, facet strips, legend text (pt)
fs_title <- 10                   # axis titles and legend titles (pt)
fs_tag   <- 12                   # panel letters (pt)
pt       <- 1 / ggplot2::.pt     # geom_text() sizes are in mm: write 8 * pt for 8 pt

####Colors (the same in every script)####
col_L1       <- "#127088"   # Lineage 1 (blue)
col_L2       <- "#C85729"   # Lineage 2 (orange)
col_L3       <- "#E3B04B"   # Lineage 3 (yellow; Panama reference samples only)
col_healthy  <- "#8D9A6B"
col_diseased <- "wheat1"

lineage_cols <- c("1" = col_L1, "2" = col_L2, "3" = col_L3)
health_cols  <- c("Healthy" = col_healthy, "Diseased" = col_diseased)
# Sites, north (light) to south (dark)
site_cols <- c("CBC Lagoon Reef"       = "#f0f0f0",
               "CBC House Reef"        = "#bdbdbd",
               "CBC 30 South"          = "#969696",
               "South Reef 30 North"   = "#636363",
               "South Reef 60 Central" = "#252525")
site_order <- names(site_cols)

health_cols_pts <- c("Healthy" = col_healthy, "Diseased" = "burlywood3")   # darker tan so points show
lw_thin <- 0.15   # thinnest line used: prints at about 0.32 pt

# ITS2 symbiont groups
sym_group_cols <- c("Bs" = "#9e0142", "C1" = "#edf8e9", "C3" = "#9fd194",
                    "C-other" = "#2a9247", "Ds" = "#6f43a8")

# Site point shapes (same as Fig 2)
site_shapes <- c("CBC Lagoon Reef"       = 15,   # square
                 "CBC House Reef"        = 17,   # triangle
                 "CBC 30 South"          = 16,   # circle
                 "South Reef 30 North"   = 3,    # plus
                 "South Reef 60 Central" = 7)    # boxed X

# Site names in the metadata files -> names used in the manuscript
site_names <- c("Lagoon_Reef"           = "CBC Lagoon Reef",
                "cbc_house_reef"        = "CBC House Reef",
                "House_reef"            = "CBC House Reef",
                "cbc_30_South"          = "CBC 30 South",
                "south_reef_30_North"   = "South Reef 30 North",
                "south_reef_60_central" = "South Reef 60 Central")

# Facet labels and colored strips (Figs 4 and 5, Supp Fig 3)
lin_labs  <- c("1" = "Lineage 1", "2" = "Lineage 2")
site_labs <- c("CBC Lagoon Reef"       = "Lagoon Reef",    # site labels as in Fig 3
               "CBC House Reef"        = "CBC House\nReef",   # two lines so it fits its narrow panel
               "CBC 30 South"          = "CBC 30 South",
               "South Reef 30 North"   = "South Reef 30 North",
               "South Reef 60 Central" = "S. Reef\n60 C.")

strip_lineage <- strip_themed(
  background_x = elem_list_rect(fill = unname(lineage_cols[1:2]), colour = rep("black", 2)),
  text_x       = elem_list_text(colour = rep("white", 2), face = rep("bold", 2), size = rep(fs_text, 2)))
strip_health <- strip_themed(
  background_x = elem_list_rect(fill = unname(health_cols), colour = rep("black", 2)),
  text_x       = elem_list_text(colour = rep("black", 2), face = rep("bold", 2), size = rep(fs_text, 2)))
strip_site <- strip_themed(
  background_x = elem_list_rect(fill = unname(site_cols), colour = rep("black", 5)),
  text_x       = elem_list_text(colour = c("black", "black", "white", "white", "white"),
                                face = rep("bold", 5), size = rep(fs_text, 5)))


#1. Load data####

####ITS2: SymPortal counts and sample metadata####
symportal <- read_tsv("data/765_20261020T151801_DBV_20261021T195350.seqs.absolute.abund_and_meta.txt") %>%
  filter(!sample_name %in% c("B2", "C3"),      # no-template controls
         sample_name != "seq_accession")       # not a sample

metadata <- read_excel("data/Belize_disease_SymPortal_metadata_BHG_HD_20261019.xlsx", sheet = 1, skip = 1) %>%
  clean_names() %>%
  mutate(sample_name = as.character(sample_name)) %>%
  select(sample_name, sample_id, health_state, lineage, site)

its2 <- symportal %>%
  left_join(metadata, by = "sample_name") %>%
  mutate(sample_id    = as.integer(sample_id),
         health_state = factor(recode(health_state, "H" = "Healthy", "D" = "Diseased"),
                               levels = c("Healthy", "Diseased")),
         lineage      = factor(as.character(lineage), levels = c("1", "2")),
         site         = factor(unname(site_names[site]), levels = site_order)) %>%
  arrange(sample_id)
stopifnot(nrow(its2) == 60, !anyNA(its2$health_state), !anyNA(its2$lineage), !anyNA(its2$site))

####ITS2: count table (DIV = defining intragenomic variant)####
# In the SymPortal file every column after collection_depth is one DIV
div_cols <- names(symportal)[(match("collection_depth", names(symportal)) + 1):ncol(symportal)]
length(div_cols)   # 297

otu_mat <- its2 %>%
  select(sample_name, all_of(div_cols)) %>%
  column_to_rownames("sample_name") %>%
  as.matrix()
mode(otu_mat) <- "numeric"
stopifnot(!anyNA(otu_mat), all(colSums(otu_mat) > 0), all(rowSums(otu_mat) > 0))

samdf <- its2 %>%
  select(sample_name, sample_id, health_state, lineage, site) %>%
  column_to_rownames("sample_name")

####ITS2: symbiont group of every DIV####
# Named DIVs start with their genus letter (C3y); unnamed DIVs end with it (6700015_C).
# C1 and C3 are the exact sequences only; every other Cladocopium sequence is C-other.
taxa_df <- tibble(DIV = colnames(otu_mat)) %>%
  mutate(genus         = if_else(str_detect(DIV, "^[A-I]"), str_sub(DIV, 1, 1), str_sub(DIV, -1)),
         majority_its2 = if_else(str_detect(DIV, "^[A-I][0-9]+[A-Za-z]*"),
                                 str_extract(DIV, "^[A-I][0-9]+[A-Za-z]*"), DIV),
         clade         = genus,
         sym_group     = case_when(DIV == "C1"  ~ "C1",
                                   DIV == "C3"  ~ "C3",
                                   genus == "A" ~ "As",
                                   genus == "B" ~ "Bs",
                                   genus == "C" ~ "C-other",
                                   genus == "D" ~ "Ds"))
stopifnot(!anyNA(taxa_df$sym_group))
table(taxa_df$sym_group)
#  As  Bs  C1  C3 C-other  Ds
#  47 118   1   1      96  34

####ITS2: phyloseq objects####
ps_its2_all <- phyloseq(otu_table(otu_mat, taxa_are_rows = FALSE),
                   sample_data(samdf),
                   tax_table(taxa_df %>% column_to_rownames("DIV") %>% as.matrix()))

# Symbiodinium (A) is excluded from all ITS2 analyses below (Methods 2.4)
ps_its2     <- subset_taxa(ps_its2_all, sym_group != "As")
ps_its2_rel <- transform_sample_counts(ps_its2, function(x) x / sum(x))   # renormalized relative abundances
ps_its2      # 250 DIVs, 60 colonies

# Reads per colony and symbiont group, without A
grp_counts <- psmelt(ps_its2) %>%
  as_tibble() %>%
  group_by(Sample, sample_id, sym_group, health_state, lineage, site) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  group_by(Sample) %>%
  mutate(total = sum(Abundance), rel_abund = Abundance / total) %>%
  ungroup()
stopifnot(all(table(grp_counts$Sample) == 5))

####16S: ASV table, taxonomy and sample metadata####
asv_tab <- read.csv("data/16S_ASV_table.csv")
rownames(asv_tab) <- trimws(asv_tab$X)
asv_tab <- asv_tab[!(rownames(asv_tab) %in% c("B2", "C3", "D4")), -1]   # drop the no-template controls and the ID column
colnames(asv_tab) <- trimws(colnames(asv_tab))

asv_taxa <- read.csv("data/16S_taxa_table.csv")
rownames(asv_taxa) <- trimws(asv_taxa$X)
asv_taxa <- asv_taxa[, -1]
colnames(asv_taxa) <- trimws(colnames(asv_taxa))

asv_meta <- read.csv("data/16S_metadata.csv")
rownames(asv_meta) <- asv_meta$lane   # well ID
asv_meta <- asv_meta[rownames(asv_tab), ]
asv_meta <- data.frame(row.names    = rownames(asv_meta),
                   Sample_well  = asv_meta$lane,
                   Sample_ID    = asv_meta$sample,
                   Health_state = factor(asv_meta$health_state, levels = c("H", "D"), labels = c("Healthy", "Diseased")),
                   Lineage      = factor(asv_meta$lineage, levels = c("1", "2")),
                   Site         = factor(unname(site_names[asv_meta$site]), levels = site_order))
stopifnot(nrow(asv_meta) == 60, !anyNA(asv_meta))

####16S: phyloseq objects####
ps_16S <- phyloseq(otu_table(as.matrix(asv_tab), taxa_are_rows = FALSE),
               sample_data(asv_meta),
               tax_table(as.matrix(asv_taxa)))
stopifnot(ntaxa(ps_16S) == ncol(asv_tab))
taxa_names(ps_16S) <- paste0("ASV", seq(ntaxa(ps_16S)))

# Remove eukaryote, chloroplast and mitochondrial ASVs (Methods 2.4).
# These lines also drop every ASV with no kingdom, order or family assigned (NA).
ps_16S <- subset_taxa(ps_16S, Kingdom != "Eukaryota")
ps_16S <- subset_taxa(ps_16S, Order != "Chloroplast")
ps_16S <- subset_taxa(ps_16S, Family != "Mitochondria")
ps_16S <- prune_taxa(taxa_sums(ps_16S) > 0, ps_16S)
ps_16S      # 902 ASVs, 60 colonies

ps_16S_rel    <- transform_sample_counts(ps_16S, function(x) x / sum(x))   # relative abundances
ps_16S_rel_df <- psmelt(ps_16S_rel)


#2. Statistics####

####2a. ITS2: Numbers given in Methods 2.4####
# Symbiodinium (A) share of post-MED reads per colony
pct_A <- 100 * rowSums(otu_mat[, taxa_df$genus == "A"]) / rowSums(otu_mat)
range(pct_A)   # 0 to 3.7 %

# What C-other is made of
c_other <- taxa_df %>%
  filter(sym_group == "C-other") %>%
  mutate(mean_rel = colMeans(as(otu_table(ps_its2_rel), "matrix"))[DIV],   # mean relative abundance per colony
         pct      = 100 * mean_rel / sum(mean_rel),
         unnamed  = str_detect(DIV, "_C$"),
         variant  = case_when(!unnamed & str_detect(DIV, "^C1[a-z.]") ~ "C1 variant",
                              !unnamed & str_detect(DIV, "^C3[a-z.]") ~ "C3 variant",
                              TRUE ~ "other"))
table(unnamed = c_other$unnamed)   # 67 named, 29 unnamed
c_other %>% group_by(variant) %>% summarise(pct = sum(pct))   # C1 variants 49.2 %, C3 variants 16.6 %
c_other %>% arrange(desc(pct)) %>% select(DIV, pct) %>% head()   # C1c and C6a are the most abundant

####2b. ITS2: PERMANOVA and PCoA (Bray-Curtis, DIV level)####
its2_dist <- phyloseq::distance(ps_its2_rel, method = "bray")
its2_df   <- data.frame(sample_data(ps_its2_rel))

# Site: sequential terms, unrestricted permutations (999)
set.seed(1)   # permutations are random; this makes the p-values reproducible
its2_PERMAOV <- adonis2(its2_dist ~ health_state + lineage + site,
                        data = its2_df, by = "terms")
its2_PERMAOV
#              Df SumOfSqs      R2      F Pr(>F)
# health_state  1   0.6640 0.06061 4.4318  0.026 *
# lineage       1   1.1837 0.10805 7.9001  0.004 **
# site          4   1.1665 0.10648 1.9463  0.070 .

# Health state and lineage: marginal effects, permutations restricted within sites (9,999).
# Ignore the site row here, because permutations within sites can't test site.
set.seed(1)
its2_PERMAOV_marg <- adonis2(its2_dist ~ health_state + lineage + site,
                             data = its2_df, by = "margin",
                             permutations = how(nperm = 9999, blocks = its2_df$site))
its2_PERMAOV_marg
#              Df SumOfSqs      R2      F Pr(>F)
# health_state  1   0.4778 0.04362 3.1891 0.0460 *
# lineage       1   0.2829 0.02582 1.8880 0.1199

# Health state x lineage (Methods 2.4): not significant, so the main effects above are reported
set.seed(1)
its2_PERMAOV_int <- adonis2(its2_dist ~ site + health_state * lineage,
                            data = its2_df, by = "margin",
                            permutations = how(nperm = 9999, blocks = its2_df$site))
its2_PERMAOV_int
#                      Df SumOfSqs      R2      F Pr(>F)
# health_state:lineage  1   0.0452 0.00413 0.2977 0.7668

# Do groups differ in spread (dispersion) rather than composition?
set.seed(1)
permutest(betadisper(its2_dist, its2_df$health_state), permutations = 9999)   # F = 1.11, p = 0.296
permutest(betadisper(its2_dist, its2_df$lineage),      permutations = 9999)   # F = 2.13, p = 0.147

# PCoA with the Cailliez correction
its2_PCoA <- cmdscale(its2_dist, eig = TRUE, add = TRUE)
its2_PCoA_pctexp <- (its2_PCoA$eig / sum(its2_PCoA$eig)) * 100
its2_PCoA_pctexp[1:2]   # 49.1 and 15.5 % of variation

its2_PCoA_df <- its2_df
its2_PCoA_df$PCo1 <- its2_PCoA$points[, 1]
its2_PCoA_df$PCo2 <- its2_PCoA$points[, 2]

####2c. ITS2: Alpha diversity (Shannon index, DIV level)####
its2_shan_df <- cbind(data.frame(sample_data(ps_its2)), estimate_richness(ps_its2, measures = "Shannon"))

# Sum-to-zero contrasts are needed for Type III main effects to be meaningful
its2_shan_mod <- lm(Shannon ~ health_state * lineage + site,
                    data = its2_shan_df,
                    contrasts = list(health_state = "contr.sum", lineage = "contr.sum", site = "contr.sum"))
its2_shan_AOV <- car::Anova(its2_shan_mod, type = "III")
its2_shan_AOV
#                      Sum Sq Df  F value    Pr(>F)
# health_state          0.020  1   0.1229  0.727370
# lineage               0.255  1   1.5459  0.219311
# site                  2.587  4   3.9236  0.007389 **
# health_state:lineage  0.004  1   0.0270  0.870176
# Residuals             8.570 52

# Which sites differ? (Tukey-adjusted)
its2_shan_site <- emmeans(its2_shan_mod, pairwise ~ site, adjust = "tukey")
its2_shan_site$emmeans     # highest: CBC Lagoon Reef 1.87; lowest: South Reef 30 North 1.29
its2_shan_site$contrasts   # only CBC Lagoon Reef - South Reef 30 North differs (p = 0.005)

####2d. ITS2: Differential abundance (ANCOM-BC2)####
# NOTE: ANCOM-BC2 estimates sampling bias from all taxa together. At the symbiont-group
# level there are only five groups (Bs, C1, C3, C-other, Ds), so that estimate rests on very
# few taxa; treat the group-level result as a guide and check it against 2e.

# By symbiont group

# ANCOM-BC2 is slow (mixed models), so each result is saved the first time and reloaded after.
# Delete the .rds file to force a rerun (e.g. after changing the data or the model).
# Speed-ups: pseudo_sens = FALSE skips the pseudo-count sensitivity refits (lfc, p and q are
# unchanged; only the passed_ss_ columns are dropped); n_cl runs on several cores
# (needs doParallel; check parallel::detectCores(); set n_cl = 1 if parallel runs error).
if (file.exists("output/ancom_its2_group.rds")) {
  ancom_its2_group <- readRDS("output/ancom_its2_group.rds")
} else {
  set.seed(1)
  ancom_its2_group <- ancombc2(data = ps_its2,
                               tax_level = "sym_group",
                               fix_formula = "health_state + lineage",
                               rand_formula = "(1 | site)",
                               p_adj_method = "holm",
                               prv_cut = 0,
                               pseudo_sens = FALSE,   # skip pseudo-count sensitivity refits (main slowdown)
                               n_cl = 4,              # cores to use
                               verbose = TRUE)        # prints progress
  saveRDS(ancom_its2_group, "output/ancom_its2_group.rds")
}
ancom_its2_group_res <- ancom_its2_group$res %>%
  select(taxon, starts_with("lfc_"), starts_with("q_"), starts_with("diff_"))
ancom_its2_group_res
# lfc_ = log fold change; q_ = Holm-adjusted p; diff_ = TRUE if significant
write.csv(ancom_its2_group_res, "output/ITS2_ANCOMBC2_symbiont_groups.csv", row.names = FALSE)

# By DIV
if (file.exists("output/ancom_its2_div.rds")) {
  ancom_its2_div <- readRDS("output/ancom_its2_div.rds")
} else {
  set.seed(1)
  ancom_its2_div <- ancombc2(data = ps_its2,
                             fix_formula = "health_state + lineage",
                             rand_formula = "(1 | site)",
                             p_adj_method = "holm",
                             prv_cut = 0,             # as for 16S; the ancombc2 default is 0.10
                             pseudo_sens = FALSE,     # skip pseudo-count sensitivity refits (main slowdown)
                             n_cl = 4,                # cores to use
                             verbose = TRUE)          # prints progress
  saveRDS(ancom_its2_div, "output/ancom_its2_div.rds")
}
ancom_its2_div_res <- ancom_its2_div$res %>%
  select(taxon, starts_with("lfc_"), starts_with("q_"), starts_with("diff_"))
sum(!is.na(ancom_its2_div_res$lfc_health_stateDiseased))   # DIVs with an estimate (63 of 250)
ancom_its2_div_res %>% filter(if_any(starts_with("diff_") & !contains("Intercept")))   # significant DIVs: none
write.csv(ancom_its2_div_res, "output/ITS2_ANCOMBC2_DIVs.csv", row.names = FALSE)

####2e. ITS2: Differential abundance (binomial GLMM per symbiont group)####
# Reads in the group out of all (non-A) reads per colony, with site as a random intercept and an
# observation-level random effect (1 | Sample) for overdispersion. Type II Wald chi-square tests,
# p-values adjusted across the five groups (Benjamini-Hochberg).
grp_tests <- grp_counts %>%
  group_by(sym_group) %>%
  group_modify(~ {
    fit <- tryCatch(
      glmer(cbind(Abundance, total - Abundance) ~ health_state + lineage + (1 | site) + (1 | Sample),
            family = binomial, data = .x,
            control = glmerControl(optimizer = "bobyqa")),
      error = function(e) NULL)
    if (is.null(fit)) return(tibble(term = NA_character_, chisq = NA_real_, p = NA_real_))
    a <- car::Anova(fit, type = "II")
    tibble(term = rownames(a), chisq = a$Chisq, p = a$`Pr(>Chisq)`)
  }) %>%
  ungroup() %>%
  group_by(term) %>%
  mutate(p_BH = p.adjust(p, method = "BH")) %>%   # adjust across the five groups
  ungroup()
grp_tests

# sym_group term           chisq        p    p_BH
# <chr>     <chr>          <dbl>    <dbl>   <dbl>
# 1 Bs        health_state  0.0136 0.907    0.907
# 2 Bs        lineage       2.60   0.107    0.178
# 3 C-other   health_state  1.53   0.217    0.361
# 4 C-other   lineage       0.0379 0.846    0.846
# 5 C1        health_state  3.34   0.0678   0.169
# 6 C1        lineage       6.32   0.0120   0.0299
# 7 C3        health_state  3.47   0.0625   0.169
# 8 C3        lineage      12.2    0.000478 0.00239
# 9 Ds        health_state  0.321  0.571    0.714
# 10 Ds        lineage       2.14   0.144    0.179

write.csv(grp_tests, "output/ITS2_symbiont_group_GLMMs.csv", row.names = FALSE)

# Mean % of each symbiont group by lineage and by health state (Results 3.3)
grp_pct <- grp_counts %>% mutate(pct = 100 * rel_abund)
grp_pct %>%
  group_by(sym_group, lineage) %>%
  summarise(mean_pct = mean(pct), .groups = "drop") %>%
  pivot_wider(names_from = lineage, values_from = mean_pct, names_prefix = "L")
#               L1    L2
# Bs          1.72  1.11
# C-other    23.9  21.9
# C1         51.0  29.3
# C3         11.0  37.6
# Ds         12.4  10.0
grp_pct %>%
  group_by(sym_group, health_state) %>%
  summarise(mean_pct = mean(pct), .groups = "drop") %>%
  pivot_wider(names_from = health_state, values_from = mean_pct)
#          Healthy Diseased
# Bs          1.24     1.36
# C-other    21.2     23.8
# C1         28.4     44.0
# C3         36.6     21.8
# Ds         12.5      8.98

# Cladocopium (C1 + C3 + C-other): mean % and number of colonies where it is the majority
grp_pct %>%
  filter(sym_group %in% c("C1", "C3", "C-other")) %>%
  group_by(Sample) %>%
  summarise(clad = sum(pct)) %>%
  summarise(mean_clad = mean(clad), n_majority = sum(clad > 50))   # 87.9 %; 56 colonies

####2f. 16S: PERMANOVA and PCoA (Bray-Curtis, ASV level)####
asv_dist <- phyloseq::distance(ps_16S_rel, method = "bray")
asv_df   <- data.frame(sample_data(ps_16S_rel))

set.seed(2026)   # permutations are random; this makes the p-values reproducible
asv_PERMAOV <- adonis2(asv_dist ~ Health_state + Lineage + Site,
                       data = asv_df, by = "terms")
asv_PERMAOV
#              Df SumOfSqs      R2      F Pr(>F)
# Health_state  1   0.5161 0.02753 1.7552  0.087 .
# Lineage       1   0.3313 0.01767 1.1265  0.300
# Site          4   2.3125 0.12337 1.9661  0.001 ***
# Residual     53  15.5847 0.83143
# Total        59  18.7446 1.00000

# PCoA with the Cailliez correction
asv_PCoA <- cmdscale(asv_dist, eig = TRUE, add = TRUE)
asv_PCoA_pctexp <- (asv_PCoA$eig / sum(asv_PCoA$eig)) * 100
pco1_lab_16S <- sprintf("PCo1 (%.0f%% VE)", asv_PCoA_pctexp[1])
pco2_lab_16S <- sprintf("PCo2 (%.0f%% VE)", asv_PCoA_pctexp[2])
pco1_lab_16S; pco2_lab_16S   # 22% and 14%

asv_PCoA_df <- asv_df
asv_PCoA_df$PCo1 <- asv_PCoA$points[, 1]
asv_PCoA_df$PCo2 <- asv_PCoA$points[, 2]

####2g. 16S: Alpha diversity (Shannon and Simpson indices, ASV level)####
# Same model as the ITS2 Shannon index: health state x lineage + site, Type III sums of squares.
# Sum-to-zero contrasts make each main effect an average over the other groups.
asv_alpha_df <- cbind(data.frame(sample_data(ps_16S)), estimate_richness(ps_16S, measures = c("Shannon", "Simpson")))
asv_alpha_contr <- list(Health_state = "contr.sum", Lineage = "contr.sum", Site = "contr.sum")

asv_shan_mod <- lm(Shannon ~ Health_state * Lineage + Site, data = asv_alpha_df, contrasts = asv_alpha_contr)
car::Anova(asv_shan_mod, type = "III")
#                      Sum Sq Df  F value Pr(>F)
# Health_state          0.540  1   1.7284 0.1944
# Lineage               0.065  1   0.2078 0.6504
# Site                  1.669  4   1.3367 0.2688
# Health_state:Lineage  0.415  1   1.3289 0.2543
# Residuals            16.233 52
emmeans(asv_shan_mod, pairwise ~ Site, adjust = "tukey")   # no pair of sites differs

asv_simp_mod <- lm(Simpson ~ Health_state * Lineage + Site, data = asv_alpha_df, contrasts = asv_alpha_contr)
car::Anova(asv_simp_mod, type = "III")
#                      Sum Sq Df   F value Pr(>F)
# Health_state         0.0131  1    0.6140 0.4368
# Lineage              0.0037  1    0.1738 0.6785
# Site                 0.0712  4    0.8318 0.5111
# Health_state:Lineage 0.0001  1    0.0035 0.9532
# Residuals            1.1135 52
emmeans(asv_simp_mod, pairwise ~ Site, adjust = "tukey")   # no pair of sites differs

# Residual checks
par(mfrow = c(2, 2)); plot(asv_shan_mod); plot(asv_simp_mod); par(mfrow = c(1, 1))

####2h. 16S: Differential abundance by health state (ANCOM-BC2, ASV level)####
# The result is saved the first time and reloaded after. Delete the .rds file to force a rerun
# (e.g. after changing the data or the model).
if (file.exists("output/ancom_16S_asv.rds")) {
  ancom_asv <- readRDS("output/ancom_16S_asv.rds")
} else {
  set.seed(2026)
  ancom_asv <- ancombc2(data = ps_16S_rel,
                        fix_formula = "Health_state",
                        prv_cut = 0)
  saveRDS(ancom_asv, "output/ancom_16S_asv.rds")
}
ancom_asv_res <- ancom_asv$res %>%
  select(taxon, starts_with("lfc_"), starts_with("q_"), starts_with("diff_"))
write.csv(ancom_asv_res, "output/16S_ANCOMBC2_ASVs.csv", row.names = FALSE)

# ASVs that differ by health state (q < 0.05): ASV62, ASV217, ASV278 and ASV774 (Supp Fig 3)
ancom_asv_res %>%
  filter(q_Health_stateDiseased < 0.05) %>%
  select(taxon, lfc_Health_stateDiseased, q_Health_stateDiseased) %>%
  arrange(q_Health_stateDiseased)


#3. Main figures####

####Figure 3 - Symbiont groups by lineage (a), site (b) and health state (c)####
# This figure is drawn at 250 mm wide and printed at 174 mm, so everything shrinks to about 70%:
# size 12 text prints at about 8 pt and linewidth 0.22 at about 0.33 pt.
fig3_w <- 250

# Orders the colonies along the x axis: by the panel's own variable, then by the two others
fig3_order <- function(...) {
  grp_counts %>%
    mutate(lineage   = factor(lineage, levels = c("1", "2"), labels = c("Lineage 1", "Lineage 2")),
           sym_group = factor(sym_group, levels = names(sym_group_cols))) %>%
    arrange(..., sample_id) %>%
    mutate(sample_id = factor(sample_id, levels = unique(sample_id)))
}
lineage_cols_fig3 <- c("Lineage 1" = col_L1, "Lineage 2" = col_L2)

# Two rows of tiles under the bars show the two variables not used in that panel
strip_h <- 0.06
upper_y <- -strip_h / 2
lower_y <- -1.5 * strip_h

# One fill scale per variable, identical in every panel. Panels hide their legends;
# a legend-only plot supplies one merged legend in a fixed order.
site_labs_fig3 <- setNames(sub("^CBC Lagoon", "Lagoon", site_order), site_order)
fig3_scale <- function(var, show_guide = FALSE) {
  spec <- list(
    sym_group    = list(name = "Majority ITS2", values = sym_group_cols,    order = 1),
    site         = list(name = "Site",          values = site_cols,         order = 2),
    lineage      = list(name = "Lineage",       values = lineage_cols_fig3, order = 3),
    health_state = list(name = "Health",        values = health_cols,       order = 4)
  )[[var]]
  scale_fill_manual(
    name = spec$name, values = spec$values, limits = names(spec$values), drop = FALSE,
    labels = if (var == "site") site_labs_fig3 else waiver(),
    guide = if (show_guide) guide_legend(order = spec$order, nrow = 3) else "none"
  )
}

# Facet strips: background color per level, with text that shows on it
fig3_strip <- function(cols, text_cols) {
  ggh4x::strip_themed(
    background_x = lapply(unname(cols), function(x) element_rect(fill = x, colour = "black")),
    text_x       = lapply(text_cols, function(x) element_text(face = "bold", colour = x, size = 12)))
}

# Shorter site names, some on two lines, so they fit their boxes
fig3_strip_label <- function(x) {
  dplyr::recode(x, "CBC Lagoon Reef" = "Lagoon Reef", "CBC House Reef" = "CBC House\nReef",
                "South Reef 60 Central" = "S. Reef\n60 C.")
}

# One panel: stacked bars faceted by facet_var, plus two rows of tiles under the bars
fig3_panel <- function(df, facet_var, strip, top_var, bottom_var) {
  tiles <- distinct(df, sample_id, lineage, health_state, site)
  ggplot() +
    geom_col(data = df, aes(x = sample_id, y = rel_abund, fill = sym_group),
             width = 1, colour = "black", linewidth = 0.22) +
    fig3_scale("sym_group") +
    ggh4x::facet_grid2(cols = vars(.data[[facet_var]]), scales = "free_x", space = "free_x",
                       labeller = as_labeller(fig3_strip_label), strip = strip) +
    ggnewscale::new_scale_fill() +
    geom_tile(data = tiles, aes(x = sample_id, y = upper_y, fill = .data[[top_var]]),
              width = 1, height = strip_h, colour = "black", linewidth = 0.22) +
    fig3_scale(top_var) +
    ggnewscale::new_scale_fill() +
    geom_tile(data = tiles, aes(x = sample_id, y = lower_y, fill = .data[[bottom_var]]),
              width = 1, height = strip_h, colour = "black", linewidth = 0.22) +
    fig3_scale(bottom_var) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), labels = function(x) sprintf("%.2f", x)) +
    coord_cartesian(ylim = c(-2 * strip_h, 1), expand = FALSE, clip = "off") +
    labs(x = NULL, y = "Relative abundance") +
    theme_bw() +
    theme(
      axis.text.x  = element_blank(),
      axis.text.y  = element_text(size = 12),
      axis.title.y = element_text(size = 14),
      strip.text   = element_text(size = 12),
      panel.spacing.x = unit(0.15, "lines")
    )
}

fig3a <- fig3_panel(fig3_order(lineage, health_state, site), "lineage",
                    fig3_strip(lineage_cols_fig3, c("white", "white")), "site", "health_state")
fig3b <- fig3_panel(fig3_order(site, lineage, health_state), "site",
                    fig3_strip(site_cols, c("black", "black", "white", "white", "white")),
                    "lineage", "health_state")
fig3c <- fig3_panel(fig3_order(health_state, site, lineage), "health_state",
                    fig3_strip(health_cols, c("black", "black")), "site", "lineage")

# Legend-only plot: each layer gets ALL levels so every key draws its colour
leg_layer <- function(var, values) {
  d <- data.frame(x = 1, y = 1, lvl = factor(names(values), levels = names(values)))
  list(
    geom_tile(data = d, aes(x, y, fill = lvl),
              colour = "black", linewidth = 0.3),
    fig3_scale(var, show_guide = TRUE)
  )
}

fig3_legend <- ggplot() +
  leg_layer("sym_group", sym_group_cols) +
  ggnewscale::new_scale_fill() +
  leg_layer("site", site_cols) +
  ggnewscale::new_scale_fill() +
  leg_layer("lineage", lineage_cols_fig3) +
  ggnewscale::new_scale_fill() +
  leg_layer("health_state", health_cols) +
  theme_void()

# Stack a / b / c with the merged legend at the bottom
fig3 <- fig3a / fig3b / fig3c / fig3_legend +
  plot_layout(heights = c(1, 1, 1, 0), guides = "collect") +
  plot_annotation(tag_levels = list(c("a", "b", "c", ""))) &
  theme(
    legend.position       = "bottom",
    legend.direction      = "horizontal",
    legend.box            = "horizontal",
    legend.box.just       = "top",
    legend.justification  = "center",
    legend.title.position = "top",      # titles above the keys: keeps the legend narrow enough to fit
    legend.title          = element_text(size = 15, face = "bold", vjust = 1, margin = margin(b = 1.5, unit = "mm")),
    legend.text           = element_text(size = 13),
    legend.key.size       = unit(6, "mm"),
    legend.key.spacing.x  = unit(3, "mm"),     # more room between key columns
    legend.box.margin     = margin(l = -22, unit = "mm"),   # nudges the legend left; more negative = further left
    legend.key.spacing.y  = unit(1.5, "mm"),
    legend.spacing.x      = unit(10, "mm"),    # spreads the four legend blocks across the width
    plot.tag              = element_text(size = 20, face = "bold")
  )

fig3

for (d in tiff_dpi) {
  ggsave(paste0("output/Fig3_", d, "dpi.tiff"), fig3, width = fig3_w, height = 240, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/Fig3.png", fig3, width = fig3_w, height = 240, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")

####Figure 4 - PCoA by lineage (a), health state (b) and health state within lineage (c)####
fig4_panel <- function(colour_var, colour_vals) {
  ggplot(asv_PCoA_df, aes(x = PCo1, y = PCo2)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
    geom_point(aes(color = .data[[colour_var]], shape = Site)) +
    scale_x_continuous(name = pco1_lab_16S, limits = c(-0.6, 0.6)) +
    scale_y_continuous(name = pco2_lab_16S, limits = c(-0.6, 0.6)) +
    scale_color_manual(values = colour_vals) +
    scale_shape_manual(values = site_shapes) +
    theme(panel.grid       = element_blank(),
          panel.background = element_blank(),
          panel.border     = element_rect(fill = NA),
          axis.line        = element_blank(),
          axis.ticks       = element_line(color = "black"),
          axis.text        = element_text(color = "black", size = fs_text),
          axis.title       = element_text(color = "black", size = fs_title),
          legend.position  = "none")
}
fig4a <- fig4_panel("Lineage", lineage_cols[1:2])
fig4b <- fig4_panel("Health_state", health_cols_pts)
fig4c <- fig4_panel("Health_state", health_cols_pts) +
  facet_wrap2(~ Lineage, nrow = 1, labeller = as_labeller(lin_labs), strip = strip_lineage)

# Legend-only plot: invisible points (alpha = 0) carry every Lineage, Health State and
# Site level, and override.aes makes the legend keys visible. ggnewscale lets lineage
# and health both use colour with separate legends. Every level is in the data, so
# every key is drawn (ggplot2 3.5+ drops keys for levels missing from the layer).
fig4_leg_lin  <- data.frame(Lineage      = factor(c("1", "2"), levels = c("1", "2")))
fig4_leg_dz   <- data.frame(Health_state = factor(c("Healthy", "Diseased"),
                                                  levels = c("Healthy", "Diseased")))
fig4_leg_site <- data.frame(Site         = factor(site_order, levels = site_order))

fig4_legend <- ggplot() +
  geom_point(data = fig4_leg_lin,
             aes(x = 0, y = 0, color = Lineage),
             alpha = 0) +
  scale_color_manual(name = "Lineage",
                     values = lineage_cols[1:2],
                     labels = lin_labs,
                     guide = guide_legend(order = 1,
                                          override.aes = list(alpha = 1, size = 3, shape = 16))) +
  ggnewscale::new_scale_color() +
  geom_point(data = fig4_leg_dz,
             aes(x = 0, y = 0, color = Health_state),
             alpha = 0) +
  scale_color_manual(name = "Health",
                     values = health_cols_pts,
                     guide = guide_legend(order = 2,
                                          override.aes = list(alpha = 1, size = 3, shape = 16))) +
  geom_point(data = fig4_leg_site,
             aes(x = 0, y = 0, shape = Site),
             alpha = 0) +
  scale_shape_manual(name = "Site",
                     values = site_shapes,
                     guide = guide_legend(order = 3,
                                          override.aes = list(alpha = 1, size = 3, color = "black"))) +
  theme_void() +
  theme(legend.position = "inside",            # legend fills the (empty) plot area
        legend.position.inside = c(0, 0.5),
        legend.justification = c(0, 0.5),
        legend.box = "vertical",
        legend.box.just = "left",
        legend.title = element_text(color = "black",
                                    size = fs_title,
                                    face = "bold"),
        legend.text = element_text(color = "black",
                                   size = fs_text),
        legend.key.size = unit(0.45, "cm"),
        legend.spacing.y = unit(0.3, "cm"),
        plot.margin = margin(l = 1.5, unit = "mm"))

fig4_legend

# Assemble: a = lineage, b = health, c = health by lineage, legend on the right.
# The legend plot is tagged "" so only the three data panels get letters.
fig4_design <- "
ABL
CCL
"
fig4 <- wrap_plots(A = fig4a,
                                 B = fig4b,
                                 C = fig4c,
                                 L = fig4_legend,
                                 design = fig4_design,
                                 widths = c(1, 1, 0.8)) +
  plot_annotation(tag_levels = list(c("a", "b", "c", ""))) &
  theme(plot.tag = element_text(size = fs_tag,
                                face = "bold"))

fig4

for (d in tiff_dpi) {
  ggsave(paste0("output/Fig4_", d, "dpi.tiff"), fig4, width = col2_mm, height = 135, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/Fig4.png", fig4, width = col2_mm, height = 135, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")

####Figure 5 - Bacterial genera by lineage (a), site (b) and health state (c)####
# Each panel gets two rows of colored tiles under the bars showing the other two
# variables, as in Fig 3:
#   a (by lineage): Site, then Health
#   b (by site):    Lineage, then Health
#   c (by health):  Site, then Lineage
# Within each facet, samples are sorted by those two variables so the rows form blocks.
# ggnewscale gives each tile row its own fill scale. Panels hide their legends; one
# legend-only plot (fig5_legend) supplies Genus, Site, Lineage and Health in a fixed order.

# Sample info for the annotation rows
samp16S <- data.frame(sample_data(ps_16S_rel)) %>%
  dplyr::select(Sample_well, Lineage, Site, Health_state)

# Site names for the legend (as in Fig 3)
site_leg_labs <- c("CBC Lagoon Reef"       = "Lagoon Reef",
                   "CBC House Reef"        = "CBC House Reef",
                   "CBC 30 South"          = "CBC 30 South",
                   "South Reef 30 North"   = "South Reef 30 North",
                   "South Reef 60 Central" = "South Reef 60 Central")

# Fill scales (functions so every panel and the legend use identical scales)
sc_genus  <- function(...) scale_fill_hue(name = "Genus", na.value = "grey50", ...)
sc_site   <- function(...) scale_fill_manual(name = "Site", values = site_cols,
                                             limits = site_order, labels = site_leg_labs, ...)
sc_lin    <- function(...) scale_fill_manual(name = "Lineage", values = lineage_cols[1:2],
                                             limits = c("1", "2"), labels = lin_labs, ...)
sc_health <- function(...) scale_fill_manual(name = "Health", values = health_cols,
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
                                              size = fs_text),
                   axis.title.x = element_blank(),
                   axis.title.y = element_text(color = "black",
                                               size = fs_title),
                   legend.position = "none",
                   panel.border = element_rect(fill = NA, colour = "black"))

# Builds one panel: bars by Genus, faceted by facet_var, with two annotation rows
fig5_panel <- function(facet_var, facet_labs, facet_strip, ann_vars) {
  # sample order: facet, then the two annotation variables
  well_order <- samp16S %>%
    dplyr::arrange(.data[[facet_var]], .data[[ann_vars[1]]], .data[[ann_vars[2]]]) %>%
    dplyr::pull(Sample_well)
  # one segment per Genus per sample (summing its ASVs), so the black outlines mark
  # genus boundaries instead of every ASV (same idea as the symbiont groups in Fig 3)
  bars <- ps_16S_rel_df %>%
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
             linewidth = lw_thin) +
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
                linewidth = lw_thin,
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

fig5a <- fig5_panel(facet_var   = "Lineage",
                            facet_labs  = lin_labs,
                            facet_strip = strip_lineage,
                            ann_vars    = c("Site", "Health_state"))

fig5b <- fig5_panel(facet_var   = "Site",
                            facet_labs  = site_labs,
                            facet_strip = strip_site,
                            ann_vars    = c("Lineage", "Health_state"))

fig5c <- fig5_panel(facet_var   = "Health_state",
                            facet_labs  = NULL,
                            facet_strip = strip_health,
                            ann_vars    = c("Site", "Lineage"))

# Legend-only plot
# Invisible tiles (alpha = 0) carry every level; override.aes makes the keys visible.
# Genus names in italics (guide-level theme needs ggplot2 3.5+).
leg_genus  <- data.frame(Genus = unique(ps_16S_rel_df$Genus))
leg_site   <- data.frame(Site = factor(site_order, levels = site_order))
leg_lin    <- data.frame(Lineage = factor(c("1", "2"), levels = c("1", "2")))
leg_health <- data.frame(Health_state = factor(c("Healthy", "Diseased"),
                                               levels = c("Healthy", "Diseased")))
leg_keys <- list(alpha = 1, colour = "black", linewidth = 0.3)   # black key outlines, as in Fig 3

fig5_legend <- ggplot() +
  geom_tile(data = leg_genus, aes(x = 0, y = 0, fill = Genus), alpha = 0) +
  sc_genus(guide = guide_legend(order = 1, nrow = 5, override.aes = leg_keys,   # 5 rows = 2 columns, fits 174 mm
                                theme = theme(legend.text = element_text(face = "italic")))) +
  ggnewscale::new_scale_fill() +
  geom_tile(data = leg_site, aes(x = 0, y = 0, fill = Site), alpha = 0) +
  sc_site(guide = guide_legend(order = 2, ncol = 1, override.aes = leg_keys)) +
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
                                    size = fs_title,
                                    face = "bold"),
        legend.text = element_text(color = "black",
                                   size = fs_text),
        legend.key.size = unit(0.4, "cm"),
        legend.key.spacing.x = unit(0.15, "cm"),   # gap between key columns within a legend
        legend.spacing.x = unit(0.5, "cm"))        # gap between the four legends


# Assemble: a = lineage, b = site, c = health state, legend on the bottom
# Legend plot is tagged "" so only the three panels get letters.
# wrap_elements(full = ...) lets the legend use the full figure width (including the space
# under the y-axis labels), so it is centred on the whole figure rather than on the panels.
fig5 <- (fig5a / fig5b / fig5c / wrap_elements(full = fig5_legend)) +
  plot_layout(heights = c(1, 1, 1, 0.55)) +   # legend row holds 5 rows of keys
  plot_annotation(tag_levels = list(c("a", "b", "c", ""))) &   # a b c (as in Fig 3)
  theme(plot.tag = element_text(size = fs_tag,
                                face = "bold"))

for (d in tiff_dpi) {
  ggsave(paste0("output/Fig5_", d, "dpi.tiff"), fig5, width = col2_mm, height = 200, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/Fig5.png", fig5, width = col2_mm, height = 200, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")


#4. Supplementary figures and tables####

####Supp Figure 2 - ITS2 PCoA by health state (a), lineage (b) and site (c)####
# Panel subtitles give the PERMANOVA results from 2b: marginal tests with permutations within sites
# for health state and lineage, and the sequential test with unrestricted permutations for site.
# Drawn at 279 mm wide and printed at 174 mm, so size 13 text prints at about 8 pt.
# Light = north, dark = south (darker than the Fig 1a greys so points show on white)
site_cols_pcoa <- c("CBC Lagoon Reef"       = "#bdbdbd",
                    "CBC House Reef"        = "#969696",
                    "CBC 30 South"          = "#737373",
                    "South Reef 30 North"   = "#525252",
                    "South Reef 60 Central" = "#000000")

pco1_lab_its2 <- sprintf("PCo1 (%.1f%% VE)", its2_PCoA_pctexp[1])
pco2_lab_its2 <- sprintf("PCo2 (%.1f%% VE)", its2_PCoA_pctexp[2])

# "F = , R2 = , p = " for one term of an adonis2 table
perm_lab <- function(tab, term) {
  tab <- as.data.frame(tab)
  sprintf("F = %.2f, R\u00b2 = %.2f, p = %.3f", tab[term, "F"], tab[term, "R2"], tab[term, "Pr(>F)"])
}

# Same axis limits in every panel
pco1_lim <- c(-1.3, 1.3)   # wide enough for the health/lineage ellipses; adjust if needed
pco2_lim <- c(-0.7, 0.9)

its2_pcoa_panel <- function(colour_var, colour_vals, colour_labs, legend_title, subtitle,
                            ellipses = TRUE) {
  p <- ggplot(its2_PCoA_df, aes(x = PCo1, y = PCo2)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "black")
  # 95% t-distribution ellipses per group (off for site: 6-18 colonies per site)
  if (ellipses) p <- p + stat_ellipse(aes(colour = .data[[colour_var]]), type = "t", level = 0.95,
                                      linewidth = 0.5, show.legend = FALSE)
  p +
    geom_point(aes(colour = .data[[colour_var]], shape = site), size = 2) +
    scale_colour_manual(values = colour_vals, labels = colour_labs, name = legend_title) +
    scale_shape_manual(values = site_shapes, name = "Site") +
    coord_cartesian(xlim = pco1_lim, ylim = pco2_lim) +
    labs(x = pco1_lab_its2, y = pco2_lab_its2, subtitle = subtitle) +
    theme(panel.grid = element_blank(),
          panel.background = element_blank(),
          panel.border = element_rect(fill = NA, colour = "black"),
          axis.ticks = element_line(colour = "black"),
          axis.text = element_text(colour = "black", size = 10),
          axis.title = element_text(colour = "black", size = 11),
          plot.subtitle = element_text(size = 9),
          legend.key = element_blank(),
          legend.position = "bottom",
          legend.direction = "vertical")
}

p_pcoa_health <- its2_pcoa_panel("health_state", health_cols_pts, waiver(), "Health state",
                                 perm_lab(its2_PERMAOV_marg, "health_state"))
p_pcoa_lineage <- its2_pcoa_panel("lineage", lineage_cols[1:2], lin_labs,
                                  "Lineage", perm_lab(its2_PERMAOV_marg, "lineage"))
p_pcoa_site <- its2_pcoa_panel("site", site_cols_pcoa, waiver(), "Site",
                               perm_lab(its2_PERMAOV, "site"), ellipses = FALSE)

supp_fig2 <- (p_pcoa_health | p_pcoa_lineage | p_pcoa_site) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag      = element_text(face = "bold", size = 20),
        axis.text     = element_text(size = 13),
        axis.title    = element_text(size = 14),
        plot.subtitle = element_text(size = 13),
        legend.text   = element_text(size = 13),
        legend.title  = element_text(size = 13))
supp_fig2

for (d in tiff_dpi) {
  ggsave(paste0("output/SuppFig2_", d, "dpi.tiff"), supp_fig2, width = 279, height = 152, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/SuppFig2.png", supp_fig2, width = 279, height = 152, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")

####Supp Figure 3 - ASVs that differ between healthy and diseased colonies####
da_asvs <- c("ASV217", "ASV278", "ASV62", "ASV774")   # bottom to top

hm_well_order <- samp16S %>%
  dplyr::arrange(Health_state, Site, Lineage) %>%
  dplyr::pull(Sample_well)

hm_df <- ps_16S_rel_df %>%
  dplyr::filter(OTU %in% da_asvs) %>%
  dplyr::mutate(y = match(OTU, da_asvs),
                Sample_well = factor(Sample_well, levels = hm_well_order))

hm_ann <- samp16S %>%
  dplyr::mutate(Sample_well = factor(Sample_well, levels = hm_well_order))

hm_ann_h <- 0.5   # height of each annotation row (ASV rows are 1)

supp_fig3 <- ggplot() +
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
            linewidth = lw_thin) +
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
            linewidth = lw_thin) +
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
                                   size = fs_text),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        legend.box = "horizontal",                 # Site and Lineage side by side at the bottom
        legend.justification.bottom = "center",
        legend.box.just = "top",
        legend.title.position = "top",             # title above the bar
        legend.title = element_text(color = "black",
                                    size = fs_title,
                                    face = "bold"),
        legend.text = element_text(color = "black",
                                   size = fs_text),
        legend.key.size = unit(0.35, "cm"),
        legend.spacing.x = unit(0.6, "cm"),        # gap between the Site and Lineage legends
        panel.border = element_rect(fill = NA, colour = "black"))

for (d in tiff_dpi) {
  ggsave(paste0("output/SuppFig3_", d, "dpi.tiff"), supp_fig3, width = col2_mm, height = 90, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/SuppFig3.png", supp_fig3, width = col2_mm, height = 90, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")

####Supp Figure 4 - Alpha diversity (a-f)####
# Short names so they fit under the boxes
alpha_labs <- list(
  Lineage      = lin_labs,
  Health_state = waiver(),
  Site         = c("CBC Lagoon Reef" = "Lagoon", "CBC House Reef" = "CBC House", "CBC 30 South" = "CBC 30 S",
                   "South Reef 30 North" = "SR 30 N", "South Reef 60 Central" = "SR 60 C"))

# One boxplot panel; xvar = grouping column, yvar = "Shannon" or "Simpson"
supp_fig4_box <- function(xvar, yvar, cols, xlab, angle = 0) {
  p <- ggplot(asv_alpha_df, aes(x = .data[[xvar]], y = .data[[yvar]], fill = .data[[xvar]])) +
    geom_boxplot(colour = "black", outlier.shape = NA, linewidth = 0.3) +
    geom_point(size = 1.5, alpha = 0.3, shape = 16) +
    scale_fill_manual(values = cols, name = xlab, labels = alpha_labs[[xvar]]) +
    scale_x_discrete(labels = alpha_labs[[xvar]]) +
    labs(x = xlab, y = paste(yvar, "Diversity")) +
    theme_bw(base_size = fs_text) +
    theme(
      axis.text       = element_text(colour = "black", size = fs_text),
      axis.title      = element_text(size = fs_title),
      axis.ticks      = element_line(linewidth = 0.3, colour = "black"),
      legend.title    = element_text(size = fs_title),
      legend.text     = element_text(size = fs_text),
      legend.key.size = unit(4.5, "mm"),
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.4),
      panel.grid      = element_blank()
    )
  if (angle != 0) p <- p + theme(axis.text.x = element_text(angle = angle, hjust = 1))
  p
}
supp_fig4_row <- function(...) {
  supp_fig4_box(yvar = "Shannon", ...) + supp_fig4_box(yvar = "Simpson", ...) + plot_layout(guides = "collect")
}

supp_fig4 <- supp_fig4_row(xvar = "Lineage", cols = lineage_cols[1:2], xlab = "Lineage") /      # a, b
  supp_fig4_row(xvar = "Site", cols = site_cols, xlab = "Site", angle = 30) /                   # c, d
  supp_fig4_row(xvar = "Health_state", cols = health_cols, xlab = "Health State") +             # e, f
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = fs_tag, face = "bold"))
supp_fig4

for (d in tiff_dpi) {
  ggsave(paste0("output/SuppFig4_", d, "dpi.tiff"), supp_fig4, width = col2_mm, height = 210, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/SuppFig4.png", supp_fig4, width = col2_mm, height = 210, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")

####Supp Table 2 - ITS2 reads, 16S reads and observed ASVs per colony####
# ITS2 post-MED reads are the counts analyzed above (Symbiodinium included). 16S numbers are from the
# filtered data (no controls, eukaryotes, chloroplasts or mitochondria).
supp_table2_16S <- data.frame(sample_id         = as.integer(sample_data(ps_16S)$Sample_ID),
                              asv_reads_16S     = sample_sums(ps_16S),
                              observed_asvs_16S = estimate_richness(ps_16S, measures = "Observed")$Observed)

supp_table2 <- its2 %>%
  transmute(sample_id,
            its2_raw_contigs    = as.numeric(raw_contigs),
            its2_post_qc_reads  = as.numeric(post_qc_absolute_seqs),
            its2_post_med_reads = as.numeric(post_med_absolute)) %>%
  left_join(supp_table2_16S, by = "sample_id")
stopifnot(nrow(supp_table2) == 60, !anyNA(supp_table2))
write.csv(supp_table2, "output/SuppTable2_reads.csv", row.names = FALSE)
