############################################################################################################################################################
#BZDZ Paper - Script 2 of 4: ITS2 Symbiodiniaceae processing and Figure 3
#Heather Donnelly, 11/30/2026

#Sections:
#  1. SymPortal table + metadata join
#  2. Phyloseq object, relative abundance, grouping DIVs into symbiont groups
#  3. Exploratory bar plots (with / without A types)
#  4. Individual Fig 3 panels (lineage, site, health)
#  5. Combined Figure 3 (A = lineage, B = site, C = health)
#  6. Statistics: PERMANOVA + PCoA, Shannon diversity, ANCOM-BC2 differential abundance
#     (same tests Ben ran on the 16S ASVs), plus a per-group binomial GLMM cross-check
#  12/02/2026: both ANCOM-BC2 runs (6d) save their result to .rds and reload it on later runs;
#    pseudo_sens = FALSE and n_cl = 4 to speed up the first run.

setwd("~/Documents/Postdoc/Belize/Disease/R/2. ITS2 Script")

#Load in Packages: ####
library(tidyverse)   # ggplot2, dplyr, tidyr, stringr, readr, tibble, forcats
library(readxl)      # read_excel()
library(janitor)     # clean_names()
library(phyloseq)    # ITS2 phyloseq object
library(ggh4x)       # facet_grid2(), strip_themed()
library(ggnewscale)  # new_scale_fill()
library(patchwork)   # stacking for combined Fig 3
library(vegan)       # adonis2() PERMANOVA (section 6)
library(ANCOMBC)     # ancombc2() differential abundance (section 6)
# ANCOMBC needs CVXR 1.0-15 on R 4.4 (newer CVXR breaks it). If ANCOMBC stops loading,
# check packageVersion("CVXR"); reinstall 1.0-15 with:
#   remotes::install_version("CVXR", version = "1.0-15", repos = "https://cloud.r-project.org", upgrade = "never")
# and answer "none" if R ever offers to update packages.
library(lme4)        # glmer() per-group cross-check (section 6)
library(car)         # Anova() Type II / III tests (section 6)
library(emmeans)     # pairwise site comparisons for Shannon (section 6c)
# Also installed (called with ::, no library() needed): ragg

####Color palettes####
# Same base colors as Scripts 1, 3, 4.
col_L1       <- "#127088"   # Lineage 1 (blue)
col_L2       <- "#C85729"   # Lineage 2 (orange)
col_noL      <- "gray90"    # no lineage call
col_healthy  <- "#8D9A6B"
col_diseased <- "wheat1"

# ---- lineage (ITS2 labels)
lineage_cols_its2 <- c("Lineage 1" = col_L1, "Lineage 2" = col_L2)

# ---- health state
health_cols <- c("Healthy" = col_healthy, "Diseased" = col_diseased)

# ---- sites (same greys as the Fig 1 map: light = north, dark = south; label sets differ)
site_greys <- c("#bdbdbd", "#f0f0f0", "#636363", "#969696", "#252525")
site_cols_its2      <- setNames(site_greys, c("CBC House Reef", "Lagoon Reef", "South Reef 30 North",
                                              "CBC 30 South", "South Reef 60 Central"))  # lineage + health panels
site_cols_sitepanel <- setNames(site_greys, c("CBC House Reef", "Lagoon Reef", "South Reef 30 North",
                                              "CBC 30 South", "S. Reef 60 C."))          # site panel

# ---- ITS2 symbiont groups
sym_group_cols <- c("Bs" = "#9e0142", "C1" = "#edf8e9", "C3" = "#9fd194",
                    "C-other" = "#2a9247", "Ds" = "#6f43a8")


#1. SymPortal table + metadata join####

#Read in data from downloaded post_med_absolute_abund_meta_count file
ITS_post_med_meta_data <- read_tsv("765_20261020T151801_DBV_20261021T195350.seqs.absolute.abund_and_meta.txt") %>%
  filter(
    !sample_name %in% c("B2", "C3"),      # drop B2 and C3
    sample_name != "seq_accession"        # drop seq_accession rows
  )

#view(ITS_post_med_meta_data)

########Read in Metadata (used for SymPortal upload) and mutate data########
metadata <- read_excel("Belize_disease_SymPortal_metadata_BHG_HD_20261019.xlsx",
                       sheet = 1,
                       skip = 1
) %>%
  clean_names() %>%
  select(
    sample_name,
    sample_id,
    health_state,
    lineage,
    max_diameter_cm,
    site
  ) %>%
  mutate(
    sample_name = as.character(sample_name),
    sample_id = as.integer(sample_id),
    health_state = as.factor(health_state),
    lineage = as.factor(lineage),
    site = as.factor(site)
  )

#Join metadata onto the SymPortal table
its2_master <- ITS_post_med_meta_data %>%
  mutate(sample_name = as.character(sample_name)) %>%
  left_join(metadata, by = "sample_name")

#check for join success (uncomment to inspect interactively)
# its2_master %>%
#   select(sample_name, sample_id, health_state, lineage, max_diameter_cm, site) %>%
#   View()

#Make sample_ID main sample label and reorder
its2_master <- its2_master %>%
  arrange(sample_id) %>%
  mutate(
    sample_id = factor(sample_id, levels = sort(unique(sample_id))),
    sample_name = factor(sample_name, levels = sample_name)
  )

#Create CSV for joined master meta table
write_csv(its2_master, "its2_master_combined_redo.csv")
saveRDS(its2_master, "its2_master_combined_redo.rds")


#2. Phyloseq object, relative abundance, symbiont groups####

#Separate metadata and DIV count data#

#Columns that are strictly metadata, not DIVs
meta_cols <- c(
  "sample_uid",
  "sample_name",
  "fastq_fwd_file_name",
  "fastq_fwd_sha256_file_hash",
  "fastq_rev_file_name",
  "fastq_rev_sha256_file_hash",
  "data_set_uid",
  "data_set_name",
  "raw_contigs",
  "post_qc_absolute_seqs",
  "post_qc_unique_seqs",
  "post_taxa_id_absolute_symbiodiniaceae_seqs",
  "post_taxa_id_unique_symbiodiniaceae_seqs",
  "size_screening_violation_absolute",
  "size_screening_violation_unique",
  "post_taxa_id_absolute_non_symbiodiniaceae_seqs",
  "post_taxa_id_unique_non_symbiodiniaceae_seqs",
  "post_med_absolute",
  "post_med_unique",
  "noName Clade A",
  "noName Clade B",
  "noName Clade C",
  "noName Clade D",
  "noName Clade E",
  "noName Clade F",
  "noName Clade G",
  "noName Clade H",
  "noName Clade I",
  "sample_type",
  "host_phylum",
  "host_class",
  "host_order",
  "host_family",
  "host_genus",
  "host_species",
  "collection_latitude",
  "collection_longitude",
  "collection_date",
  "collection_depth",
  "sample_id",
  "health_state",
  "lineage",
  "max_diameter_cm",
  "site"
)

# view(its2_master)

#Keep only the metadata columns that exist
meta_cols_present <- intersect(meta_cols, names(its2_master))

#Assume everything else is a DIV column
div_cols <- setdiff(names(its2_master), meta_cols_present)

length(div_cols)
#297
head(div_cols)
#[1] "A4"        "A4a"       "A3"        "A4ax"      "A4j"       "6700028_A"
tail(div_cols)
#"D17j"    "D1tq"    "D1as"    "2898_D"  "10417_D" "D1nv"

#Build metadata dataframe
samdf <- its2_master %>%
  select(all_of(meta_cols_present)) %>%
  mutate(
    sample_name = as.character(sample_name),
    sample_id = as.integer(as.character(sample_id)),
    health_state = case_when(
      health_state == "H" ~ "Healthy",
      health_state == "D" ~ "Diseased",
      TRUE ~ NA_character_
    ),
    health_state = factor(health_state, levels = c("Healthy", "Diseased")),
    lineage = na_if(as.character(lineage), "na"),
    lineage = factor(lineage, levels = c("1", "2")),
    site = factor(site)
  ) %>%
  arrange(sample_id)

#Build raw DIV count dataframe
its2_div_counts <- its2_master %>%
  select(sample_name, sample_id, all_of(div_cols)) %>%
  mutate(across(all_of(div_cols), as.numeric)) %>%
  arrange(sample_id)

#Check if any DIV columns have zero total abundance
div_sums <- colSums(its2_div_counts[, div_cols], na.rm = TRUE)
zero_divs <- names(div_sums[div_sums == 0])

length(zero_divs)
#0
zero_divs
#Character(0)

#Remove zero-sum DIVs if any exist (currently none)
if (length(zero_divs) > 0) {
  div_cols <- setdiff(div_cols, zero_divs)
  its2_div_counts <- its2_div_counts %>%
    select(sample_name, sample_id, all_of(div_cols))
}

#Check whether any samples have zero total reads across all DIVs
sample_totals <- its2_div_counts %>%
  mutate(total_div_reads = rowSums(across(all_of(div_cols)), na.rm = TRUE))

zero_read_samples <- sample_totals %>%
  filter(total_div_reads == 0) %>%
  select(sample_name, sample_id, total_div_reads)
zero_read_samples

#If zero-read samples exist, remove them from both metadata and count tables
if (nrow(zero_read_samples) > 0) {
  samdf <- samdf %>%
    filter(!sample_name %in% zero_read_samples$sample_name)

  its2_div_counts <- its2_div_counts %>%
    filter(!sample_name %in% zero_read_samples$sample_name)
}

#Last Check to ensure sample order matches between metadata and counts
all(samdf$sample_name == its2_div_counts$sample_name)
#True
all(samdf$sample_id == its2_div_counts$sample_id)
#True

# Save clean intermediate objects
write_csv(samdf, "its2_sample_metadata_redo.csv")
write_csv(its2_div_counts, "its2_div_counts_redo.csv")
saveRDS(samdf, "its2_sample_metadata_redo.rds")
saveRDS(its2_div_counts, "its2_div_counts_redo.rds")

#Build taxa table and phyloseq object#

#Sample identifiers must be in a clean format
samdf <- samdf %>%
  mutate(
    sample_name = as.character(sample_name),
    sample_id = as.integer(sample_id)
  ) %>%
  arrange(sample_id)

its2_div_counts <- its2_div_counts %>%
  mutate(
    sample_name = as.character(sample_name),
    sample_id = as.integer(as.character(sample_id))
  ) %>%
  arrange(sample_id)

#Build OTU/count dataframe using sample_name as the row identifier
otu_df <- its2_div_counts %>%
  select(sample_name, all_of(div_cols))

#Convert to matrix with samples as rows and DIVs as columns
otu_mat <- otu_df %>%
  column_to_rownames("sample_name") %>%
  as.matrix()
mode(otu_mat) <- "numeric"

#Quick check
dim(otu_mat)
#  60 297
otu_mat[1:5, 1:5]
# A4 A4a A3 A4ax A4j
# A1 20   6  0    0   4
# A2 23   0  0    0   0
# A3  0   0  0    0   0
# A4 98  24  0    0   0
# A5  0   0  0    0   0

#Build sample metadata for phyloseq
samdf_ps <- samdf %>%
  column_to_rownames("sample_name")

# Confirm exact sample alignment
all(rownames(samdf_ps) == rownames(otu_mat))
#True

#Build taxa table from DIV names
taxa_df <- tibble(
  DIV = colnames(otu_mat)
) %>%
  mutate(
    genus = case_when(
      str_detect(DIV, "^[A-I]") ~ str_extract(DIV, "^[A-I]"),
      str_detect(DIV, "_[A-I]$") ~ str_extract(DIV, "[A-I](?=$)"),
      TRUE ~ NA_character_
    ),
    majority_its2 = case_when(
      str_detect(DIV, "^[A-I][0-9]+[A-Za-z]*") ~ str_extract(DIV, "^[A-I][0-9]+[A-Za-z]*"),
      str_detect(DIV, "_[A-I]$") ~ DIV,
      TRUE ~ DIV
    ),
    clade = genus
  )

#Look at the taxa table
head(taxa_df, 20)
table(taxa_df$genus, useNA = "always")
# A    B    C    D <NA>
# 47  118   98   34    0

#Convert taxa table to matrix with DIV names as rownames
taxa_mat <- taxa_df %>%
  column_to_rownames("DIV") %>%
  as.matrix()

#Confirm taxa alignment
all(rownames(taxa_mat) == colnames(otu_mat))
#True

# Build phyloseq object
ps_its2 <- phyloseq(
  otu_table(otu_mat, taxa_are_rows = FALSE),
  sample_data(samdf_ps),
  tax_table(taxa_mat)
)
ps_its2
# otu_table()   OTU Table:         [ 297 taxa and 60 samples ]
# sample_data() Sample Data:       [ 60 samples by 43 sample variables ]
# tax_table()   Taxonomy Table:    [ 297 taxa by 3 taxonomic ranks ]

#Transform to relative abundance and convert to long format#

#Convert absolute counts to relative abundance within each sample
ps_its2_rel <- transform_sample_counts(ps_its2, function(x) x / sum(x))
ps_its2_rel

#Melt phyloseq object to long format
its2_long_rel <- psmelt(ps_its2_rel)

#Inspect structure
colnames(its2_long_rel)
head(its2_long_rel)

#Clean and retain the columns that we care about
its2_long_rel <- its2_long_rel %>%
  as_tibble() %>%
  rename(
    sample_name = Sample,
    its2_type = OTU,
    rel_abund = Abundance
  ) %>%
  mutate(
    sample_name = as.character(sample_name),
    sample_id = as.integer(sample_id),
    health_state = factor(health_state, levels = c("Healthy", "Diseased")),
    lineage = factor(lineage, levels = c("1", "2")),
    site = factor(site),
    genus = factor(genus),
    majority_its2 = as.character(majority_its2),
    clade = factor(clade)
  ) %>%
  arrange(sample_id)

#Sanity check - each sample should add up to 1
its2_long_rel %>%
  group_by(sample_name, sample_id) %>%
  summarise(total_rel = sum(rel_abund), .groups = "drop") %>%
  arrange(sample_id)

its2_long_rel %>%
  distinct(sample_name, sample_id, health_state, lineage, site) %>%
  summarise(
    n_samples = n(),
    missing_health = sum(is.na(health_state)),
    missing_lineage = sum(is.na(lineage)),
    missing_site = sum(is.na(site))
  )

its2_long_rel %>%
  distinct(sample_name, sample_id, health_state, lineage, site) %>%
  count(health_state)

its2_long_rel %>%
  distinct(sample_name, sample_id, health_state, lineage, site) %>%
  arrange(sample_id)

#Collapse DIVs into grouped symbiont categories#

its2_grouped <- its2_long_rel %>%
  mutate(
    sym_group = case_when(
      str_detect(its2_type, "_A$") ~ "As",
      str_detect(its2_type, "_B$") ~ "Bs",
      str_detect(its2_type, "_C$") ~ "C-other",
      str_detect(its2_type, "_D$") ~ "Ds",
      str_detect(its2_type, "^A") ~ "As",
      str_detect(its2_type, "^B") ~ "Bs",
      its2_type == "C1" ~ "C1",
      its2_type == "C3" ~ "C3",
      str_detect(its2_type, "^D") ~ "Ds",
      str_detect(its2_type, "^C") ~ "C-other",
      TRUE ~ NA_character_
    )
  )

#Ensure the grouping worked
table(its2_grouped$sym_group, useNA = "always")
# As      Bs C-other      C1      C3      Ds    <NA>
#   2820    7080    5760      60      60    2040       0

#Sum within each sample
its2_grouped_sum <- its2_grouped %>%
  filter(!is.na(sym_group)) %>%
  group_by(sample_name, sample_id, health_state, lineage, site, sym_group) %>%
  summarise(rel_abund = sum(rel_abund), .groups = "drop")


#3. Exploratory bar plots (with / without A types)####
#Fork in the road - to keep or not to keep As in the final figure
#Version 1 - keep As
its2_grouped_keepA <- its2_grouped_sum

#Version 2 - remove As and renormalize
its2_grouped_noA <- its2_grouped_sum %>%
  filter(sym_group != "As") %>%
  group_by(sample_name, sample_id) %>%
  mutate(rel_abund = rel_abund / sum(rel_abund)) %>%
  ungroup()

#Check that renormalization worked after A removal
its2_grouped_noA %>%
  group_by(sample_name, sample_id) %>%
  summarise(total_rel = sum(rel_abund), .groups = "drop")

#Make the plotting order explicit
its2_grouped_keepA <- its2_grouped_keepA %>%
  mutate(
    sym_group = factor(sym_group, levels = c("As", "Bs", "C1", "C3", "C-other", "Ds")),
    health_state = factor(health_state, levels = c("Healthy", "Diseased")),
    lineage = forcats::fct_na_value_to_level(lineage, level = "NA")
  ) %>%
  arrange(sample_id)

its2_grouped_noA <- its2_grouped_noA %>%
  mutate(
    sym_group = factor(sym_group, levels = c("Bs", "C1", "C3", "C-other", "Ds")),
    health_state = factor(health_state, levels = c("Healthy", "Diseased")),
    lineage = forcats::fct_na_value_to_level(lineage, level = "NA")
  ) %>%
  arrange(sample_id)

#Run quick checks (every sample should total 1)
its2_grouped_keepA %>%
  group_by(sample_id) %>%
  summarise(total_rel = sum(rel_abund), .groups = "drop") %>%
  summary()

its2_grouped_noA %>%
  group_by(sample_id) %>%
  summarise(total_rel = sum(rel_abund), .groups = "drop") %>%
  summary()

head(its2_grouped_keepA)
head(its2_grouped_noA)

#Plot with As
ggplot(its2_grouped_keepA,
       aes(x = factor(sample_id), y = rel_abund, fill = sym_group)) +
  geom_col(width = 0.95) +
  theme_bw() +
  labs(
    x = "Sample ID",
    y = "Relative abundance",
    fill = "Symbiont group",
    title = "ITS2 composition (with A types)"
  ) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  )

#Plot without As
ggplot(its2_grouped_noA,
       aes(x = factor(sample_id), y = rel_abund, fill = sym_group)) +
  geom_col(width = 0.95) +
  theme_bw() +
  labs(
    x = "Sample ID",
    y = "Relative abundance",
    fill = "Symbiont group",
    title = "ITS2 composition (A types removed)"
  ) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)
  )

#Continue without As - much cleaner without

#Symbiodinium (A) share of post-MED reads per sample, for Methods
a_pct <- its2_grouped_keepA %>%
  filter(sym_group == "As") %>%
  mutate(pct_A = 100 * rel_abund)

nrow(a_pct)                      # should be 60, one row per colony
range(a_pct$pct_A)               # XX-XX for the sentence
summary(a_pct$pct_A)             # mean and median, as backup for "low abundance"
sum(a_pct$pct_A == 0)            # colonies with no A reads at all
a_pct %>% arrange(desc(pct_A)) %>% select(sample_id, pct_A) %>% head()   # highest-A colonies

#4. Individual Fig 3 panels####
# The data frames and strip styles built here are also used by the combined figure (section 5).

#Set site order (north to south)
site_levels <- c(
  "Lagoon Reef",
  "CBC House Reef",
  "CBC 30 South",
  "South Reef 30 North",
  "South Reef 60 Central"
)

plot_df <- its2_grouped_noA %>%
  mutate(
    health_state = as.character(health_state),
    health_state = case_when(
      health_state == "Healthy" ~ "Healthy",
      health_state == "Diseased" ~ "Diseased",
      TRUE ~ NA_character_
    ),
    health_state = factor(health_state, levels = c("Healthy", "Diseased")),
    
    lineage = as.character(lineage),
    lineage = case_when(
      lineage == "1" ~ "Lineage 1",
      lineage == "2" ~ "Lineage 2",
      lineage %in% c("NA", "na") ~ "NA",
      is.na(lineage) ~ "NA",
      TRUE ~ "NA"
    ),
    lineage = factor(lineage, levels = c("Lineage 1", "Lineage 2", "NA")),
    
    site = as.character(site),
    site = case_when(
      site == "cbc_house_reef" ~ "CBC House Reef",
      site == "Lagoon_Reef" ~ "Lagoon Reef",
      site == "cbc_30_South" ~ "CBC 30 South",
      site == "south_reef_30_North" ~ "South Reef 30 North",
      site == "south_reef_60_central" ~ "South Reef 60 Central",
      site == "S. Reef 60 C." ~ "South Reef 60 Central",
      TRUE ~ NA_character_
    ),
    site = factor(site, levels = site_levels)
  ) %>%
  arrange(lineage, health_state, site, sample_id) %>%
  mutate(sample_id = factor(sample_id, levels = unique(sample_id)))

#Make sample-level strip table
sample_strips <- plot_df %>%
  distinct(sample_id, lineage, health_state, site)

#Add strip geometry
strip_h <- 0.06
gap <- 0.00
upper_y <- -(gap + strip_h / 2)
lower_y <- -(2 * gap + strip_h + strip_h / 2)
ymin <- -(2 * gap + 2 * strip_h)
ymax <- 1

#Add styling to the bottom strips
strip_bg <- list(
  element_rect(fill = lineage_cols_its2["Lineage 1"], colour = "black"),
  element_rect(fill = lineage_cols_its2["Lineage 2"], colour = "black")
)

strip_txt <- list(
  element_text(face = "bold", colour = "white"),
  element_text(face = "bold", colour = "white")
)

########Lineage panel########
p_lineage <- ggplot() +
  geom_col(
    data = plot_df,
    aes(x = sample_id, y = rel_abund, fill = sym_group),
    width = 1,
    colour = "black",
    linewidth = 0.08
  ) +
  scale_fill_manual(
    name = "Majority ITS2",
    values = sym_group_cols,
    drop = TRUE
  ) +
  guides(fill = guide_legend(order = 1, nrow = 2)) +
  
  ggh4x::facet_grid2(
    cols = vars(lineage),
    scales = "free_x",
    space = "free_x",
    strip = ggh4x::strip_themed(
      background_x = strip_bg,
      text_x = strip_txt
    )
  ) +
  
  ggnewscale::new_scale_fill() +
  geom_tile(
    data = sample_strips,
    aes(x = sample_id, y = upper_y, fill = site),
    width = 1,
    height = strip_h,
    colour = "black",     # black outline around each cell
    linewidth = 0.2
  ) +
  scale_fill_manual(
    name = "Site",
    values = site_cols_its2,
    drop = FALSE
  ) +
  guides(fill = guide_legend(order = 2, nrow = 3)) +
  
  ggnewscale::new_scale_fill() +
  geom_tile(
    data = sample_strips,
    aes(x = sample_id, y = lower_y, fill = health_state),
    width = 1,
    height = strip_h,
    colour = "black",     # black outline around each cell
    linewidth = 0.2
  ) +
  scale_fill_manual(
    name = "Health state",
    values = health_cols,
    drop = FALSE
  ) +
  guides(fill = guide_legend(order = 3, nrow = 2)) +
  
  labs(
    x = "Sample ID",
    y = "Relative abundance"
  ) +
  coord_cartesian(
    ylim = c(ymin, ymax),
    expand = FALSE,
    clip = "off"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
    panel.spacing.x = unit(0.2, "lines"),
    legend.position = "bottom",
    strip.text = element_text(size = 12),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14)
  )
p_lineage

ggsave("fig3A_its2_lineage.png", p_lineage,
       width = 250, height = 140, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")

########Site panel########
#Site order: north to south, with abbreviated last label for strip
site_levels_sitepanel <- c(
  "Lagoon Reef",
  "CBC House Reef",
  "CBC 30 South",
  "South Reef 30 North",
  "S. Reef 60 C."
)

plot_df_site <- its2_grouped_noA %>%
  mutate(
    health_state = as.character(health_state),
    health_state = case_when(
      health_state == "Healthy" ~ "Healthy",
      health_state == "Diseased" ~ "Diseased",
      TRUE ~ NA_character_
    ),
    health_state = factor(health_state, levels = c("Healthy", "Diseased")),
    
    lineage = as.character(lineage),
    lineage = case_when(
      lineage == "1" ~ "Lineage 1",
      lineage == "2" ~ "Lineage 2",
      lineage %in% c("NA", "na") ~ "NA",
      is.na(lineage) ~ "NA",
      TRUE ~ "NA"
    ),
    lineage = factor(lineage, levels = c("Lineage 1", "Lineage 2", "NA")),
    
    site = as.character(site),
    site = case_when(
      site == "cbc_house_reef" ~ "CBC House Reef",
      site == "Lagoon_Reef" ~ "Lagoon Reef",
      site == "cbc_30_South" ~ "CBC 30 South",
      site == "south_reef_30_North" ~ "South Reef 30 North",
      site == "south_reef_60_central" ~ "S. Reef 60 C.",
      site == "CBC House Reef" ~ "CBC House Reef",
      site == "Lagoon Reef" ~ "Lagoon Reef",
      site == "CBC 30 South" ~ "CBC 30 South",
      site == "South Reef 30 North" ~ "South Reef 30 North",
      site == "South Reef 60 Central" ~ "S. Reef 60 C.",
      site == "S. Reef 60 C." ~ "S. Reef 60 C.",
      TRUE ~ NA_character_
    ),
    site = factor(site, levels = site_levels_sitepanel)
  ) %>%
  arrange(site, lineage, health_state, sample_id) %>%
  mutate(sample_id = factor(sample_id, levels = unique(sample_id)))

# Sample-level strip table
sample_strips_site <- plot_df_site %>%
  distinct(sample_id, health_state, lineage, site)

# Top strip styling
site_strip_bg <- list(
  element_rect(fill = site_cols_sitepanel["Lagoon Reef"],         colour = "black"),
  element_rect(fill = site_cols_sitepanel["CBC House Reef"],      colour = "black"),
  element_rect(fill = site_cols_sitepanel["CBC 30 South"],        colour = "black"),
  element_rect(fill = site_cols_sitepanel["South Reef 30 North"], colour = "black"),
  element_rect(fill = site_cols_sitepanel["S. Reef 60 C."],       colour = "black")
)

site_strip_txt <- list(
  element_text(face = "bold", colour = "black", size = 10),
  element_text(face = "bold", colour = "black", size = 10),
  element_text(face = "bold", colour = "white", size = 10),
  element_text(face = "bold", colour = "white", size = 10),
  element_text(face = "bold", colour = "white", size = 10)   # white on the darkest grey
)

p_site <- ggplot() +
  geom_col(
    data = plot_df_site,
    aes(x = sample_id, y = rel_abund, fill = sym_group),
    width = 1,
    colour = "black",
    linewidth = 0.08
  ) +
  scale_fill_manual(
    name = "Majority ITS2",
    values = sym_group_cols,
    drop = TRUE
  ) +
  guides(fill = guide_legend(order = 1, nrow = 2)) +
  
  ggh4x::facet_grid2(
    cols = vars(site),
    scales = "free_x",
    space = "free_x",
    strip = ggh4x::strip_themed(
      background_x = site_strip_bg,
      text_x = site_strip_txt
    )
  ) +
  
  ggnewscale::new_scale_fill() +
  geom_tile(
    data = sample_strips_site,
    aes(x = sample_id, y = upper_y, fill = lineage),
    width = 1,
    height = strip_h,
    colour = "black",     # black outline around each cell
    linewidth = 0.2
  ) +
  scale_fill_manual(
    name = "Lineage",
    values = lineage_cols_its2,
    drop = TRUE
  ) +
  guides(fill = guide_legend(order = 2, nrow = 3)) +
  
  ggnewscale::new_scale_fill() +
  geom_tile(
    data = sample_strips_site,
    aes(x = sample_id, y = lower_y, fill = health_state),
    width = 1,
    height = strip_h,
    colour = "black",     # black outline around each cell
    linewidth = 0.2
  ) +
  scale_fill_manual(
    name = "Health state",
    values = health_cols,
    drop = FALSE
  ) +
  guides(fill = guide_legend(order = 3, nrow = 2)) +
  
  labs(
    x = "Sample ID",
    y = "Relative abundance"
  ) +
  coord_cartesian(
    ylim = c(ymin, ymax),
    expand = FALSE,
    clip = "off"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
    panel.spacing.x = unit(0.15, "lines"),
    legend.position = "bottom",
    strip.text = element_text(size = 10),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14)
  )

p_site

ggsave("fig3B_its2_site.png", p_site,
       width = 250, height = 140, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")

########Health panel########
site_levels_healthpanel <- c(
  "Lagoon Reef",
  "CBC House Reef",
  "CBC 30 South",
  "South Reef 30 North",
  "South Reef 60 Central"
)

plot_df_health <- its2_grouped_noA %>%
  mutate(
    health_state = as.character(health_state),
    health_state = case_when(
      health_state == "Healthy" ~ "Healthy",
      health_state == "Diseased" ~ "Diseased",
      TRUE ~ NA_character_
    ),
    health_state = factor(health_state, levels = c("Healthy", "Diseased")),
    
    lineage = as.character(lineage),
    lineage = case_when(
      lineage == "1" ~ "Lineage 1",
      lineage == "2" ~ "Lineage 2",
      lineage %in% c("NA", "na") ~ "NA",
      is.na(lineage) ~ "NA",
      TRUE ~ "NA"
    ),
    lineage = factor(lineage, levels = c("Lineage 1", "Lineage 2", "NA")),
    
    site = as.character(site),
    site = case_when(
      site == "cbc_house_reef" ~ "CBC House Reef",
      site == "Lagoon_Reef" ~ "Lagoon Reef",
      site == "cbc_30_South" ~ "CBC 30 South",
      site == "south_reef_30_North" ~ "South Reef 30 North",
      site == "south_reef_60_central" ~ "South Reef 60 Central",
      site == "CBC House Reef" ~ "CBC House Reef",
      site == "Lagoon Reef" ~ "Lagoon Reef",
      site == "CBC 30 South" ~ "CBC 30 South",
      site == "South Reef 30 North" ~ "South Reef 30 North",
      site == "South Reef 60 Central" ~ "South Reef 60 Central",
      site == "S. Reef 60 C." ~ "South Reef 60 Central",
      TRUE ~ NA_character_
    ),
    site = factor(site, levels = site_levels_healthpanel)
  ) %>%
  arrange(health_state, site, lineage, sample_id) %>%
  mutate(sample_id = factor(sample_id, levels = unique(sample_id)))

# Sample-level strip table
sample_strips_health <- plot_df_health %>%
  distinct(sample_id, health_state, lineage, site)

# Strip styling for health-state facets
health_strip_bg <- list(
  element_rect(fill = health_cols["Healthy"],  colour = "black"),
  element_rect(fill = health_cols["Diseased"], colour = "black")
)

health_strip_txt <- list(
  element_text(face = "bold", colour = "black", size = 12),
  element_text(face = "bold", colour = "black", size = 12)
)

p_health <- ggplot() +
  geom_col(
    data = plot_df_health,
    aes(x = sample_id, y = rel_abund, fill = sym_group),
    width = 1,
    colour = "black",
    linewidth = 0.08
  ) +
  scale_fill_manual(
    name = "Majority ITS2",
    values = sym_group_cols,
    drop = TRUE
  ) +
  guides(fill = guide_legend(order = 1, nrow = 2)) +
  
  ggh4x::facet_grid2(
    cols = vars(health_state),
    scales = "free_x",
    space = "free_x",
    strip = ggh4x::strip_themed(
      background_x = health_strip_bg,
      text_x = health_strip_txt
    )
  ) +
  
  ggnewscale::new_scale_fill() +
  geom_tile(
    data = sample_strips_health,
    aes(x = sample_id, y = upper_y, fill = site),
    width = 1,
    height = strip_h,
    colour = "black",     # black outline around each cell
    linewidth = 0.2
  ) +
  scale_fill_manual(
    name = "Site",
    values = site_cols_its2,
    drop = FALSE
  ) +
  guides(fill = guide_legend(order = 2, nrow = 3)) +
  
  ggnewscale::new_scale_fill() +
  geom_tile(
    data = sample_strips_health,
    aes(x = sample_id, y = lower_y, fill = lineage),
    width = 1,
    height = strip_h,
    colour = "black",     # black outline around each cell
    linewidth = 0.2
  ) +
  scale_fill_manual(
    name = "Lineage",
    values = lineage_cols_its2,
    drop = TRUE
  ) +
  guides(fill = guide_legend(order = 3, nrow = 2)) +
  
  labs(
    x = "Sample ID",
    y = "Relative abundance"
  ) +
  coord_cartesian(
    ylim = c(ymin, ymax),
    expand = FALSE,
    clip = "off"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
    panel.spacing.x = unit(0.15, "lines"),
    legend.position = "bottom",
    strip.text = element_text(size = 12),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14)
  )

p_health

ggsave("fig3C_its2_health.png", p_health,
       width = 250, height = 140, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")


#5. Figure 3 - Combined ITS2 figure (A = lineage, B = site, C = health)####

# One fill scale per variable, identical in every panel.
# Panels hide their legends; a legend-only plot supplies one merged legend in a fixed order.
fig3_scale <- function(var, show_guide = FALSE) {
  spec <- list(
    sym_group    = list(name = "Majority ITS2", values = sym_group_cols,    order = 1, nrow = 3),
    site         = list(name = "Site",          values = site_cols_its2,    order = 2, nrow = 3),
    lineage      = list(name = "Lineage",       values = lineage_cols_its2, order = 3, nrow = 3),
    health_state = list(name = "Health",        values = health_cols,       order = 4, nrow = 3)
  )[[var]]
  scale_fill_manual(
    name = spec$name, values = spec$values,
    limits = if (var == "site") site_levels else names(spec$values), drop = FALSE,
    guide = if (show_guide) guide_legend(order = spec$order, nrow = spec$nrow) else "none"
  )
}

# One panel: stacked bars faceted by facet_var, plus two annotation strips under the bars
fig3_panel <- function(df, strips, facet_var, strip_bg, strip_txt, top_var, bottom_var) {
  ggplot() +
    geom_col(data = df, aes(x = sample_id, y = rel_abund, fill = sym_group),
             width = 1, colour = "black", linewidth = 0.08) +
    fig3_scale("sym_group") +
    ggh4x::facet_grid2(
      cols = vars(.data[[facet_var]]), scales = "free_x", space = "free_x",
      strip = ggh4x::strip_themed(background_x = strip_bg, text_x = strip_txt)
    ) +
    ggnewscale::new_scale_fill() +
    geom_tile(data = strips, aes(x = sample_id, y = upper_y, fill = .data[[top_var]]),
              width = 1, height = strip_h, colour = "black", linewidth = 0.2) +   # black outline
    fig3_scale(top_var) +
    ggnewscale::new_scale_fill() +
    geom_tile(data = strips, aes(x = sample_id, y = lower_y, fill = .data[[bottom_var]]),
              width = 1, height = strip_h, colour = "black", linewidth = 0.2) +   # black outline
    fig3_scale(bottom_var) +
    scale_y_continuous(breaks = seq(0, 1, 0.25), labels = function(x) sprintf("%.2f", x)) +
    coord_cartesian(ylim = c(ymin, ymax), expand = FALSE, clip = "off") +
    labs(x = NULL, y = "Relative abundance") +
    theme_bw() +
    theme(
      axis.text.x  = element_blank(),
      axis.text.y  = element_text(size = 10),
      axis.title.y = element_text(size = 14),
      strip.text   = element_text(size = 12),
      panel.spacing.x = unit(0.15, "lines")
    )
}

# Site strip text: dark text on the two lightest greys, white on the darker three
fig3_site_strip_txt <- list(
  element_text(face = "bold", colour = "black", size = 10),
  element_text(face = "bold", colour = "black", size = 10),
  element_text(face = "bold", colour = "white", size = 10),
  element_text(face = "bold", colour = "white", size = 10),
  element_text(face = "bold", colour = "white", size = 10)
)

# Panels (strips under bars: A = site / health, B = lineage / health, C = site / lineage)
fig3A <- fig3_panel(plot_df,        sample_strips,        "lineage",
                    strip_bg,        strip_txt,            "site",    "health_state")
fig3B <- fig3_panel(plot_df_site,   sample_strips_site,   "site",
                    site_strip_bg,   fig3_site_strip_txt,  "lineage", "health_state")
fig3C <- fig3_panel(plot_df_health, sample_strips_health, "health_state",
                    health_strip_bg, health_strip_txt,     "site",    "lineage")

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
  leg_layer("site", site_cols_its2) +
  ggnewscale::new_scale_fill() +
  leg_layer("lineage", lineage_cols_its2) +
  ggnewscale::new_scale_fill() +
  leg_layer("health_state", health_cols) +
  theme_void()

# Stack A / B / C with the merged legend at the bottom
fig3 <- fig3A / fig3B / fig3C / fig3_legend +
  plot_layout(heights = c(1, 1, 1, 0), guides = "collect") +
  plot_annotation(tag_levels = list(c("A.", "B.", "C.", ""))) &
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

ggsave("fig3_its2_combined.png", fig3,
       width = 250, height = 240, units = "mm",   # 10 mm taller for the larger legend
       dpi = 1200, device = ragg::agg_png, bg = "white")


#6. Statistics####
# Same tests ran on the 16S ASVs (03_16S_stats_figs.R): PERMANOVA on Bray-Curtis
# dissimilarities + PCoA, Shannon diversity, and ANCOM-BC2 differential abundance.


####6a. Phyloseq object for statistics####
# Symbiont group for every DIV (same rules as its2_grouped in section 2)
sym_group_of <- function(div) {
  case_when(
    str_detect(div, "_A$") ~ "As",
    str_detect(div, "_B$") ~ "Bs",
    str_detect(div, "_C$") ~ "C-other",
    str_detect(div, "_D$") ~ "Ds",
    str_detect(div, "^A") ~ "As",
    str_detect(div, "^B") ~ "Bs",
    div == "C1" ~ "C1",
    div == "C3" ~ "C3",
    str_detect(div, "^D") ~ "Ds",
    str_detect(div, "^C") ~ "C-other",
    TRUE ~ NA_character_
  )
}

tax_stats <- data.frame(tax_table(ps_its2)) %>%
  rownames_to_column("DIV") %>%
  mutate(sym_group = sym_group_of(DIV)) %>%
  column_to_rownames("DIV") %>%
  as.matrix()

ps_stats <- ps_its2
tax_table(ps_stats) <- tax_table(tax_stats)

ps_stats <- subset_taxa(ps_stats, sym_group != "As")                       # drop A DIVs
ps_stats <- subset_samples(ps_stats, !is.na(lineage) & !is.na(health_state) & !is.na(site))
ps_stats <- prune_samples(sample_sums(ps_stats) > 0, ps_stats)            # drop samples left with 0 reads
ps_stats <- prune_taxa(taxa_sums(ps_stats) > 0, ps_stats)
ps_stats
nsamples(ps_stats)   # number of colonies in the ITS2 statistics (report this n)

# Sites north to south in model output (raw SymPortal metadata names)
site_order_raw <- c("Lagoon_Reef", "cbc_house_reef", "cbc_30_South",
                    "south_reef_30_North", "south_reef_60_central")
sd_stats <- sample_data(ps_stats)
if (all(unique(as.character(sd_stats$site)) %in% site_order_raw)) {
  sd_stats$site <- factor(as.character(sd_stats$site), levels = site_order_raw)
  sample_data(ps_stats) <- sd_stats
} else {
  warning("ITS2 site names differ from site_order_raw; site order left as is")
}

ps_stats_rel <- transform_sample_counts(ps_stats, function(x) x / sum(x))

####6b. PERMANOVA + PCoA (Bray-Curtis, DIV level)####
its2_dist <- phyloseq::distance(ps_stats_rel, method = "bray")
its2_df   <- data.frame(sample_data(ps_stats_rel))

set.seed(1)   # permutations are random; this makes the p-values reproducible
its2_PERMAOV <- adonis2(its2_dist ~ health_state + lineage + site,
                        data = its2_df,
                        by = "terms")      # sequential terms, as in the 16S PERMANOVA
its2_PERMAOV

# Permutation test for adonis under reduced model
# Terms added sequentially (first to last)
# Permutation: free
# Number of permutations: 999
# 
# adonis2(formula = its2_dist ~ health_state + lineage + site, data = its2_df, by = "terms")
# Df SumOfSqs      R2      F Pr(>F)   
# health_state  1   0.6640 0.06061 4.4318  0.026 * 
#   lineage       1   1.1837 0.10805 7.9001  0.004 **
#   site          4   1.1665 0.10648 1.9463  0.070 . 
# Residual     53   7.9409 0.72486                 
# Total        59  10.9551 1.00000                 
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Robustness checks before reporting the PERMANOVA:
# (a) each term tested after the others, permutations restricted within site
#     Note: with permutations blocked by site, the site term can't be tested here; read health
#     and lineage from this run, and site from the free-permutation run above.
set.seed(1)
its2_PERMAOV_marg <- adonis2(its2_dist ~ health_state + lineage + site,
                             data = its2_df,
                             by = "margin",
                             permutations = how(nperm = 9999, blocks = its2_df$site))
its2_PERMAOV_marg

# Permutation test for adonis under reduced model
# Marginal effects of terms
# Blocks:  its2_df$site 
# Permutation: free
# Number of permutations: 9999
# 
# adonis2(formula = its2_dist ~ health_state + lineage + site, data = its2_df, permutations = how(nperm = 9999, blocks = its2_df$site), by = "margin")
# Df SumOfSqs      R2      F Pr(>F)  
# health_state  1   0.4778 0.04362 3.1891 0.0460 *
#   lineage       1   0.2829 0.02582 1.8880 0.1199  
# site          4   1.1665 0.10648 1.9463 0.8929  
# Residual     53   7.9409 0.72486                
# Total        59  10.9551 1.00000                
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# (a2) health x lineage interaction (Sarah's comment), permutations restricted within site.
#      With by = "margin", only the interaction (and site) are tested; ignore the site row
#      because blocked permutations can't test site. Not significant, so the main-effects
#      model above is reported. Interactions with site aren't tested: L1 is absent from the
#      deepest site, and health x site leaves ~6 colonies per combination.
set.seed(1)
its2_PERMAOV_int <- adonis2(its2_dist ~ site + health_state * lineage,
                            data = its2_df,
                            by = "margin",
                            permutations = how(nperm = 9999, blocks = its2_df$site))
its2_PERMAOV_int

# Permutation test for adonis under reduced model
# Marginal effects of terms
# Blocks:  its2_df$site 
# Permutation: free
# Number of permutations: 9999
# 
# adonis2(formula = its2_dist ~ site + health_state * lineage, data = its2_df, permutations = how(nperm = 9999, blocks = its2_df$site), by = "margin")
#                      Df SumOfSqs      R2      F Pr(>F)
# site                  4   1.2044 0.10994 1.9829 0.8658
# health_state:lineage  1   0.0452 0.00413 0.2977 0.7668
# Residual             52   7.8957 0.72074              
# Total                59  10.9551 1.00000              

# (b) do groups differ in spread (dispersion) rather than composition?
set.seed(1)
permutest(betadisper(its2_dist, its2_df$health_state), permutations = 9999)

# Permutation test for homogeneity of multivariate dispersions
# Permutation: free
# Number of permutations: 9999
# 
# Response: Distances
# Df  Sum Sq  Mean Sq      F N.Perm Pr(>F)
# Groups     1 0.04478 0.044778 1.1065   9999 0.2956
# Residuals 58 2.34715 0.040468  

permutest(betadisper(its2_dist, its2_df$lineage),      permutations = 9999)

# Permutation test for homogeneity of multivariate dispersions
# Permutation: free
# Number of permutations: 9999
# 
# Response: Distances
# Df  Sum Sq  Mean Sq      F N.Perm Pr(>F)
# Groups     1 0.09517 0.095172 2.1308   9999  0.147
# Residuals 58 2.59058 0.044665     

# PCoA (same settings as 16S PCoA)
its2_PCoA <- cmdscale(its2_dist, eig = TRUE, add = TRUE)
its2_PCoA_pctexp <- (its2_PCoA$eig / sum(its2_PCoA$eig)) * 100
its2_PCoA_pctexp[1:2]   # % variance explained by PCo1 and PCo2
# [1] 49.12690 15.51572

its2_PCoA_df <- its2_df
its2_PCoA_df$PCo1 <- its2_PCoA$points[, 1]
its2_PCoA_df$PCo2 <- its2_PCoA$points[, 2]

####6g. Supplementary Figure: ITS2 PCoA by health state, lineage and site####
# Plots the PCoA already computed in 6b (its2_PCoA, its2_PCoA_pctexp, its2_PCoA_df) and
# labels each panel with the PERMANOVA result reported in Results 3.3:
#   health state and lineage = marginal test, permutations within site (its2_PERMAOV_marg)
#   site                     = sequential test, unrestricted permutations (its2_PERMAOV)
# Needs: tidyverse, patchwork (both loaded at the top of this script).

# Site labels, north-to-south order and shapes (same shapes as Figs 2 and 4)
site_lab_map <- c("Lagoon_Reef"           = "CBC Lagoon Reef",
                  "cbc_house_reef"        = "CBC House Reef",
                  "cbc_30_South"          = "CBC 30 South",
                  "south_reef_30_North"   = "South Reef 30 North",
                  "south_reef_60_central" = "South Reef 60 Central")
site_shapes_its2 <- c("CBC Lagoon Reef"       = 15,   # square
                      "CBC House Reef"        = 17,   # triangle
                      "CBC 30 South"          = 16,   # circle
                      "South Reef 30 North"   = 3,    # plus
                      "South Reef 60 Central" = 7)    # boxed X
# Light = north, dark = south (darker than the Fig 1 greys so points show on white)
site_cols_pcoa <- c("CBC Lagoon Reef"       = "#bdbdbd",
                    "CBC House Reef"        = "#969696",
                    "CBC 30 South"          = "#737373",
                    "South Reef 30 North"   = "#525252",
                    "South Reef 60 Central" = "#000000")
health_cols_pts <- c("Healthy" = col_healthy, "Diseased" = "burlywood3")  # as in 16S Fig 4
lin_cols_pcoa   <- c("1" = col_L1, "2" = col_L2)

pcoa_df <- its2_PCoA_df %>%
  mutate(Site         = factor(unname(site_lab_map[as.character(site)]), levels = names(site_shapes_its2)),
         health_state = factor(health_state, levels = c("Healthy", "Diseased")),
         lineage      = factor(lineage, levels = c("1", "2")))
stopifnot(!anyNA(pcoa_df$Site), !anyNA(pcoa_df$health_state), !anyNA(pcoa_df$lineage))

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
  p <- ggplot(pcoa_df, aes(x = PCo1, y = PCo2)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "black")
  # 95% t-distribution ellipses per group (off for site: 6-18 colonies per site)
  if (ellipses) p <- p + stat_ellipse(aes(colour = .data[[colour_var]]), type = "t", level = 0.95,
                                      linewidth = 0.5, show.legend = FALSE)
  p +
    geom_point(aes(colour = .data[[colour_var]], shape = Site), size = 2) +
    scale_colour_manual(values = colour_vals, labels = colour_labs, name = legend_title) +
    scale_shape_manual(values = site_shapes_its2, name = "Site") +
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
p_pcoa_lineage <- its2_pcoa_panel("lineage", lin_cols_pcoa, c("1" = "Lineage 1", "2" = "Lineage 2"),
                                  "Lineage", perm_lab(its2_PERMAOV_marg, "lineage"))
p_pcoa_site <- its2_pcoa_panel("Site", site_cols_pcoa, waiver(), "Site",
                               perm_lab(its2_PERMAOV, "site"), ellipses = FALSE)

supp_fig_its2_pcoa <- (p_pcoa_health | p_pcoa_lineage | p_pcoa_site) +
  plot_annotation(tag_levels = "A")
supp_fig_its2_pcoa

ggsave("suppfig_its2_pcoa.png", supp_fig_its2_pcoa,
       width = 11, height = 5, units = "in", dpi = 600, bg = "white")



####6c. Alpha diversity (Shannon index, DIV level)####
its2_shan <- estimate_richness(ps_stats, measures = "Shannon")
its2_shan_df <- cbind(data.frame(sample_data(ps_stats)), its2_shan)

its2_shan_mod <- lm(Shannon ~ health_state * lineage + site,
                    data = its2_shan_df,
                    contrasts = list(health_state = "contr.sum",
                                     lineage      = "contr.sum",
                                     site         = "contr.sum"))
its2_shan_AOV <- car::Anova(its2_shan_mod, type = "III")
its2_shan_AOV

# Anova Table (Type III tests)
# 
# Response: Shannon
# Sum Sq Df  F value    Pr(>F)    
# (Intercept)          102.713  1 623.2004 < 2.2e-16 ***
#   health_state           0.020  1   0.1229  0.727370    
# lineage                0.255  1   1.5459  0.219311    
# site                   2.587  4   3.9236  0.007389 ** 
#   health_state:lineage   0.004  1   0.0270  0.870176    
# Residuals              8.570 52                       
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Which sites differ? (Tukey-adjusted pairwise comparisons)
its2_shan_site <- emmeans(its2_shan_mod, pairwise ~ site, adjust = "tukey")
its2_shan_site$emmeans     # mean Shannon per site
# site                  emmean    SE df lower.CL upper.CL
# Lagoon_Reef             1.87 0.110 52     1.65     2.09
# cbc_house_reef          1.51 0.148 52     1.22     1.81
# cbc_30_South            1.45 0.116 52     1.22     1.69
# south_reef_30_North     1.29 0.115 52     1.06     1.52
# south_reef_60_central   1.70 0.180 52     1.33     2.06
# 
# Results are averaged over the levels of: health_state, lineage 
# Confidence level used: 0.95 

its2_shan_site$contrasts   # pairwise site differences

# contrast                                    estimate    SE df t.ratio p.value
# Lagoon_Reef - cbc_house_reef                  0.3570 0.183 52   1.952  0.3037
# Lagoon_Reef - cbc_30_South                    0.4171 0.162 52   2.576  0.0898
# Lagoon_Reef - south_reef_30_North             0.5861 0.159 52   3.692  0.0047
# Lagoon_Reef - south_reef_60_central           0.1769 0.214 52   0.827  0.9210
# cbc_house_reef - cbc_30_South                 0.0601 0.200 52   0.301  0.9982
# cbc_house_reef - south_reef_30_North          0.2292 0.193 52   1.185  0.7599
# cbc_house_reef - south_reef_60_central       -0.1801 0.244 52  -0.738  0.9465
# cbc_30_South - south_reef_30_North            0.1691 0.148 52   1.140  0.7847
# cbc_30_South - south_reef_60_central         -0.2402 0.192 52  -1.253  0.7203
# south_reef_30_North - south_reef_60_central  -0.4092 0.202 52  -2.022  0.2701
# 
# Results are averaged over the levels of: health_state, lineage 
# P value adjustment: tukey method for comparing a family of 5 estimates 

####6d. Differential abundance (ANCOM-BC2)####
# NOTE: ANCOM-BC2 estimates sampling bias from all taxa together. At the symbiont-group
# level there are only five groups (Bs, C1, C3, C-other, Ds), so that estimate rests on very
# few taxa; treat the group-level result as a guide and check it against 6e.

# By symbiont group (which majority clade differs?)

# ANCOM-BC2 is slow (mixed models), so each result is saved the first time and reloaded after.
# Delete the .rds file to force a rerun (e.g. after changing the data or the model).
# Speed-ups: pseudo_sens = FALSE skips the pseudo-count sensitivity refits (lfc, p and q are
# unchanged; only the passed_ss_ columns are dropped); n_cl runs on several cores
# (needs doParallel; check parallel::detectCores(); set n_cl = 1 if parallel runs error).
if (file.exists("ancom_its2_group.rds")) {
  ancom_its2_group <- readRDS("ancom_its2_group.rds")
} else {
  set.seed(1)
  ancom_its2_group <- ancombc2(data = ps_stats,
                               tax_level = "sym_group",
                               fix_formula = "health_state + lineage",
                               rand_formula = "(1 | site)",
                               p_adj_method = "holm",
                               prv_cut = 0,
                               pseudo_sens = FALSE,   # skip pseudo-count sensitivity refits (main slowdown)
                               n_cl = 4,              # cores to use
                               verbose = TRUE)        # prints progress
  saveRDS(ancom_its2_group, "ancom_its2_group.rds")
}
ancom_its2_group_res <- ancom_its2_group$res %>%
  select(taxon, starts_with("lfc_"), starts_with("q_"), starts_with("diff_"))
ancom_its2_group_res
# lfc_ = log fold change; q_ = Holm-adjusted p; diff_ = TRUE if significant
write.csv(ancom_its2_group_res, "ITS2_ANCOMBC2_symbiont_groups.csv", row.names = FALSE)

# By DIV
if (file.exists("ancom_its2_div.rds")) {
  ancom_its2_div <- readRDS("ancom_its2_div.rds")
} else {
  set.seed(1)
  ancom_its2_div <- ancombc2(data = ps_stats,
                             fix_formula = "health_state + lineage",
                             rand_formula = "(1 | site)",
                             p_adj_method = "holm",
                             prv_cut = 0,             # Ben's 16S setting; ancombc2 default is 0.10
                             pseudo_sens = FALSE,     # skip pseudo-count sensitivity refits (main slowdown)
                             n_cl = 4,                # cores to use
                             verbose = TRUE)          # prints progress
  saveRDS(ancom_its2_div, "ancom_its2_div.rds")
}
ancom_its2_div_res <- ancom_its2_div$res %>%
  select(taxon, starts_with("lfc_"), starts_with("q_"), starts_with("diff_"))
ancom_its2_div_res %>% filter(if_any(starts_with("diff_") & !contains("Intercept")))   # significant DIVs only
write.csv(ancom_its2_div_res, "ITS2_ANCOMBC2_DIVs.csv", row.names = FALSE)

####6e. Cross-check: per-group binomial GLMM####
# For each symbiont group: reads in that group out of all (non-A) reads per colony,
# with health state and lineage as fixed effects, site as a random intercept, and an
# observation-level random effect (1 | Sample) to absorb overdispersion.
# Unlike ANCOM-BC2, this does not depend on how many groups there are.
# Sum reads to one row per colony x symbiont group. (tax_glom() can't be used here: it also
# matches on the DIV-level columns of the taxonomy table, so it would leave one row per DIV.)
grp_counts <- psmelt(ps_stats) %>%
  as_tibble() %>%
  group_by(Sample, sym_group, health_state, lineage, site) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  group_by(Sample) %>%
  mutate(total = sum(Abundance)) %>%
  ungroup()

# Check: 5 rows per colony, and the five groups add up to 100% in every colony
stopifnot(all(table(grp_counts$Sample) == 5))
stopifnot(all(abs(tapply(grp_counts$Abundance / grp_counts$total, grp_counts$Sample, sum) - 1) < 1e-9))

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

# # A tibble: 10 × 5
# sym_group term           chisq        p    p_BH
# <chr>     <chr>          <dbl>    <dbl>   <dbl>
#   1 Bs        health_state  0.0136 0.907    0.907  
# 2 Bs        lineage       2.60   0.107    0.178  
# 3 C-other   health_state  1.53   0.217    0.361  
# 4 C-other   lineage       0.0379 0.846    0.846  
# 5 C1        health_state  3.34   0.0678   0.169  
# 6 C1        lineage       6.32   0.0120   0.0299 
# 7 C3        health_state  3.47   0.0625   0.169  
# 8 C3        lineage      12.2    0.000478 0.00239
# 9 Ds        health_state  0.321  0.571    0.714  
# 10 Ds        lineage       2.14   0.144    0.179  

write.csv(grp_tests, "ITS2_symbiont_group_GLMMs.csv", row.names = FALSE)

####6f. Values for Results####
its2_PERMAOV            # PERMANOVA: health state, lineage, site
its2_PCoA_pctexp[1:2]   # PCoA axis % variance explained
its2_shan_AOV           # Shannon diversity
ancom_its2_group_res    # which symbiont groups differ (ANCOM-BC2)
grp_tests               # cross-check of the same question (binomial GLMMs)
its2_PERMAOV_marg       # PERMANOVA robustness check (marginal, permutations within site)
its2_PERMAOV_int        # PERMANOVA health x lineage interaction check (n.s.; Methods 2.4)
its2_shan_site$contrasts   # Shannon: which sites differ

# Mean % of each symbiont group by lineage and by health state (directions + numbers for Results)
grp_pct <- grp_counts %>% mutate(pct = 100 * Abundance / total)
grp_pct %>%
  group_by(sym_group, lineage) %>%
  summarise(mean_pct = mean(pct), .groups = "drop") %>%
  pivot_wider(names_from = lineage, values_from = mean_pct, names_prefix = "L")

# # A tibble: 5 × 3
# sym_group    L1    L2
# <chr>     <dbl> <dbl>
#   1 Bs         1.72  1.11
# 2 C-other   23.9  21.9 
# 3 C1        51.0  29.3 
# 4 C3        11.0  37.6 
# 5 Ds        12.4  10.0 

grp_pct %>%
  group_by(sym_group, health_state) %>%
  summarise(mean_pct = mean(pct), .groups = "drop") %>%
  pivot_wider(names_from = health_state, values_from = mean_pct)

# # A tibble: 5 × 3
# sym_group Healthy Diseased
# <chr>       <dbl>    <dbl>
#   1 Bs           1.24     1.36
# 2 C-other     21.2     23.8 
# 3 C1          28.4     44.0 
# 4 C3          36.6     21.8 
# 5 Ds          12.5      8.98

grp_pct %>% filter(sym_group %in% c("C1","C3","C-other")) %>%
  group_by(Sample) %>% summarise(clad = sum(pct)) %>%
  summarise(mean_clad = mean(clad), n_majority = sum(clad > 50))

# # A tibble: 1 × 2
# mean_clad n_majority
# <dbl>      <int>
#   1      87.9         56

