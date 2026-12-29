####################################################################################################
# Donnelly & Schipfer et al. - Corallite density is associated with disease across lineages of a
# stress-tolerant coral (Siderastrea siderea, Carrie Bow Cay, Belize)
#
# Script 3: Corallite density, lineage and disease
# Heather Donnelly and James Schipfer
#
# Makes:
#   Table 2    Mixed models of lineage, corallite density and disease (Models 1-4)
#   Figure 2   Corallite density by lineage and health state
# Input (data/):
#   bz_r.csv   colony metadata, lineage and corallite density (den_avg_cm = corallites per cm2)
# Output (output/):
#   Table2_mixed_models.csv; Fig2 (.tiff and .png)
#
# Sections (the same in every script):
#   0. Setup    1. Load data    2. Statistics    3. Main figures    4. Supplementary figures and tables
#
# Run each script from the top in a fresh R session (Session > Restart R). R v4.4.0.
####################################################################################################

#0. Setup####
setwd("~/Documents/Postdoc/Belize/Disease/R/BelizeDisease/3_Corallite")   # change to this folder on your computer
dir.create("output", showWarnings = FALSE)

####Packages####
library(tidyverse)   # ggplot2, dplyr, tidyr, stringr, readr, tibble, forcats
library(ggh4x)       # facet_wrap2(), strip_themed() for Fig 2c
library(ggnewscale)  # new_scale_fill() for the Fig 2 legend
library(ggsignif)    # geom_signif() brackets
library(lme4)        # lmer(), glmer()
library(car)         # Anova(): Type II Wald chi-square tests
library(emmeans)     # emmeans(), emtrends()
library(DHARMa)      # residual checks
library(cowplot)     # get_plot_component() for the shared Fig 2 legend
library(patchwork)   # assembles Fig 2
# Also installed (called with ::, no library() needed): ragg

# Some of these packages mask dplyr's select(), rename(), etc. Re-attaching dplyr puts its versions in front.
detach("package:dplyr", character.only = TRUE, force = TRUE)
library(dplyr)

####Figure settings for Coral Reefs####
# Figures are drawn at their printed size: 174 mm (full page) wide, at most 234 mm tall,
# at least 600 dpi, 8-12 pt text, lines at least 0.3 pt, lowercase panel letters.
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


#1. Load data####
data <- read.csv("data/bz_r.csv")
data$lineage      <- factor(data$lineage)
data$health.state <- factor(data$health_state, levels = c("H", "D"), labels = c("Healthy", "Diseased"))
data$site         <- factor(data$site)
data$health_bin   <- as.integer(data$health.state == "Diseased")  # 1 = diseased, 0 = healthy

# Colonies used in every model and figure below (all 60)
mod_data <- data %>%
  drop_na(den_avg_cm, lineage, health.state, site)
stopifnot(nrow(mod_data) == 60)


#2. Statistics####

####Table 2 - Mixed models for lineage, corallite density and disease####
# All models: site as a random intercept; fixed effects tested with Type II Wald chi-square tests.

####Table 2, Model 1: Does lineage predict disease?####
ldmod <- glmer(health_bin ~ lineage + (1 | site),
               family = "binomial", data = mod_data)
ldAOV <- car::Anova(ldmod, type = "II")
ldAOV
#          Chisq Df Pr(>Chisq)
# lineage 1.8905  1     0.1691
isSingular(ldmod)   # TRUE: site variance estimated at 0 (boundary fit)

####Table 2, Model 2: Does lineage predict corallite density?####
lcmod <- lmer(den_avg_cm ~ lineage + (1 | site), data = mod_data)
lcAOV <- car::Anova(lcmod, type = "II")
lcAOV
#          Chisq Df Pr(>Chisq)
# lineage 4.5016  1    0.03386 *
fixef(lcmod)        # sign of lineage2 = direction of the L2 vs L1 difference
isSingular(lcmod) #FALSE

# Site-adjusted lineage means (+/- 95% CI), for Results 3.2
lc_emm <- emmeans(lcmod, ~ lineage, lmer.df = "asymptotic") %>%
  as.data.frame()
names(lc_emm)[grepl("LCL", names(lc_emm))] <- "lower"
names(lc_emm)[grepl("UCL", names(lc_emm))] <- "upper"
lc_emm
#  lineage    emmean        SE  df     lower    upper
#  1       11.840072 0.9169578 Inf 10.042868 13.63728
#  2        9.707445 0.7050890 Inf  8.325495 11.08939

####Table 2, Model 3: Does corallite density predict disease, independent of lineage?####
cdmod <- glmer(health_bin ~ lineage + den_avg_cm + (1 | site),
               family = "binomial", data = mod_data)
cdAOV <- car::Anova(cdmod, type = "II")
cdAOV
#             Chisq Df Pr(>Chisq)
# lineage    0.8327  1    0.36149
# den_avg_cm 6.6066  1    0.01016 *
isSingular(cdmod)

####Table 2, Model 4: Does the density effect on disease differ between lineages?####
cdint <- glmer(health_bin ~ lineage * den_avg_cm + (1 | site),
               family = "binomial", data = mod_data)
cdintAOV <- car::Anova(cdint, type = "II")
cdintAOV
#                     Chisq Df Pr(>Chisq)
# lineage            0.8402  1   0.359331
# den_avg_cm         6.6769  1   0.009767 **
# lineage:den_avg_cm 0.2738  1   0.600797
isSingular(cdint)

# Density effect on disease within each lineage (slope on the log-odds scale),
# for the Fig 2c p-values and Results 3.2
lineage_slopes <- emtrends(cdint, ~ lineage, var = "den_avg_cm") %>%
  test() %>%
  as.data.frame()
lineage_slopes
#  lineage den_avg_cm.trend        SE  df z.ratio p.value
#  1              0.2246841 0.1557598 Inf   1.443  0.1492
#  2              0.3391857 0.1537010 Inf   2.207  0.0273

####Table 2 - assemble and save####
anova_rows <- function(aov_tab, model_label) {
  data.frame(
    Model     = model_label,
    Predictor = rownames(aov_tab),
    Chisq     = round(aov_tab[["Chisq"]], 2),
    df        = aov_tab[["Df"]],
    p_value   = round(aov_tab[["Pr(>Chisq)"]], 3),
    row.names = NULL
  )
}

table2 <- bind_rows(
  anova_rows(ldAOV,    "1) Health ~ Lineage + (1 | Site)"),
  anova_rows(lcAOV,    "2) Density ~ Lineage + (1 | Site)"),
  anova_rows(cdAOV,    "3) Health ~ Lineage + Density + (1 | Site)"),
  anova_rows(cdintAOV, "4) Health ~ Lineage × Density + (1 | Site)")
) %>%
  mutate(Predictor = dplyr::recode(Predictor,
                            "lineage"            = "Lineage",
                            "den_avg_cm"         = "Density",
                            "lineage:den_avg_cm" = "Lineage × Density"))
table2
write.csv(table2, "output/Table2_mixed_models.csv", row.names = FALSE)

# p-values for the Fig 2 annotations
p_lineage_density <- lcAOV["lineage", "Pr(>Chisq)"]
p_density_disease <- cdAOV["den_avg_cm", "Pr(>Chisq)"]
p_density_L1 <- lineage_slopes$p.value[lineage_slopes$lineage == levels(mod_data$lineage)[1]]
p_density_L2 <- lineage_slopes$p.value[lineage_slopes$lineage == levels(mod_data$lineage)[2]]

####Effect sizes and model checks (Results 3.2, Methods 2.3)####
# Is site doing anything in the disease models?
isSingular(cdmod); VarCorr(cdmod)   # TRUE; site SD = 8.3e-09
isSingular(cdint); VarCorr(cdint)   # TRUE; site SD = 0

# Effect size, Model 3: odds ratio per 1 corallite cm-2 (+ 95% Wald CI)
exp(fixef(cdmod)["den_avg_cm"])                              # 1.33
exp(confint(cdmod, parm = "den_avg_cm", method = "Wald"))    # 1.07 to 1.66

# Raw medians by health state (Results 3.2)
mod_data %>%
  group_by(health.state) %>%
  summarise(median = median(den_avg_cm), n = n())
# Healthy 8.96 (n = 30); Diseased 11.8 (n = 30)

# Residual checks for Methods 2.3 (DHARMa simulated residuals)
set.seed(1)   # DHARMa simulations are random; this makes every check below reproducible

res_lc  <- simulateResiduals(lcmod)
res_cd  <- simulateResiduals(cdmod)
res_int <- simulateResiduals(cdint)

plot(res_lc)    # Model 2: KS, dispersion, outlier n.s.; no within-lineage deviation; Levene n.s.
plot(res_cd)    # Model 3: KS, dispersion, outlier n.s.; residual vs predicted quantile test significant
plot(res_int)   # Model 4: same pattern as Model 3


#3. Main figures####

####Figure 2 - Corallite density by lineage and health state####
# p-values come from the Table 2 mixed models (section 2):
#   2a = Model 2 (lineage -> density)
#   2b = Model 3 (density -> disease, accounting for lineage)
#   2c = within-lineage density slopes from Model 4 (lineage x density)
# Annotations are pulled from the models, so they update if the data change.

# Helper: format p-values for plotmath labels (keeps trailing zeros, e.g. 0.010)
fmt_p <- function(p) {
  if (p < 0.001) {
    "italic(p) < 0.001"
  } else {
    sprintf('italic(p) == "%s"', formatC(p, format = "f", digits = 3))
  }
}

# Shared look for panels a-c, at printed size
theme_fig2 <- theme_bw() +
  theme(
    panel.grid      = element_blank(),
    axis.text       = element_text(size = fs_text),
    axis.title      = element_text(size = fs_title),
    legend.position = "none",
    panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.4),
    plot.tag        = element_text(face = "bold", size = fs_tag)
  )

# Fixed seed: points land in the same place in every saved copy (sideways jitter only)
fig2_jitter <- position_jitter(width = 0.12, height = 0, seed = 1)


####Figure 2a - Corallite density by lineage####
fig2a = ggplot(mod_data, aes(x = lineage, y = den_avg_cm, fill = lineage)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, width = 0.5, linewidth = 0.4) +
  geom_point(aes(shape = site), position = fig2_jitter, alpha = 0.6, size = 1.8, stroke = 0.4) +
  # Bracket + p-value from Model 2
  geom_signif(
    comparisons = list(c("1", "2")),
    annotations = fmt_p(p_lineage_density),
    parse = TRUE,
    y_position = 23.5,    # height of the bracket; set it just above your highest point (~22)
    tip_length = 0.02,    # length of the downward ticks
    textsize = fs_text * pt,
    size = 0.35,          # bracket line width
    vjust = -0.2,
    inherit.aes = FALSE,
    aes(x = lineage, y = den_avg_cm)
  ) +
  scale_fill_manual(values = lineage_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +   # headroom for the bracket
  labs(
    x = "Lineage",
    y = "Corallite Density",
    fill = "Lineage",
    tag = "a"
  ) +
  theme_fig2

fig2a


####Figure 2b - Corallite density by health state####
# p-value from Model 3 (density effect on disease, accounting for lineage and site)
fig2b = ggplot(mod_data, aes(x = health.state, y = den_avg_cm, fill = health.state)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, color = "black", linewidth = 0.4) +
  geom_point(aes(shape = site), position = fig2_jitter, alpha = 0.6, size = 1.8, stroke = 0.4) +
  geom_signif(
    comparisons = list(c("Healthy", "Diseased")),
    annotations = fmt_p(p_density_disease),
    parse = TRUE,
    y_position = 23,      # height of the bracket; set it just above your highest point
    tip_length = 0.02,    # length of the downward ticks
    textsize = fs_text * pt,
    size = 0.35,          # bracket line width
    vjust = -0.2,
    inherit.aes = FALSE,
    aes(x = health.state, y = den_avg_cm)
  ) +
  scale_fill_manual(values = health_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(
    x = "Health state",
    y = "Corallite Density",
    fill = "Health State",
    shape = "Site",
    tag = "b"
  ) +
  theme_fig2

fig2b


####Figure 2c - Corallite density by health state within each lineage####
# p-values are the within-lineage density effects from the interaction model
# (emtrends in section 2). Whether the effect differs between lineages is
# the interaction term of Model 4.
annot_df = data.frame(
  lineage = factor(levels(mod_data$lineage), levels = levels(mod_data$lineage)),
  start   = "Healthy",
  end     = "Diseased",
  y       = c(23.5, 20.5),         # just above the highest point in each panel
  label   = c(fmt_p(p_density_L1),
              fmt_p(p_density_L2))
)

fig2c = ggplot(mod_data, aes(x = health.state, y = den_avg_cm, fill = health.state)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, color = "black", linewidth = 0.4) +
  geom_point(aes(shape = site), position = fig2_jitter, alpha = 0.6, size = 1.8, stroke = 0.4) +
  geom_signif(
    data = annot_df,
    aes(xmin = start, xmax = end, annotations = label, y_position = y),
    manual = TRUE,
    parse = TRUE,
    tip_length = 0.02,
    textsize = fs_text * pt,
    size = 0.35,          # bracket line width
    vjust = -0.2,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = health_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  facet_wrap2(~ lineage,
              labeller = as_labeller(c("1" = "Lineage 1", "2" = "Lineage 2")),
              strip = strip_themed(
                background_x = elem_list_rect(fill = lineage_cols[1:2]),
                text_x = elem_list_text(color = "white", face = "bold", size = fs_text)
              )) +
  labs(
    x = "Health state",
    y = "Corallite Density",
    fill = "Health State",
    shape = "Site",
    tag = "c"
  ) +
  theme_fig2

fig2c


####Figure 2 legends####
leg_plot = ggplot(mod_data, aes(x = health.state, y = den_avg_cm)) +
  # Lineage key: colored box with a colored point
  geom_boxplot(aes(fill = factor(lineage)), alpha = 0.6, outlier.shape = NA, linewidth = 0.4) +
  geom_point(aes(color = factor(lineage)), shape = 16, size = 1.8, alpha = 0.9) +
  scale_fill_manual("Lineage", values = lineage_cols, guide = guide_legend(order = 1)) +
  scale_color_manual("Lineage", values = lineage_cols, guide = guide_legend(order = 1)) +

  # Health State key: second fill scale
  new_scale_fill() +
  geom_boxplot(aes(fill = health.state), alpha = 0.7, color = "black", linewidth = 0.4) +
  scale_fill_manual("Health State", values = health_cols, guide = guide_legend(order = 2)) +

  # Site key
  geom_point(aes(shape = site), color = "gray30", size = 1.8) +
  scale_shape_discrete("Site", guide = guide_legend(order = 3)) +

  theme_bw() +
  theme(
    legend.box = "vertical",
    legend.box.just = "left",
    legend.title = element_text(size = fs_title),
    legend.text = element_text(size = fs_text),
    legend.key.size = unit(4.5, "mm")
  )

shared_legend = get_plot_component(leg_plot, "guide-box-right")


####Figure 2 - assemble and save####
fig2 = ((fig2a | fig2b) /
        ((fig2c | wrap_elements(full = shared_legend)) + plot_layout(widths = c(2.4, 1)))) +
  plot_layout(heights = c(1, 1.1))
fig2

for (d in tiff_dpi) {
  ggsave(paste0("output/Fig2_", d, "dpi.tiff"), fig2, width = col2_mm, height = 160, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/Fig2.png", fig2, width = col2_mm, height = 160, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")


#4. Supplementary figures and tables####
# None: this folder has no supplementary figures.
