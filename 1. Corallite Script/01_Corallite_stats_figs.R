############################################################################################################################################################
#BZDZ Paper - Script 1 of 4: Host lineage, corallite density and disease (Table 2, Figures 1 and 2)
#Heather Donnelly, 11/30/2026

setwd("~/Documents/Postdoc/Belize/Disease/R/Corallite Script")

#Load in Packages: ####
library(tidyverse)   # ggplot2, dplyr, tidyr, stringr, readr, tibble, forcats
library(ggh4x)       # facet_wrap2(), strip_themed() for Fig 2C
library(ggnewscale)  # new_scale_fill() for Fig 2 legend
library(ggsignif)    # geom_signif() brackets for Fig 2B, 2C
library(sf)          # st_read(), geom_sf() for Fig 1 map
sf_use_s2(FALSE)
library(lme4)        # lmer(), glmer() mixed models for Table 2 / Fig 2
library(car)         # Anova(): Type II Wald chi-square tests
library(emmeans)     # emmeans(), emtrends(): site-adjusted means and slopes
library(cowplot)     # get_plot_component() for the shared Fig 2 legend
# Also needed: DHARMa (loaded in the checks section); ragg (called with ::)

#read in data####
data <- data.frame(read.csv('bz_r.csv', header = T))
##view(data)

####make lineage and health state factors####
data$lineage <- factor(data$lineage)
data$health.state <- factor(data$health_state,
                            levels = c("H", "D"),
                            labels = c("Healthy", "Diseased"))
data$site       <- factor(data$site)
data$health_bin <- as.integer(data$health.state == "Diseased")  # 1 = diseased, 0 = healthy

# Data used for all Table 2 models (complete cases for the variables involved)
mod_data <- data %>%
  drop_na(den_avg_cm, lineage, health.state, site)

####Color palettes####
# Same base colors as Scripts 2-4. Change a base color here and every figure in this script updates.

# ---- base colors
col_L1       <- "#127088"   # Lineage 1 (blue)
col_L2       <- "#C85729"   # Lineage 2 (orange)
col_noL      <- "gray90"    # no lineage call
col_healthy  <- "#8D9A6B"
col_diseased <- "wheat1"

# ---- lineage
lineage_cols <- c("1" = col_L1, "2" = col_L2, "NA" = col_noL)                  # Figs 1, 2

# ---- health state
health_cols    <- c("Healthy" = col_healthy, "Diseased" = col_diseased)        # Fig 2
health_cols_DH <- c(H = col_healthy, D = col_diseased)                         # Fig 1 map (uses H/D codes)

# ---- sites, shallow -> deep
site_greys <- c("#bdbdbd", "#f0f0f0", "#636363", "#969696", "#252525")
site_cols  <- setNames(site_greys, c("CBC House Reef", "CBC Lagoon Reef", "South Reef 30 North",
                                     "CBC 30 South", "South Reef 60 Central"))  # Fig 1 map

# ---- map (Fig 1)
land_col <- "grey70"; coast_col <- "grey45"

no_grid <- theme(panel.grid = element_blank())   # removes background gridlines


#TABLE 2 - Mixed models for lineage, corallite density and disease####
# All models: site as a random intercept; fixed effects tested with
# Type II Wald chi-square tests (car::Anova). Depth is no longer modelled.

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

# Site-adjusted lineage means (+/- 95% CI), used for Results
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
# used for the Fig 2C p-values and Results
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
write.csv(table2, "Table2_mixed_models.csv", row.names = FALSE)

# p-values for the Fig 2 annotations
p_lineage_density <- lcAOV["lineage", "Pr(>Chisq)"]
p_density_disease <- cdAOV["den_avg_cm", "Pr(>Chisq)"]
p_interaction     <- cdintAOV["lineage:den_avg_cm", "Pr(>Chisq)"]
p_density_L1 <- lineage_slopes$p.value[lineage_slopes$lineage == levels(mod_data$lineage)[1]]
p_density_L2 <- lineage_slopes$p.value[lineage_slopes$lineage == levels(mod_data$lineage)[2]]

####Checks and effect sizes for Results 3.2 and Methods 2.3####
# Is site doing anything in the disease models?
isSingular(cdmod); VarCorr(cdmod)   # TRUE; site SD = 8.3e-09
isSingular(cdint); VarCorr(cdint)   # TRUE; site SD = 0

# Effect size, Model 3: odds ratio per 1 corallite cm-2 (+ 95% Wald CI)
exp(fixef(cdmod)["den_avg_cm"])                              # 1.33
exp(confint(cdmod, parm = "den_avg_cm", method = "Wald"))    # 1.07 to 1.66

# Raw medians by health state (for the Figure 2B sentence)
mod_data %>%
  group_by(health.state) %>%
  summarise(median = median(den_avg_cm), n = n())
# Healthy 8.96 (n = 30); Diseased 11.8 (n = 30)

# Residual checks for Methods 2.3 (DHARMa simulated residuals)
# install.packages("DHARMa")   # run once, then leave commented out
library(DHARMa)
set.seed(1)   # DHARMa simulations are random; this makes every check below reproducible

res_lc  <- simulateResiduals(lcmod)
res_cd  <- simulateResiduals(cdmod)
res_int <- simulateResiduals(cdint)

plot(res_lc)    # Model 2: KS, dispersion, outlier n.s.; no within-lineage deviation; Levene n.s.
plot(res_cd)    # Model 3: KS, dispersion, outlier n.s.; residual vs predicted quantile test significant
plot(res_int)   # Model 4: same pattern as Model 3

# Follow-up on the Model 3 quantile flag
plotResiduals(res_cd, form = mod_data$den_avg_cm)   # only upper quantile flagged
plotResiduals(res_cd, form = mod_data$site)         # n.s. within sites; Levene n.s.

# Does a curved (quadratic) density effect fit better?
#   Site variance is zero, so plain glm gives the same answer and avoids singular-fit warnings
cd_lin  <- glm(health_bin ~ lineage + den_avg_cm,                   family = binomial, data = mod_data)
cd_quad <- glm(health_bin ~ lineage + den_avg_cm + I(den_avg_cm^2), family = binomial, data = mod_data)
anova(cd_lin, cd_quad, test = "LRT")   # deviance 0.98, df 1, p = 0.322
AIC(cd_lin, cd_quad)                   # 78.19 vs 79.21 -> keep linear density term

# Do the Fig 2 plots use the same colonies as the models?
# (Figs 2B and 2C plot na.omit(data); models use mod_data)
nrow(mod_data); nrow(na.omit(data))   # should match; if not, plot mod_data instead

#FIGURE 1 - Map of Belize with inset, lineage, and coral health ####
# ---- input files
sample_file <- "bz_r.csv"
coast_file  <- "belize_coast_gshhg_f.geojson"

# ---- sites (decimal degrees; W = negative)
sites <- data.frame(
  label   = c("CBC House Reef", "CBC Lagoon Reef", "South Reef 30 North",
              "CBC 30 South", "South Reef 60 Central"),
  depth_m = c(4, 5.3, 9, 10, 20),
  lat     = c(16.80126, 16.80863, 16.77986667, 16.79971667, 16.77631667),
  lon     = c(-88.0831, -88.08616, -88.07665, -88.07863333, -88.0748)
)
# site point colours: site_cols (palette section at top)

# ---- field station (inset only; not a sampling site, so no lineage bar)
station <- data.frame(
  label = "Smithsonian\nCarrie Bow Cay\nMarine Field Station",   # \n = line breaks
  lat   = 16.8025,
  lon   = -88.08194
)
station_shape    <- 24        # 24 = filled triangle (21 = circle, 22 = square, 23 = diamond)
station_fill     <- "black"
station_pt_size  <- 5
station_lab_dx   <- 0.0011    # label offset from the point (zoom-area lon); + = right
station_lab_dy   <- 0.0005    # label offset from the point (zoom-area lat); + = up
station_lab_hjust <- 0        # 0 = label starts at the offset point, 1 = ends there
station_lab_size <- 3.4

# ---- lineage + health levels (colours are in the palette section at top)
lineage_levels <- c("1", "2", "NA")          # "NA" = colony with no lineage call
health_levels  <- c("D", "H")
health_labels  <- c(D = "Diseased", H = "Healthy")

# Optional: ngsAdmix / ADMIXTURE ancestry proportions instead of hard lineage calls.
# Rows must be in the SAME ORDER as the rows of sample_file.
q_file     <- NULL                # e.g. "belize_noclone_k2.qopt"
q_lineages <- c("2", "1")         # which lineage each Q column is (check: order is arbitrary)

# ---- cays in the inset (saved OpenStreetMap outlines; no internet needed)
cays_file <- "belize_cays_osm.geojson"

# ---- map extents
main_x <- c(-88.56, -87.27); main_y <- c(16.31, 17.48)     # whole figure frame
zoom_x <- c(-88.094, -88.068); zoom_y <- c(16.766, 16.818) # area shown in the inset
ins_x  <- c(-87.90, -87.35)                                # where the inset sits on the map
ins_y  <- 16.90 + c(-0.5, 0.5) * diff(ins_x) * diff(zoom_y) / diff(zoom_x)  # keeps aspect

# ---- bar layout inside the inset (lon/lat of the zoom area)
#   bx, by    centre of the site's lineage bar
#   name_pos  site name "above" or "below" the bar (put it on the side away from the point)
#   leader    draw a line from the site's point to its bar?
inset_blocks <- data.frame(
  label    = c("CBC Lagoon Reef", "CBC House Reef", "CBC 30 South",
               "South Reef 30 North", "South Reef 60 Central"),
  bx       = c(-88.0742, -88.0880, -88.0740, -88.0855, -88.0785),
  by       = c( 16.8081,  16.7950,  16.7920,  16.7810,  16.7715),
  name_pos = c("above",  "below",  "below",  "above",  "below"),
  leader   = c(TRUE,      TRUE,     TRUE,     TRUE,     TRUE)
)
key_x <- -88.0925; key_y <- 16.7745   # top-left square of the key (zoom-area lon/lat)
colony_w    <- 0.0110 / 18   # width of ONE colony's column -> bar length scales with n
inset_bar_h <- 0.005         # lineage bar height
health_h    <- 0.0007        # health strip height
health_gap  <- 0.00025       # gap between lineage bar and health strip
name_gap    <- 0.0013        # bar edge -> centre of the site name
label_size  <- 4.2           # site name text size
colony_lwd  <- 0.7           # outline around each colony's column
frame_lwd   <- 0.7           # outline around each whole bar / strip


sites$label <- factor(sites$label, levels = sites$label[order(sites$depth_m)])
land <- st_read(coast_file, quiet = TRUE)

# ---- colonies
samp <- read.csv(sample_file, colClasses = c(lineage = "character"))
samp$site <- trimws(samp$site)
bad <- setdiff(unique(samp$site), levels(sites$label))
if (length(bad)) stop("site names in ", sample_file, " not in `sites`: ", paste(bad, collapse = ", "))
samp$health_state <- toupper(trimws(samp$health_state))

if (is.null(q_file)) {
  samp$lineage[is.na(samp$lineage) | samp$lineage == ""] <- "NA"
  adm <- expand.grid(sample = samp$sample, lineage = lineage_levels, stringsAsFactors = FALSE)
  adm$prop <- as.numeric(samp$lineage[match(adm$sample, samp$sample)] == adm$lineage)
} else {
  q <- read.table(q_file)
  if (nrow(q) != nrow(samp)) stop("Q matrix rows (", nrow(q), ") != samples (", nrow(samp), ")")
  colnames(q) <- q_lineages
  q$sample <- samp$sample
  adm <- reshape(q, direction = "long", varying = q_lineages, v.names = "prop",
                 timevar = "lineage", times = q_lineages, idvar = "sample")
}

# column order within each site: dominant lineage, then diseased before healthy
dom <- do.call(rbind, lapply(split(adm, adm$sample), function(d) {
  i <- which.max(d$prop)
  data.frame(sample = d$sample[1], dom = d$lineage[i], dom_p = d$prop[i])
}))
dom$site   <- samp$site[match(dom$sample, samp$sample)]
dom$health <- samp$health_state[match(dom$sample, samp$sample)]
dom <- dom[order(match(dom$site, levels(sites$label)), match(dom$dom, lineage_levels),
                 match(dom$health, health_levels), -dom$dom_p), ]

inset_blocks$w <- as.numeric(table(factor(dom$site, levels = inset_blocks$label))) * colony_w

# ---- cays for the inset
inset_land <- st_read(cays_file, quiet = TRUE)

# ---- inset geometry
# The inset is drawn on the main map itself: everything in the zoom box is rescaled
# linearly into the inset box, so box, contents and connector lines line up exactly.
sx <- diff(ins_x) / diff(zoom_x); sy <- diff(ins_y) / diff(zoom_y)
to_ins_x <- function(x) ins_x[1] + (x - zoom_x[1]) * sx
to_ins_y <- function(y) ins_y[1] + (y - zoom_y[1]) * sy

ins_sites <- transform(sites, x = to_ins_x(lon), y = to_ins_y(lat))
ins_station <- transform(station, x = to_ins_x(lon), y = to_ins_y(lat),
                         lx = to_ins_x(lon + station_lab_dx),
                         ly = to_ins_y(lat + station_lab_dy))

# site names + leader lines
top_extra <- health_gap + health_h
b <- merge(inset_blocks, sites[, c("label", "lon", "lat")], by = "label")
ny <- ifelse(b$name_pos == "above", b$by + inset_bar_h / 2 + top_extra + name_gap,
             b$by - inset_bar_h / 2 - name_gap)
ins_lab <- data.frame(label = b$label, x = to_ins_x(b$bx), y = to_ins_y(ny))
ex <- pmin(pmax(b$lon, b$bx - b$w / 2), b$bx + b$w / 2)
ey <- pmin(pmax(b$lat, b$by - inset_bar_h / 2), b$by + inset_bar_h / 2 + top_extra)
leaders <- data.frame(x = to_ins_x(b$lon), y = to_ins_y(b$lat),
                      xend = to_ins_x(ex), yend = to_ins_y(ey))[b$leader, ]

# cays moved into the inset box
if (!is.null(inset_land)) {
  zoom_box <- st_as_sfc(st_bbox(c(xmin = zoom_x[1], xmax = zoom_x[2],
                                  ymin = zoom_y[1], ymax = zoom_y[2]), crs = 4326))
  g <- st_geometry(st_intersection(st_geometry(st_transform(inset_land, 4326)), zoom_box))
  st_crs(g) <- NA
  g <- (g - c(zoom_x[1], zoom_y[1])) * diag(c(sx, sy)) + c(ins_x[1], ins_y[1])
  inset_land_moved <- st_sf(geometry = st_set_crs(g, 4326))
}

# lineage bars: one rectangle per colony x lineage, stacked L1 (bottom) upward
col_x0 <- function(d) {
  blk <- inset_blocks[inset_blocks$label == d$site[1], ]
  blk$bx - blk$w / 2 + (seq_len(nrow(d)) - 1) * colony_w
}
lin_rects <- do.call(rbind, lapply(split(dom, dom$site), function(d) {
  blk <- inset_blocks[inset_blocks$label == d$site[1], ]
  x0 <- col_x0(d)
  do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
    a <- adm[adm$sample == d$sample[i], ]
    a <- a[match(lineage_levels, a$lineage), ]
    a$lineage <- lineage_levels; a$prop[is.na(a$prop)] <- 0
    top <- cumsum(a$prop); bot <- top - a$prop
    data.frame(xmin = x0[i], xmax = x0[i] + colony_w,
               ymin = blk$by - inset_bar_h / 2 + bot * inset_bar_h,
               ymax = blk$by - inset_bar_h / 2 + top * inset_bar_h,
               fill = unname(lineage_cols[a$lineage]))
  }))
}))
lin_rects <- lin_rects[lin_rects$ymax > lin_rects$ymin, ]

# per-colony cells (outlines of lineage columns + health strip)
cells <- do.call(rbind, lapply(split(dom, dom$site), function(d) {
  blk <- inset_blocks[inset_blocks$label == d$site[1], ]
  x0 <- col_x0(d)
  data.frame(xmin = x0, xmax = x0 + colony_w,
             bar_ymin = blk$by - inset_bar_h / 2, bar_ymax = blk$by + inset_bar_h / 2,
             h_ymin = blk$by + inset_bar_h / 2 + health_gap,
             h_ymax = blk$by + inset_bar_h / 2 + health_gap + health_h,
             fill = unname(health_cols_DH[d$health]))
}))
frames <- transform(inset_blocks, xmin = bx - w / 2, xmax = bx + w / 2,
                    ymin = by - inset_bar_h / 2, ymax = by + inset_bar_h / 2,
                    h_ymin = by + inset_bar_h / 2 + health_gap,
                    h_ymax = by + inset_bar_h / 2 + health_gap + health_h)

# key (lineages present, then health)
key_lin <- intersect(lineage_levels, unique(adm$lineage[adm$prop > 0]))
key <- data.frame(fill  = c(lineage_cols[key_lin], health_cols_DH[health_levels]),
                  label = c(ifelse(key_lin == "NA", "No call", paste0("L", key_lin)),
                            health_labels[health_levels]), x = key_x)
key$y <- key_y - (seq_len(nrow(key)) - 1) * 0.0021
ksz <- 0.0008

# ---- scale bar, north arrow, axis labels
bar_lat <- 16.335; bar_x0 <- -88.535; bar_h <- 0.012
km_per_deg <- 111.32 * cos(bar_lat * pi / 180)
seg_km <- c(0, 6, 12, 18, 24, 30)
sbar <- data.frame(x = bar_x0 + head(seg_km, -1) / km_per_deg,
                   xend = bar_x0 + tail(seg_km, -1) / km_per_deg,
                   fill = rep(c("black", "white"), length.out = 5))

arrow_x <- -88.505; arrow_y <- 16.37
north_l <- data.frame(x = arrow_x + c(0, -0.022, 0), y = arrow_y + c(0.15, 0, 0.045))
north_r <- data.frame(x = arrow_x + c(0,  0.022, 0), y = arrow_y + c(0.15, 0, 0.045))

dm_lab <- function(hemi) function(x) {           # labels like 88 deg 30' W
  x <- abs(x); d <- floor(x + 1e-9); m <- round((x - d) * 60)
  ifelse(m == 0, sprintf("%d°%s", d, hemi), sprintf("%d°%d'%s", d, m, hemi))
}

# ---- plot
fig1 <- ggplot() +
  # main map
  geom_sf(data = land, fill = land_col, colour = coast_col, linewidth = 0.35) +
  annotate("text", x = -88.40, y = 16.98, label = "Belize", fontface = "bold", size = 6.5) +
  annotate("rect", xmin = zoom_x[1], xmax = zoom_x[2], ymin = zoom_y[1], ymax = zoom_y[2],
           fill = NA, colour = "black", linewidth = 0.5) +
  annotate("segment", x = zoom_x[2], xend = ins_x[1], y = zoom_y[2], yend = ins_y[2], linewidth = 0.5) +
  annotate("segment", x = zoom_x[2], xend = ins_x[1], y = zoom_y[1], yend = ins_y[1], linewidth = 0.5) +
  # inset background + cays
  annotate("rect", xmin = ins_x[1], xmax = ins_x[2], ymin = ins_y[1], ymax = ins_y[2],
           fill = "white", colour = "black", linewidth = 0.8) +
  { if (!is.null(inset_land))
    geom_sf(data = inset_land_moved, fill = land_col, colour = coast_col, linewidth = 0.4) } +
  # leaders, site points, site names
  { if (nrow(leaders) > 0)
    geom_segment(data = leaders, aes(x, y, xend = xend, yend = yend), linewidth = 0.4) } +
  geom_point(data = ins_sites, aes(x, y, fill = label),
             shape = 21, size = 6, stroke = 0.8, colour = "black") +
  scale_fill_manual(values = site_cols, guide = "none") +
  geom_text(data = ins_lab, aes(x, y, label = label), fontface = "bold", size = label_size) +
  # field station
  geom_point(data = ins_station, aes(x, y), shape = station_shape, fill = station_fill,
             size = station_pt_size, stroke = 0.8, colour = "black") +
  geom_text(data = ins_station, aes(lx, ly, label = label), hjust = station_lab_hjust,
            lineheight = 0.9, fontface = "bold", size = station_lab_size) +
  # lineage bars
  annotate("rect", xmin = to_ins_x(lin_rects$xmin), xmax = to_ins_x(lin_rects$xmax),
           ymin = to_ins_y(lin_rects$ymin), ymax = to_ins_y(lin_rects$ymax),
           fill = lin_rects$fill, colour = lin_rects$fill, linewidth = 0.1) +
  annotate("rect", xmin = to_ins_x(cells$xmin), xmax = to_ins_x(cells$xmax),
           ymin = to_ins_y(cells$bar_ymin), ymax = to_ins_y(cells$bar_ymax),
           fill = NA, colour = "black", linewidth = colony_lwd) +
  annotate("rect", xmin = to_ins_x(frames$xmin), xmax = to_ins_x(frames$xmax),
           ymin = to_ins_y(frames$ymin), ymax = to_ins_y(frames$ymax),
           fill = NA, colour = "black", linewidth = frame_lwd) +
  # health strips
  annotate("rect", xmin = to_ins_x(cells$xmin), xmax = to_ins_x(cells$xmax),
           ymin = to_ins_y(cells$h_ymin), ymax = to_ins_y(cells$h_ymax),
           fill = cells$fill, colour = "black", linewidth = colony_lwd) +
  annotate("rect", xmin = to_ins_x(frames$xmin), xmax = to_ins_x(frames$xmax),
           ymin = to_ins_y(frames$h_ymin), ymax = to_ins_y(frames$h_ymax),
           fill = NA, colour = "black", linewidth = frame_lwd) +
  # key
  annotate("rect", xmin = to_ins_x(key$x - ksz * 1.04), xmax = to_ins_x(key$x + ksz * 1.04),
           ymin = to_ins_y(key$y - ksz), ymax = to_ins_y(key$y + ksz),
           fill = key$fill, colour = "black", linewidth = 0.3) +
  annotate("text", x = to_ins_x(key$x + 0.0016), y = to_ins_y(key$y),
           label = key$label, hjust = 0, size = 4.4) +
  # scale bar + north arrow
  annotate("rect", xmin = sbar$x, xmax = sbar$xend, ymin = bar_lat - bar_h, ymax = bar_lat + bar_h,
           fill = sbar$fill, colour = "black", linewidth = 0.4) +
  annotate("text", x = max(sbar$xend) + 0.012, y = bar_lat, label = "30 km", hjust = 0, size = 5) +
  geom_polygon(data = north_l, aes(x, y), fill = "black", colour = "black", linewidth = 0.4) +
  geom_polygon(data = north_r, aes(x, y), fill = "white", colour = "black", linewidth = 0.4) +
  annotate("text", x = arrow_x, y = arrow_y + 0.19, label = "N", size = 6) +
  # frame
  coord_sf(xlim = main_x, ylim = main_y, expand = FALSE, crs = 4326, default_crs = 4326) +
  scale_x_continuous(breaks = seq(-88.5, -87.3, by = 1/6), labels = dm_lab("W")) +
  scale_y_continuous(breaks = seq(16 + 20/60, 17 + 20/60, by = 1/6), labels = dm_lab("N")) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 15) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.9),
        axis.text = element_text(colour = "black", size = 14),
        panel.background = element_rect(fill = "white"))

fig1

ggsave("belize_fig1a.png", fig1, width = 10, height = 8.7, dpi = 1200)


#FIGURE 2 - Corallite density by lineage and health state####
# p-values come from the Table 2 mixed models (run the TABLE 2 section first):
#   2A = Model 2 (lineage -> density)
#   2B = Model 3 (density -> disease, accounting for lineage)
#   2C = within-lineage density slopes from Model 4 (lineage x density)
# Annotations are pulled from the models, so they update if the data change.

# Helper: format p-values for plotmath labels (keeps trailing zeros, e.g. 0.010)
fmt_p <- function(p) {
  if (p < 0.001) {
    "italic(p) < 0.001"
  } else {
    sprintf('italic(p) == "%s"', formatC(p, format = "f", digits = 3))
  }
}

# Helper: standardize emmeans confidence-limit column names
tidy_emm <- function(emm_df) {
  names(emm_df)[grepl("LCL", names(emm_df))] <- "lower"
  names(emm_df)[grepl("UCL", names(emm_df))] <- "upper"
  emm_df
}


####Figure 2A, Corallite Density by Lineage####
#Step 1: identify outliers (kept for reference; no longer used in the plot)
outliers_cm <- na.omit(data) %>%
  group_by(lineage) %>%
  mutate(
    Q1 = quantile(den_avg_cm, 0.25, na.rm = TRUE),
    Q3 = quantile(den_avg_cm, 0.75, na.rm = TRUE),
    IQR = Q3 - Q1,
    lower = Q1 - 1.5 * IQR,
    upper = Q3 + 1.5 * IQR,
    outlier = den_avg_cm < lower | den_avg_cm > upper
  ) %>%
  ungroup()

#Step 2: plot
fig2A = ggplot(outliers_cm, aes(x = lineage, y = den_avg_cm, fill = lineage)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, width = 0.5) +
  # Points shaped by site, same style as Figs 2B and 2C
  # (the outlier column from Step 1 is no longer used for plotting)
  geom_jitter(aes(shape = site), width = 0.12, alpha = 0.6, size = 2.3) +
  # Bracket + p-value from Model 2 (same style as Fig 2B)
  geom_signif(
    comparisons = list(c("1", "2")),
    annotations = fmt_p(p_lineage_density),
    parse = TRUE,
    y_position = 23.5,    # height of the bracket; set it just above your highest point (~22)
    tip_length = 0.02,    # length of the downward ticks
    textsize = 4,
    vjust = -0.2,
    inherit.aes = FALSE,
    aes(x = lineage, y = den_avg_cm)
  ) +
  scale_fill_manual(values = lineage_cols) +
  scale_color_manual(values = lineage_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +   # headroom for the bracket
  labs(
    x = "Lineage",
    y = "Corallite Density",
    fill = "Lineage",
    color = "Lineage"
  ) +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.text = element_text(size = 11),
    legend.title = element_text(size = 12),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  )

fig2A
ggsave("fig2A.png", fig2A, width = 65, height = 85, units = "mm",
       dpi = 1200, device = ragg::agg_png, bg = "white")


####Figure 2B - Corallite density (cm) by disease state####
# p-value from Model 3 (density effect on disease, accounting for lineage and site)
Fig2B = ggplot(na.omit(data), aes(x = health.state, y = den_avg_cm, fill = health.state)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, color = "black") +
  geom_jitter(aes(shape = site), width = 0.12, alpha = 0.6, size = 2.3) +
  geom_signif(
    comparisons = list(c("Healthy", "Diseased")),
    annotations = fmt_p(p_density_disease),
    parse = TRUE,
    y_position = 23,      # height of the bracket; set it just above your highest point
    tip_length = 0.02,    # length of the downward ticks
    textsize = 4,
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
    shape = "Site"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, linewidth = .5)
  )

Fig2B
ggsave("fig2B.png", Fig2B, width = 65, height = 85, units = "mm",
       dpi = 1200, device = ragg::agg_png, bg = "white")


####Figure 2C - Corallite density by disease state within each lineage####
# p-values are the within-lineage density effects from the interaction model
# (emtrends above). Whether the effect differs between lineages is
# p_interaction, which goes in the caption.
annot_df = data.frame(
  lineage = factor(levels(mod_data$lineage), levels = levels(mod_data$lineage)),
  start   = "Healthy",
  end     = "Diseased",
  y       = c(23.5, 20.5),         # just above the highest point in each panel
  label   = c(fmt_p(p_density_L1),
              fmt_p(p_density_L2))
)

fig2C = ggplot(na.omit(data), aes(x = health.state, y = den_avg_cm, fill = health.state)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, color = "black") +
  geom_jitter(aes(shape = site), width = 0.12, alpha = 0.6, size = 2.3) +
  geom_signif(
    data = annot_df,
    aes(xmin = start, xmax = end, annotations = label, y_position = y),
    manual = TRUE,
    parse = TRUE,
    tip_length = 0.02,
    textsize = 4,
    vjust = -0.2,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = health_cols) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  facet_wrap2(~ lineage,
              strip = strip_themed(
                background_x = elem_list_rect(fill = lineage_cols),
                text_x = elem_list_text(color = "white", face = "bold", size = 12)
              )) +
  labs(
    x = "Health state",
    y = "Corallite Density",
    fill = "Health State",
    shape = "Site"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, linewidth = .5)
  )

fig2C
ggsave("fig2C.png", fig2C, width = 95, height = 85, units = "mm",
       dpi = 600, device = ragg::agg_png, bg = "white")


####Figure 2 legends####
leg_plot = ggplot(na.omit(data), aes(x = health.state, y = den_avg_cm)) +
  # Lineage key: colored box with a colored point
  geom_boxplot(aes(fill = factor(lineage)), alpha = 0.6, outlier.shape = NA) +
  geom_point(aes(color = factor(lineage)), shape = 16, size = 2.3, alpha = 0.9) +
  scale_fill_manual("Lineage", values = lineage_cols, guide = guide_legend(order = 1)) +
  scale_color_manual("Lineage", values = lineage_cols, guide = guide_legend(order = 1)) +

  # Health State key: second fill scale
  new_scale_fill() +
  geom_boxplot(aes(fill = health.state), alpha = 0.7, color = "black") +
  scale_fill_manual("Health State", values = health_cols, guide = guide_legend(order = 2)) +

  # Site key
  geom_point(aes(shape = site), color = "gray30", size = 2.3) +
  scale_shape_discrete("Site", guide = guide_legend(order = 3)) +

  theme_bw() +
  theme(
    legend.box = "vertical",
    legend.box.just = "left",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11)
  )

shared_legend = get_plot_component(leg_plot, "guide-box-right")

leg_h = grid::convertHeight(sum(shared_legend$heights), "mm", valueOnly = TRUE)
leg_w = grid::convertWidth(sum(shared_legend$widths), "mm", valueOnly = TRUE)

ggsave("fig2legend.png", cowplot::ggdraw(shared_legend),
       width = leg_w + 4, height = leg_h + 4, units = "mm",
       dpi = 1200, device = ragg::agg_png, bg = "white")


####Values for the caption and Results####
ldAOV       # Model 1: Wald chi-square and p for lineage (Results 3.1)
lcAOV       # Model 2: Wald chi-square and p for lineage (Fig. 2A)
lc_emm      # Model 2: site-adjusted lineage means and 95% CI (Results 3.2)
cdAOV       # Model 3: Wald chi-square and p for density (Fig. 2B)
cdintAOV    # Model 4: does the density effect differ by lineage? (Fig. 2C caption)
lineage_slopes  # Density effect on disease within each lineage (Fig. 2C p-values)
table2      # Table 2



