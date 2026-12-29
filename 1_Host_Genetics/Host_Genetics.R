####################################################################################################
# Donnelly & Schipfer et al. - Corallite density is associated with disease across lineages of a
# stress-tolerant coral (Siderastrea siderea, Carrie Bow Cay, Belize)
#
# Script 1: Host genetics (cryptic lineages of the coral host)
# James Schipfer, Ally Swank, and Heather Donnelly
#
# Makes:
#   Figure 1a      Site map with lineage and health state of every colony
#   Supp Figure 1a 2bRAD dendrogram, all samples and technical replicates (used to look for clones)
#   Supp Figure 1b 2bRAD dendrogram, technical replicates removed (lineage calls)
#   Supp Figure 1c Whole-genome dendrogram (lineage calls)
# Input (data/):
#   bz_r.csv                              colony metadata, lineage and corallite density
#   belize_coast_gshhg_f.geojson          mainland coastline (GSHHG)
#   belize_cays_osm.geojson               cays around Carrie Bow Cay (OpenStreetMap)
#   bams, BZDZ_ANGSD_Metadata_No74.csv, myresult2.ibsMat                      2bRAD, all samples
#   bams.final, BZDZ_ANGSD_noclones_Metadata.csv, myresult2.noclones.ibsMat   2bRAD, no replicates
#   wgbams, BZ_metadata.csv, wgmyresult.ibsMat                                whole genomes
#   README.md explains how the BAM lists and .ibsMat files were made from the raw reads.
# Output (output/):
#   Fig1a, SuppFig1a_DRAFT, SuppFig1b_DRAFT, SuppFig1c (.tiff and .png)
#
# Sections (the same in every script):
#   0. Setup    1. Load data    2. Statistics    3. Main figures    4. Supplementary figures and tables
#
# Run each script from the top in a fresh R session (Session > Restart R). R v4.4.0.
####################################################################################################

#0. Setup####
setwd("~/Documents/Postdoc/Belize/Disease/R/BelizeDisease/1_Host_Genetics")   # change to this folder on your computer
dir.create("output", showWarnings = FALSE)

####Packages####
library(tidyverse)   # ggplot2, dplyr, tidyr, stringr, readr, tibble, forcats
library(sf)          # st_read(), geom_sf() for the Fig 1a map
sf_use_s2(FALSE)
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
health_cols_DH <- c(H = col_healthy, D = col_diseased)   # the Fig 1a map uses the H/D codes
land_col  <- "grey70"
coast_col <- "grey45"


#1. Load data####

####Colonies####
samp <- read.csv("data/bz_r.csv", colClasses = c(lineage = "character"))
samp$site         <- trimws(samp$site)
samp$health_state <- toupper(trimws(samp$health_state))
stopifnot(nrow(samp) == 60, all(samp$lineage %in% c("1", "2")), all(samp$site %in% site_order))

####IBS matrices from ANGSD####
# Reads a BAM list, its metadata and its IBS matrix, and puts the metadata in the order of the matrix.
read_ibs <- function(bam_list, metadata, ibs_matrix) {
  bams <- basename(read.table(bam_list, header = FALSE)$V1)
  info <- read.csv(metadata, na.strings = c("", " ", "NA"))
  names(info) <- tolower(names(info))
  info <- info[match(bams, info$bam), ]
  info$bam <- bams
  ma <- as.matrix(read.table(ibs_matrix))
  stopifnot(nrow(ma) == length(bams), ncol(ma) == length(bams))
  dimnames(ma) <- list(bams, bams)
  list(ma = ma, info = info)
}

rad_all   <- read_ibs("data/bams", "data/BZDZ_ANGSD_Metadata_No74.csv", "data/myresult2.ibsMat")
rad_final <- read_ibs("data/bams.final", "data/BZDZ_ANGSD_noclones_Metadata.csv", "data/myresult2.noclones.ibsMat")
wgs       <- read_ibs("data/wgbams", "data/BZ_metadata.csv", "data/wgmyresult.ibsMat")
wgs$info$region <- ifelse(wgs$info$site %in% c("CI", "HP", "SP"), "Panama", "Belize")

# 2bRAD, all samples: technical replicates have no metadata row, so they are named from the BAM file
is_rep <- is.na(rad_all$info$sampleid)
rad_all$info$sampleid[is_rep] <- sub("_.*", "", rad_all$info$bam[is_rep])
rad_all$info$region[is_rep]   <- "Technical replicate"
table(rad_all$info$region)


#2. Statistics####
# IBS distances are clustered with average linkage (UPGMA).
# The test of lineage against disease (Table 2, Model 1) is in 3_Corallite with the other Table 2 models.

####2a. Clone check (2bRAD, all samples)####
# Low-coverage samples that share no sites with another sample have no distance to it and can't be clustered
no_dist <- rowSums(is.na(rad_all$ma)) > 0
rad_all$info$sampleid[no_dist]
rad_all$ma   <- rad_all$ma[!no_dist, !no_dist]
rad_all$info <- rad_all$info[!no_dist, ]

hc_all <- hclust(as.dist(rad_all$ma), "average")

# Groups of samples joined below the clone cutoff (0.15, set from the technical replicates)
clone_cutoff <- 0.15
grp <- cutree(hc_all, h = clone_cutoff)
split(rad_all$info$sampleid, grp)[table(grp) > 1]

####2b. Lineage calls####
hc_final <- hclust(as.dist(rad_final$ma), "average")
hc_wgs   <- hclust(as.dist(wgs$ma), "average")
stopifnot(!anyNA(rad_final$ma), !anyNA(wgs$ma))

# Do the clusters below each cutoff match the assigned lineages?
rad_cutoff <- 0.28
wgs_cutoff <- 0.27
table(cluster = cutree(hc_final, h = rad_cutoff), lineage = rad_final$info$lineage)
table(cluster = cutree(hc_wgs,   h = wgs_cutoff), lineage = wgs$info$lineage)

# Colonies per lineage and health state (Results 3.1)
table(samp$lineage)
table(samp$lineage, samp$health_state)


#3. Main figures####

####Figure 1a - Site map with lineage and health state####
# The tissue photos in Fig 1b are added outside R.

# ---- sites (decimal degrees; W = negative)
sites <- data.frame(
  label   = c("CBC House Reef", "CBC Lagoon Reef", "South Reef 30 North",
              "CBC 30 South", "South Reef 60 Central"),
  depth_m = c(4, 5.3, 9, 10, 14.6),   # only used to order the sites, shallow to deep
  lat     = c(16.80126, 16.80863, 16.77986667, 16.79971667, 16.77631667),
  lon     = c(-88.0831, -88.08616, -88.07665, -88.07863333, -88.0748)
)

# ---- field station (inset only; not a sampling site, so no lineage bar)
station <- data.frame(
  label = "Smithsonian\nCarrie Bow Cay\nMarine Field Station",   # \n = line breaks
  lat   = 16.8025,
  lon   = -88.08194
)
station_shape    <- 24        # 24 = filled triangle (21 = circle, 22 = square, 23 = diamond)
station_fill     <- "black"
station_pt_size  <- 3.4
station_lab_dx   <- 0.0011    # label offset from the point (zoom-area lon); + = right
station_lab_dy   <- 0.0005    # label offset from the point (zoom-area lat); + = up
station_lab_hjust <- 0        # 0 = label starts at the offset point, 1 = ends there
station_lab_size <- fs_text * pt

# ---- lineage + health levels (colours are in the palette section at top)
lineage_levels <- c("1", "2")
health_levels  <- c("D", "H")
health_labels  <- c(D = "Diseased", H = "Healthy")

# ---- cays in the inset (saved OpenStreetMap outlines; no internet needed)
cays_file <- "data/belize_cays_osm.geojson"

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
label_size  <- fs_text * pt  # site name text size
colony_lwd  <- 0.35          # outline around each colony's column
frame_lwd   <- 0.45          # outline around each whole bar / strip


sites$label <- factor(sites$label, levels = sites$label[order(sites$depth_m)])
land <- st_read("data/belize_coast_gshhg_f.geojson", quiet = TRUE)

# ---- lineage of each colony (one full-height bar per colony)
adm <- expand.grid(sample = samp$sample, lineage = lineage_levels, stringsAsFactors = FALSE)
adm$prop <- as.numeric(samp$lineage[match(adm$sample, samp$sample)] == adm$lineage)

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
                  label = c(paste0("L", key_lin),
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
fig1a <- ggplot() +
  # main map
  geom_sf(data = land, fill = land_col, colour = coast_col, linewidth = 0.25) +
  annotate("text", x = -88.40, y = 16.98, label = "Belize", fontface = "bold", size = 12 * pt) +
  annotate("rect", xmin = zoom_x[1], xmax = zoom_x[2], ymin = zoom_y[1], ymax = zoom_y[2],
           fill = NA, colour = "black", linewidth = 0.35) +
  annotate("segment", x = zoom_x[2], xend = ins_x[1], y = zoom_y[2], yend = ins_y[2], linewidth = 0.35) +
  annotate("segment", x = zoom_x[2], xend = ins_x[1], y = zoom_y[1], yend = ins_y[1], linewidth = 0.35) +
  # inset background + cays
  annotate("rect", xmin = ins_x[1], xmax = ins_x[2], ymin = ins_y[1], ymax = ins_y[2],
           fill = "white", colour = "black", linewidth = 0.55) +
  { if (!is.null(inset_land))
    geom_sf(data = inset_land_moved, fill = land_col, colour = coast_col, linewidth = 0.25) } +
  # leaders, site points, site names
  { if (nrow(leaders) > 0)
    geom_segment(data = leaders, aes(x, y, xend = xend, yend = yend), linewidth = 0.3) } +
  geom_point(data = ins_sites, aes(x, y, fill = label),
             shape = 21, size = 4, stroke = 0.55, colour = "black") +
  scale_fill_manual(values = site_cols, guide = "none") +
  geom_text(data = ins_lab, aes(x, y, label = label), fontface = "bold", size = label_size) +
  # field station
  geom_point(data = ins_station, aes(x, y), shape = station_shape, fill = station_fill,
             size = station_pt_size, stroke = 0.55, colour = "black") +
  geom_text(data = ins_station, aes(lx, ly, label = label), hjust = station_lab_hjust,
            lineheight = 0.9, fontface = "bold", size = station_lab_size) +
  # lineage bars
  annotate("rect", xmin = to_ins_x(lin_rects$xmin), xmax = to_ins_x(lin_rects$xmax),
           ymin = to_ins_y(lin_rects$ymin), ymax = to_ins_y(lin_rects$ymax),
           fill = lin_rects$fill, colour = NA) +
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
           fill = key$fill, colour = "black", linewidth = 0.25) +
  annotate("text", x = to_ins_x(key$x + 0.0016), y = to_ins_y(key$y),
           label = key$label, hjust = 0, size = fs_text * pt) +
  # scale bar + north arrow
  annotate("rect", xmin = sbar$x, xmax = sbar$xend, ymin = bar_lat - bar_h, ymax = bar_lat + bar_h,
           fill = sbar$fill, colour = "black", linewidth = 0.3) +
  annotate("text", x = max(sbar$xend) + 0.012, y = bar_lat, label = "30 km", hjust = 0, size = fs_text * pt) +
  geom_polygon(data = north_l, aes(x, y), fill = "black", colour = "black", linewidth = 0.3) +
  geom_polygon(data = north_r, aes(x, y), fill = "white", colour = "black", linewidth = 0.3) +
  annotate("text", x = arrow_x, y = arrow_y + 0.19, label = "N", size = fs_title * pt) +
  # frame
  coord_sf(xlim = main_x, ylim = main_y, expand = FALSE, crs = 4326, default_crs = 4326) +
  scale_x_continuous(breaks = seq(-88.5, -87.3, by = 1/6), labels = dm_lab("W")) +
  scale_y_continuous(breaks = seq(16 + 20/60, 17 + 20/60, by = 1/6), labels = dm_lab("N")) +
  labs(x = NULL, y = NULL, tag = "a") +
  theme_bw(base_size = fs_text) +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", linewidth = 0.5),
        axis.text = element_text(colour = "black", size = fs_text),
        plot.tag = element_text(face = "bold", size = fs_tag),
        plot.margin = margin(1, 3, 1, 1, "mm"),
        panel.background = element_rect(fill = "white"))

fig1a

for (d in tiff_dpi) {
  ggsave(paste0("output/Fig1a_", d, "dpi.tiff"), fig1a, width = col2_mm, height = 150, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/Fig1a.png", fig1a, width = col2_mm, height = 150, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")


#4. Supplementary figures and tables####

####Supp Figure 1 - Host lineage dendrograms####
# Draws one dendrogram at printed size.
#   hc      = hclust object; info = data frame in the same order as hc$labels, with columns
#             tip (label), lineage (1/2/3) and region ("Belize"/"Panama")
#   cutoff  = height of the red dashed line; tag = panel letter
#   boxes   = TRUE draws a box around each lineage
#   stagger = TRUE alternates tip labels between two rows, so 8 pt labels fit on big trees
# Tip labels: Belize = black, Panama = pink, technical replicates = blue.
plot_ibs_tree <- function(hc, info, cutoff, tag, y_breaks, stagger = FALSE, tree_floor, label_h,
                          boxes = TRUE) {
  n   <- length(hc$order)
  pos <- order(hc$order)                      # x position of each sample
  # leave a small gap between lineages so the boxes don't touch the labels
  lin_ord <- info$lineage[hc$order]
  if (boxes) pos <- pos + 1.2 * cumsum(c(0, lin_ord[-1] != lin_ord[-n]))[pos]
  # x position and height of every merge, and the lines that draw it
  mx <- numeric(n - 1)
  seg <- vector("list", n - 1)
  for (i in seq_len(n - 1)) {
    kid <- hc$merge[i, ]
    kx  <- ifelse(kid < 0, pos[abs(kid)], mx[abs(kid)])
    ky  <- ifelse(kid < 0, tree_floor, hc$height[abs(kid)])
    mx[i] <- mean(kx)
    seg[[i]] <- data.frame(x = c(kx, kx[1]), xend = c(kx, kx[2]),
                           y = c(ky, hc$height[i]), yend = hc$height[i])
  }
  seg <- do.call(rbind, seg)

  tips <- info
  tips$x   <- pos
  tips$row <- if (stagger) (order(hc$order) + 1) %% 2 else 0   # 0 = upper row, 1 = lower row
  gap      <- label_h * 0.06
  tips$y   <- tree_floor - gap - tips$row * label_h
  lower    <- tips[tips$row == 1, ]                          # thin lines down to the lower row

  lin_boxes <- if (boxes) do.call(rbind, lapply(split(tips, tips$lineage), function(d) {
    stopifnot(isTRUE(all.equal(diff(range(d$x)), nrow(d) - 1)))   # each lineage must sit together
    data.frame(lineage = d$lineage[1], xmin = min(d$x) - 0.85, xmax = max(d$x) + 0.85)
  }))
  top    <- max(hc$height) + 0.06 * (max(hc$height) - tree_floor)
  bottom <- tree_floor - gap - label_h * (if (stagger) 2 else 1)

  p <- ggplot() +
    geom_hline(yintercept = cutoff, colour = "#D7191C", linetype = "dashed", linewidth = 0.35) +
    geom_segment(data = lower, aes(x = x, xend = x, y = tree_floor, yend = y + gap / 2),
                 colour = "gray60", linewidth = 0.2) +
    geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.3) +
    geom_text(data = tips, aes(x = x, y = y, label = tip),
              colour = unname(c(Belize = "black", Panama = "#CC79A7", `Technical replicate` = "#0072B2")[tips$region]),
              angle = 90, hjust = 1, vjust = 0.5, size = fs_text * pt) +
    scale_colour_manual(values = lineage_cols, guide = "none") +
    scale_x_continuous(expand = expansion(add = 0.6)) +
    scale_y_continuous(breaks = y_breaks, expand = expansion(mult = c(0.01, 0.09))) +
    labs(x = NULL, y = "Height", tag = tag) +
    theme_classic(base_size = fs_text) +
    theme(axis.line.x  = element_blank(),
          axis.ticks.x = element_blank(),
          axis.text.x  = element_blank(),
          axis.line.y  = element_line(linewidth = 0.3),
          axis.ticks.y = element_line(linewidth = 0.3, colour = "black"),
          axis.text.y  = element_text(size = fs_text, colour = "black"),
          axis.title.y = element_text(size = fs_title),
          plot.tag     = element_text(size = fs_tag, face = "bold"),
          plot.margin  = margin(1, 1, 1, 1, "mm"))
  p <- p + expand_limits(y = c(bottom, top))   # leaves room for both rows of labels
  if (boxes) p <- p +
    geom_rect(data = lin_boxes, aes(xmin = xmin, xmax = xmax, ymin = bottom, ymax = top,
                                    colour = factor(lineage)), fill = NA, linewidth = 0.7) +
    geom_text(data = lin_boxes, aes(x = (xmin + xmax) / 2, y = top, label = paste0("L", lineage)),
              vjust = -0.5, size = fs_title * pt, fontface = "bold")
  p
}

####Supp Figure 1a - 2bRAD, all samples and technical replicates####
# DRAFT: the final BAM list, metadata and IBS matrix are still needed (see "Still needed" in README.md)
supp_fig1a <- plot_ibs_tree(
  hc_all,
  info = data.frame(tip = rad_all$info$sampleid, lineage = rad_all$info$lineage,
                    region = rad_all$info$region),
  cutoff = clone_cutoff, tag = "a", y_breaks = seq(0, 0.3, 0.1),
  stagger = TRUE, tree_floor = -0.01, label_h = 0.10, boxes = FALSE)
supp_fig1a

for (d in tiff_dpi) {
  ggsave(paste0("output/SuppFig1a_DRAFT_", d, "dpi.tiff"), supp_fig1a, width = col2_mm, height = 84, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/SuppFig1a_DRAFT.png", supp_fig1a, width = col2_mm, height = 84, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")

####Supp Figure 1b - 2bRAD, technical replicates removed####
# DRAFT: these files hold 79 samples and the manuscript's figure has 82, so they are from an earlier run
supp_fig1b <- plot_ibs_tree(
  hc_final,
  info = data.frame(tip = paste(rad_final$info$sampleid, rad_final$info$lineage, sep = "_"),
                    lineage = rad_final$info$lineage, region = rad_final$info$region),
  cutoff = rad_cutoff, tag = "b", y_breaks = seq(0, 0.3, 0.1),
  stagger = TRUE, tree_floor = -0.01, label_h = 0.14)
supp_fig1b

for (d in tiff_dpi) {
  ggsave(paste0("output/SuppFig1b_DRAFT_", d, "dpi.tiff"), supp_fig1b, width = col2_mm, height = 84, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/SuppFig1b_DRAFT.png", supp_fig1b, width = col2_mm, height = 84, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")

####Supp Figure 1c - Whole genomes####
supp_fig1c <- plot_ibs_tree(
  hc_wgs,
  info = data.frame(tip = paste(sub("^B", "", wgs$info$sampleid), wgs$info$lineage, sep = "_"),
                    lineage = wgs$info$lineage, region = wgs$info$region),
  cutoff = wgs_cutoff, tag = "c", y_breaks = seq(0.23, 0.29, 0.02),
  tree_floor = 0.226, label_h = 0.017)
supp_fig1c

for (d in tiff_dpi) {
  ggsave(paste0("output/SuppFig1c_", d, "dpi.tiff"), supp_fig1c, width = col2_mm, height = 66, units = "mm",
         dpi = d, device = ragg::agg_tiff, compression = "lzw", bg = "white")
}
ggsave("output/SuppFig1c.png", supp_fig1c, width = col2_mm, height = 66, units = "mm",   # for Word
       dpi = 600, device = ragg::agg_png, bg = "white")
