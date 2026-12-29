# 3. Corallite density

This folder tests how corallite density relates to host lineage and disease. Part A explains how density was measured, and Part B is the R analysis.

## Files

| File in `data/` | What it is |
| --- | --- |
| `bz_r.csv` | Site, health state, lineage and corallite density (corallites per square cm) of the 60 colonies |

## Part A. Photographs to corallite density

1. Three areas of each colony were photographed close up (180 photographs in total).
2. In ImageJ v1.54k, a circle 16 mm across (2.01 square cm) was placed on each photograph, and all corallites inside it were counted with the multi-point tool. Corallites that extended past the circle were not counted.
3. The three counts were averaged and divided by the area of the circle.

One observer, who did not know the lineages, made all the counts. Photographs are available from the corresponding author.

## Part B. R

`Corallite.R` reads `data/` and writes to `output/`.

| Section | Makes |
| --- | --- |
| 2. Statistics | Table 2, Models 1 to 4 |
| 3. Main figures | Figure 2 |

There are no supplementary figures for this part. The lineage of each colony comes from [`1_Host_Genetics`](../1_Host_Genetics).
