# 2. Symbiodiniaceae (ITS2) and bacteria (16S)

This folder profiles the algal symbionts (ITS2) and bacteria (16S) of the same 60 colonies. Both amplicons were sequenced together, so each raw fastq file holds ITS2 and 16S reads. Part A splits them, Part B processes each one, and Part C analyzes both in one R script, `ITS2_16S.R`.

> **DRAFT, to be checked by Ben Glass.** The steps come from the manuscript Methods. The commands were written from the lab's earlier [CrypticCorals](https://github.com/hannahaichelman/CrypticCorals) workflow and are not a copy of the commands that were run for this project. The splitting commands in Part A were tested on made-up reads only. Anything marked **[CONFIRM]** is not stated in the Methods. Please replace the commands with the real ones and delete this note.

## Files

| File in `data/` | Amplicon | What it is |
| --- | --- | --- |
| `765_20261020T151801_DBV_20261021T195350.seqs.absolute.abund_and_meta.txt` | ITS2 | SymPortal post-MED sequence counts |
| `Belize_disease_SymPortal_metadata_BHG_HD_20261019.xlsx` | ITS2 | Sample metadata submitted to SymPortal |
| `16S_ASV_table.csv` | 16S | DADA2 read counts per ASV |
| `16S_taxa_table.csv` | 16S | SILVA taxonomy of each ASV |
| `16S_metadata.csv` | 16S | Sample metadata |

The site coordinates in the SymPortal files and `16S_metadata.csv` were corrected to the Belize sites after the SymPortal run. Nothing else in those files was changed.

## Part A. Split the combined reads into ITS2 and 16S

Raw reads: NCBI SRA BioProject [PRJNA1583544](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1583544). Illumina MiSeq i100, 2 x 300 bp. Software: Cutadapt.

| Amplicon | Forward primer | Reverse primer |
| --- | --- | --- |
| ITS2 (SYMVAR; Hume et al. 2018) | `GAATTGCAGAACTCCGTGAACC` | `CGGGTTCWCTTGTYTGACTTCATGC` |
| 16S V4 (515F/806R; Apprill et al. 2015) | `GTGYCAGCMGCCGCGGTAA` | `GGACTACNVGGGTWTCTAAT` |

**[CONFIRM]** the primer sequences. The Methods name the primers but don't give the sequences.

### A1. Name the files and combine sequencing runs

ITS2 was sequenced a second time, and 20 samples a third time (Supp. Table 2). Each sample's reads were joined across runs.

```bash
# Files are named SAMPLE_run1_R1.fastq, SAMPLE_run1_R2.fastq, SAMPLE_run2_R1.fastq, ...
ls *_run1_R1.fastq | sed 's/_run1_R1.fastq//' > samples.list

for s in $(cat samples.list); do
  cat ${s}_run*_R1.fastq > ${s}_R1.fastq
  cat ${s}_run*_R2.fastq > ${s}_R2.fastq
done
```

### A2. Split by primer

A read pair is kept only when both reads carry the primers of that amplicon.

```bash
mkdir -p 16S ITS2
for s in $(cat samples.list); do

  # 16S: primers are removed, ready for DADA2
  cutadapt -g GTGYCAGCMGCCGCGGTAA -a ATTAGAWACCCBNGTAGTCC \
           -G GGACTACNVGGGTWTCTAAT -A TTACCGCGGCKGCTGRCAC \
           -n 2 -O 10 --discard-untrimmed \
           -o 16S/${s}_R1.fastq -p 16S/${s}_R2.fastq ${s}_R1.fastq ${s}_R2.fastq > 16S/${s}.log

  # ITS2: primers are left on, because SymPortal needs them
  cutadapt -g GAATTGCAGAACTCCGTGAACC -G CGGGTTCWCTTGTYTGACTTCATGC \
           -O 15 --action=none --discard-untrimmed \
           -o ITS2/${s}_R1.fastq -p ITS2/${s}_R2.fastq ${s}_R1.fastq ${s}_R2.fastq > ITS2/${s}.log
done
```

Check: for each sample, the ITS2 and 16S pairs should add up to nearly all of the raw pairs. **[CONFIRM]** the program and settings used for splitting.

## Part B. Process each amplicon

### B1. ITS2: SymPortal

1. Compress the files in `ITS2/` (`gzip ITS2/*.fastq`) and fill in the SymPortal metadata sheet.
2. Submit both to [SymPortal](https://symportal.org) (Hume et al. 2019) for quality control and ITS2 profiling. Negative controls returned no contamination.
3. From the results, copy the post-MED table (`*.seqs.absolute.abund_and_meta.txt`) into `data/`.

### B2. 16S: DADA2 (R)

```r
library(dada2)
fnFs <- sort(list.files("16S", pattern = "_R1.fastq", full.names = TRUE))
fnRs <- sort(list.files("16S", pattern = "_R2.fastq", full.names = TRUE))
samples <- sub("_R1.fastq", "", basename(fnFs))

# Filter and trim, based on the quality profiles
plotQualityProfile(fnFs[1:4]); plotQualityProfile(fnRs[1:4])
filtFs <- file.path("filtered", basename(fnFs)); names(filtFs) <- samples
filtRs <- file.path("filtered", basename(fnRs)); names(filtRs) <- samples
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs,
                     truncLen = c(NA, NA),   # [CONFIRM] fill in the forward and reverse lengths used
                     maxN = 0, maxEE = c(2, 2), truncQ = 2, rm.phix = TRUE,   # [CONFIRM] DADA2 tutorial values
                     compress = TRUE, multithread = TRUE)

# Infer ASVs, merge read pairs
errF <- learnErrors(filtFs, multithread = TRUE)
errR <- learnErrors(filtRs, multithread = TRUE)
dadaFs <- dada(filtFs, err = errF, multithread = TRUE)
dadaRs <- dada(filtRs, err = errR, multithread = TRUE)
merged <- mergePairs(dadaFs, filtFs, dadaRs, filtRs)
seqtab <- makeSequenceTable(merged)

# Keep the expected length (250-256 bp), then remove chimeras
seqtab <- seqtab[, nchar(colnames(seqtab)) %in% 250:256]
seqtab.nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = TRUE)

# Taxonomy: SILVA v138.2
taxa <- assignTaxonomy(seqtab.nochim, "silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread = TRUE)   # [CONFIRM] files
taxa <- addSpecies(taxa, "silva_v138.2_assignSpecies.fa.gz")

write.csv(seqtab.nochim, "data/16S_ASV_table.csv")
write.csv(taxa, "data/16S_taxa_table.csv")
```

Chloroplast, mitochondrial and non-bacterial ASVs are removed in `ITS2_16S.R`. Read counts at each step are in Supp. Table 2.

## Part C. R

`ITS2_16S.R` reads `data/` and writes to `output/`. In every section ITS2 comes first, then 16S.

| Section | ITS2 | 16S |
| --- | --- | --- |
| 2. Statistics | 2a to 2e: community composition, Shannon diversity, differential abundance | 2f to 2h: community composition, Shannon and Simpson diversity, differential abundance |
| 3. Main figures | Figure 3 | Figures 4 and 5 |
| 4. Supplementary | Supp. Figure 2 | Supp. Figures 3 and 4 |

The script also saves the read counts and observed ASVs of each colony for Supp. Table 2 (`SuppTable2_reads.csv`).

ANCOM-BC2 is slow, so its three results are saved as `.rds` files in `output/` and loaded from there. Delete an `.rds` file to run that test again.

## Still needed

From Ben Glass:

- The commands used to split the reads, and the primer sequences (Part A).
- The DADA2 script: `truncLen`, the other filter settings and the SILVA files (Part B2).
