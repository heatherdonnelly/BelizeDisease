# 1. Host genetics (2bRAD-seq and whole-genome sequencing)

This folder assigns each *Siderastrea siderea* colony to a cryptic lineage (L1 or L2). Part A goes from raw reads to the genetic distance matrices, and Part B makes the figures in R.

> **DRAFT, to be checked by Ally Swank** The steps and settings in Part A come from the manuscript Methods. The commands were written from the [2bRAD_denovo](https://github.com/z0on/2bRAD_denovo) pipeline and the lab's earlier [CrypticCorals](https://github.com/hannahaichelman/CrypticCorals) workflow. They are not a copy of the commands that were run for this project. Anything marked **[CONFIRM]** is not stated in the Methods. Please replace the commands with the real ones and delete this note.

## Files

| File in `data/` | What it is |
| --- | --- |
| `bz_r.csv` | Site, health state, lineage and corallite density of the 60 colonies |
| `belize_coast_gshhg_f.geojson`, `belize_cays_osm.geojson` | Coastline and cays for the Figure 1a map |
| `bams`, `BZDZ_ANGSD_Metadata_No74.csv`, `myresult2.ibsMat` | 2bRAD, all samples and technical replicates: BAM list, metadata, distance matrix |
| `bams.final`, `BZDZ_ANGSD_noclones_Metadata.csv`, `myresult2.noclones.ibsMat` | 2bRAD, replicates and low-quality samples removed |
| `wgbams`, `BZ_metadata.csv`, `wgmyresult.ibsMat` | Whole genomes |

## Part A. Raw reads to distance matrices

Raw reads: NCBI SRA BioProject [ADD ID]. Software: Cutadapt, Bowtie2 v2.5.1, samtools, FastQC v0.12.1, Trimmomatic v0.39, BWA v0.7.17, ANGSD v0.935.

### A1. 2bRAD: demultiplex and remove PCR duplicates

Libraries were sequenced on two lanes (Illumina NovaSeq X Plus, 50 bp single-end). Each fastq holds several samples that are told apart by a 4-base barcode in the read.

```bash
git clone https://github.com/z0on/2bRAD_denovo.git

SITE=".{12}CGA.{6}TGC.{12}|.{12}GCA.{6}TCG.{12}"

# Lane 1: PCR duplicates removed
for F in *_L001_R1_001.fastq; do
  perl 2bRAD_denovo/trim2bRAD_2barcodes_dedup.pl input=$F site="$SITE" adaptor="AGATC?" sampleID=100 deduplicate=1 bc=[ATGC]{4}
done

# Lane 2 (re-prepared libraries): duplicates kept because read depth was low
for F in *_L002_R1_001.fastq; do
  perl 2bRAD_denovo/trim2bRAD_2barcodes_dedup.pl input=$F site="$SITE" adaptor="AGATC?" sampleID=100 deduplicate=0 bc=[ATGC]{4}
done
```
**[CONFIRM]** script version, `site`, `adaptor` and barcode settings.

### A2. 2bRAD: quality trim

Trims bases below Phred 15 and removes reads shorter than 25 bp.

```bash
for F in *.tr0; do
  cutadapt -q 15,15 -m 25 -o ${F/.tr0/}.trim $F > ${F}_trimlog.txt
done
```

### A3. 2bRAD: remove algal symbiont reads

Reads that map to a combined *Symbiodinium*, *Breviolum*, *Cladocopium* and *Durusdinium* reference are discarded.

```bash
cat Symbiodinium.fasta Breviolum.fasta Cladocopium.fasta Durusdinium.fasta > symABCD_genome.fasta
bowtie2-build symABCD_genome.fasta symABCD_genome.fasta

for F in *.trim; do
  bowtie2 -x symABCD_genome.fasta -U $F --un ${F/.trim/}.nosymbio.fastq -S /dev/null
done
```
Genomes: Aranda et al. 2016, Shoguchi et al. 2013, Liu et al. 2018, Dougan et al. 2024.

### A4. 2bRAD: map to the *S. siderea* genome

Default Bowtie2 settings. Mean alignment rate was 87.84%. The reference genome is from Karp et al. 2026.

```bash
bowtie2-build Ssid_genome.fasta Ssid_genome.fasta
for F in *.nosymbio.fastq; do
  bowtie2 -x Ssid_genome.fasta -U $F | samtools sort -o $F.bam -
  samtools index $F.bam
done
```

### A5. Whole genomes: trim and map

Fifteen samples: the 12 colonies that failed 2bRAD and one Panama reference per lineage.

```bash
bwa index Ssid_genome.fasta
mkdir -p sorted-bams
for S in $(cat wgs_samples.list); do
  fastqc ${S}_R1.fastq.gz ${S}_R2.fastq.gz
  trimmomatic PE ${S}_R1.fastq.gz ${S}_R2.fastq.gz \
    ${S}_R1.trim.fastq.gz ${S}_R1.unpaired.fastq.gz ${S}_R2.trim.fastq.gz ${S}_R2.unpaired.fastq.gz \
    ILLUMINACLIP:adapters.fa:2:30:10 SLIDINGWINDOW:4:15 MINLEN:36
  bwa mem Ssid_genome.fasta ${S}_R1.trim.fastq.gz ${S}_R2.trim.fastq.gz | samtools sort -o sorted-bams/${S}.sorted.bam -
  samtools index sorted-bams/${S}.sorted.bam
done
```
**[CONFIRM]** all Trimmomatic settings and the BWA algorithm (`mem` is assumed here).

### A6. Pairwise genetic distances (IBS) in ANGSD

The same filters were used for every run. Only the minimum depth changes: 2 reads for 2bRAD and 4 reads for whole genomes. A site must be present in at least 70% of individuals.

```bash
run_angsd () {   # usage: run_angsd BAM_LIST MIN_DEPTH OUTPUT_NAME
  N=$(wc -l < $1)
  MIN_IND=$(( (N * 70 + 99) / 100 ))   # 70% of individuals, rounded up
  FILTERS="-uniqueOnly 1 -remove_bads 1 -minMapQ 20 -minQ 25 -dosnpstat 1 -doHWE 1 -sb_pval 1e-5 -hetbias_pval 1e-5 -skipTriallelic 1 -minInd $MIN_IND -minIndDepth $2 -snp_pval 1e-5 -minMaf 0.05"
  TODO="-doMajorMinor 1 -doMaf 1 -doCounts 1 -makeMatrix 1 -doIBS 1 -doCov 1 -doGeno 8 -doVcf 1 -doPost 1 -doGlf 2"
  angsd -b $1 -GL 1 $FILTERS $TODO -P 1 -out $3
}

ls *.nosymbio.fastq.bam > bams
run_angsd bams       2 myresult2            # all samples and technical replicates
run_angsd bams.final 2 myresult2.noclones   # after removing replicates and low-quality samples from the list

ls ./sorted-bams/*.sorted.bam > wgbams
run_angsd wgbams     4 wgmyresult           # whole genomes
```
**[CONFIRM]** the `-minInd` values that were used.

| Run | SNPs | Height cutoff | Used for |
| --- | --- | --- | --- |
| `myresult2` | 6,572 | 0.15 (clones) | Supp. Figure 1a |
| `myresult2.noclones` | 10,071 | 0.28 (lineages) | Supp. Figure 1b |
| `wgmyresult` | 114,299 | 0.27 (lineages) | Supp. Figure 1c |

Copy the three BAM lists and the three `.ibsMat` files into `data/`. The rows of each matrix are in the order of its BAM list.

## Part B. R

`Host_Genetics.R` reads `data/` and writes to `output/`.

| Section | Makes |
| --- | --- |
| 2. Statistics | Clone check, lineage calls, colonies per lineage and health state |
| 3. Main figures | Figure 1a (site map; the Figure 1b photos are added outside R) |
| 4. Supplementary | Supp. Figures 1a, 1b and 1c |

The test of lineage against disease (Table 2, Model 1) is in [`3_Corallite`](../3_Corallite).

## Still needed

- Final 2bRAD BAM lists, metadata and `.ibsMat` files. The no-replicate files here hold 79 samples and the manuscript's Supp. Figure 1b has 82, so Supp. Figures 1a and 1b are saved with `DRAFT` in their names.
- In the files here, L2 and L3 join at a height of 0.279, just below the 0.28 cutoff. Check the cutoff again with the final files.
