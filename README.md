# snakestar
Snakemake script for RNAseq QC and STAR alignment

## Description
Starting with a directory containing paired-end, gzipped fastq files, this snakemake script will:

1. Confirms existence of DATA_DIR and STAR_INDEX directories
2. Confirms availability of required software
3. Find all files in DATA_DIR ending in "_001.fastq.gz"
4. Run all pairs through fastp, saving filterd "_filt.fastq.gz" files in "filtered",
   QC html and json files in "qc".
5. Run all filtered pairs through STAR using STAR_INDEX.  Save output in "output".
6. Summarize all reads and percent align in "output/alignment_summary.txt"
7. Aggregate fastp reports using multiqc
8. Delete intermediate, filtered fastq files


## Requires
- [snakemake](https://snakemake.github.io/)
- [fastp](https://github.com/opengene/fastp)
- [STAR](https://github.com/alexdobin/STAR)
- [samtools](https://www.htslib.org/)
- [multiqc](https://seqera.io/multiqc/)

## Command
```
snakemake --cores n --config data_dir=fastq star_index=hg38
```

**Where:**
- n = Number of cores available for script (minimum 4)
- data_dir = Directory containing fastq files (default: fastq)
- star_index = Directory containing STAR index (default: hg38)

**Sample names** are extracted from fastq file names using everything before
"_R*_L001.fastq.gz"

## Output
- qc Contains html and json output from fastp for individual fastq files
 and multiqc_report.html with summary for all files
- output All STAR output, including bam and bai indices, and alignment_summary.tsv, 
 a tab-delimited table summarizing alignment statistics for each sample.