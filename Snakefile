import os
import shutil
from snakemake.io import glob_wildcards

# 10-07-2026 v1.0 RPH
# 12-14-2026 v1.2 RPH Added MultiQC
# 12-16-2026 v1.3 RPH Add validation of inputs and programs required

# Standard STAR processing of a directory of raw, paired fastq files
# 1. Find all files in DATA_DIR ending in "_001.fastq.gz"
# 2. Run all pairs through fastp, saving filterd "_filt.fastq.gz" files in "filtered",
#    QC html and json files in "qc".
# 3. Run all filtered pairs through STAR using STAR_INDEX.  Save output in "output".
# 4. Summarize all reads and percent align in "output/alignment_summary.txt"
# 5. Aggregate fastp reports using multiqc
# 6. Delete intermediate, filtered fastq files

# Run by storing all fastq files in ./fastq
# Place star index into a subdirectory of working directory and confirm name matches STAR_INDEX
# Run:
# snakemake --cores 16 --config data_dir=fastq star_index=hg38

# Directory containing raw FASTQ files
DATA_DIR = config.get("data_dir", "fastq")
STAR_INDEX = config.get("star_index", "./ref/hg38")

# --- Pre-flight Checks ---
# Verify input directories exist
missing_dirs = [d for d in (DATA_DIR, STAR_INDEX) if not os.path.isdir(d)]
if missing_dirs:
    raise FileNotFoundError(
        f"Required input director(ies) not found: {', '.join(missing_dirs)}"
    )
print(f"[OK] Input directories found: DATA_DIR='{DATA_DIR}', STAR_INDEX='{STAR_INDEX}'")

# Verify required command-line programs are available in PATH
REQUIRED_PROGRAMS = ["fastp", "STAR", "samtools", "multiqc"]
missing_programs = [prog for prog in REQUIRED_PROGRAMS if shutil.which(prog) is None]
if missing_programs:
    raise RuntimeError(
        f"Required program(s) not found in PATH: {', '.join(missing_programs)}"
    )
print(f"[OK] All required programs found in PATH: {', '.join(REQUIRED_PROGRAMS)}")

# Identify sample prefixes based on matching paired _R1_001.fastq.gz and _R2_001.fastq.gz files
SAMPLES, = glob_wildcards(os.path.join(DATA_DIR, "{sample}_R1_001.fastq.gz"))
if not SAMPLES:
    raise ValueError(
        f"No paired '*_R1_001.fastq.gz' files found in DATA_DIR: {DATA_DIR}"
    )

rule all:
    input:
        expand("qc/{sample}_fastp.html", sample=SAMPLES),
        expand("qc/{sample}_fastp.json", sample=SAMPLES),
        expand("output/{sample}_Aligned.sortedByCoord.out.bam", sample=SAMPLES),
        expand("output/{sample}_Aligned.sortedByCoord.out.bam.bai", sample=SAMPLES),
        "output/alignment_summary.tsv",
        "qc/multiqc_report.html"

rule fastp_qc_trim:
    input:
        r1 = os.path.join(DATA_DIR, "{sample}_R1_001.fastq.gz"),
        r2 = os.path.join(DATA_DIR, "{sample}_R2_001.fastq.gz")
    output:
        r1 = "filtered/{sample}_R1_filt.fastq.gz",
        r2 = "filtered/{sample}_R2_filt.fastq.gz",
        html = "qc/{sample}_fastp.html",
        json = "qc/{sample}_fastp.json"
    threads: 4
    shell:
        """
        fastp \
            --in1 {input.r1} \
            --in2 {input.r2} \
            --out1 {output.r1} \
            --out2 {output.r2} \
            --dedup \
            --html {output.html} \
            --json {output.json} \
            --thread {threads}
        """

rule star_align:
    input:
        r1 = "filtered/{sample}_R1_filt.fastq.gz",
        r2 = "filtered/{sample}_R2_filt.fastq.gz"
    output:
        bam = "output/{sample}_Aligned.sortedByCoord.out.bam",
        star_log = "output/{sample}_Log.final.out"
    params:
        index = STAR_INDEX,
        prefix = "output/{sample}_"
    threads: 8
    shell:
        """
        STAR \
            --runThreadN {threads} \
            --genomeDir {params.index} \
            --readFilesIn {input.r1} {input.r2} \
            --readFilesCommand zcat \
            --outSAMtype BAM SortedByCoordinate \
            --outFileNamePrefix {params.prefix}
        """

rule samtools_index:
    input:
        bam = "output/{sample}_Aligned.sortedByCoord.out.bam"
    output:
        bai = "output/{sample}_Aligned.sortedByCoord.out.bam.bai"
    shell:
        """
        samtools index {input.bam}
        """

rule aggregate_alignment_stats:
    input:
        star_logs = expand("output/{sample}_Log.final.out", sample=SAMPLES)
    output:
        summary = "output/alignment_summary.tsv"
    run:
        with open(output.summary, "w") as f_out:
            f_out.write("Sample\tTotal_Reads\tUniquely_Mapped_Reads\tPercent_Aligned\n")
            for log_path in sorted(input.star_logs):
                sample_name = os.path.basename(log_path).replace("_Log.final.out", "")
                
                total_reads = "N/A"
                aligned_reads = "N/A"
                pct_aligned = "N/A"
                
                with open(log_path, "r") as f:
                    for line in f:
                        if "Number of input reads" in line:
                            total_reads = line.split("|")[1].strip()
                        elif "Uniquely mapped reads number" in line:
                            aligned_reads = line.split("|")[1].strip()
                        elif "Uniquely mapped reads %" in line:
                            pct_aligned = line.split("|")[1].strip()
                
                f_out.write(f"{sample_name}\t{total_reads}\t{aligned_reads}\t{pct_aligned}\n")

rule multiqc_fastp:
    input:
        jsons = expand("qc/{sample}_fastp.json", sample=SAMPLES)
    output:
        report = "qc/multiqc_report.html"
    params:
        outdir = "qc"
    shell:
        """
        multiqc {input.jsons} --outdir {params.outdir} --force
        """

onsuccess:
    shutil.rmtree("filtered", ignore_errors=True)
