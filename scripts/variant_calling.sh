#!/bin/bash
set -euo pipefail

# ===============================================================
# WGS-VariantPipeline
# Germline variant calling pipeline for human WGS paired-end reads
# Based on GATK4 Best Practices:
# https://gatk.broadinstitute.org/hc/en-us/articles/360035535932
#
# Requirements:
#   - BWA
#   - SAMtools
#   - GATK 4
#   - FastQC + MultiQC
#If using conda environment, ensure the tools are installed in the environment
#Also Activate the environemnt before running this script
#
# Input:
#   - Paired-end FASTQ files (2x100 bp)
#   - Reference genome (hg38 or other)
#
# Output:
#   - QC reports
#   - BAM files (aligned, deduplicated, recalibrated)
#   - Raw and filtered VCFs (SNPs + INDELs)
# ===============================================================



# 
# ----------------------------
# Define directories and files
# ----------------------------
ref="/DISK1/WGS_analysis/supporting_files/hg38/hg38.fa"
known_sites="/DISK1/WGS_analysis/supporting_files/hg38/Homo_sapiens_assembly38.dbsnp138.vcf"
reads="/DISK1/WGS_analysis/data/raw_reads"
aligned_reads="/DISK1/WGS_analysis/output/aligned_reads"
qc="/DISK1/WGS_analysis/output/qc"
results="/DISK1/WGS_analysis/output/results"
recal_table="/DISK1/WGS_analysis/data/recal_table"
snps="/DISK1/WGS_analysis/output/results/snps"
indels="/DISK1/WGS_analysis/output/results/indels"
dedup_reads="/DISK1/WGS_analysis/output/dedup_reads"

mkdir -p "$aligned_reads" "$qc" "$recal_table" "$dedup_reads" "$snps" "$indels"


# ------------------------------------------------
# Download Funcotator data sources 
# ------------------------------------------------
FUNCOTATOR_DIR="./supporting_files/funcotator_data"
FUNCOTATOR_DATASOURCES="${FUNCOTATOR_DIR}/funcotator_dataSources.v1.7.20200521g"

if [ ! -d "$FUNCOTATOR_DATASOURCES" ]; then
    echo "ERROR: Funcotator data sources not found!"
    echo "Please run setup_funcotator.sh first to download data sources:"
    echo "  bash setup_funcotator.sh"
    exit 1
fi

# ===============================================================
# STEP 0: Download Raw sample reads, Reference  and  Known Sites
# ===============================================================

mkdir -p "$aligned_reads" "$results" "$reads" 
# ------------------------------------------------
#            Input Raw Reads Preparation
# ------------------------------------------------
# Input FASTQs can be prepared in one of three ways:
#
#   (A) Place your paired-end FASTQ files directly in:
#           /data/raw_reads/
#       Naming format:
#           Sample1_1.fastq.gz, Sample1_2.fastq.gz
#           Sample2_1.fastq.gz, Sample2_2.fastq.gz
#
#   (B) Provide a file called `samples_links.txt`
#       with one download link per line (FTP/HTTP).
#       Example:
#           ftp://.../Sample1_1.fastq.gz
#           ftp://.../Sample1_2.fastq.gz
#
#   (C) Provide a file called `sra_ids.txt`
#       with one SRA accession ID per line.
#       Example:
#           SRR123456
#           SRR123457
#       Requires: SRA Toolkit (fastq-dump)
#
# Priority order:
#   1. Local FASTQs in $reads
#   2. samples_links.txt
#   3. sra_ids.txt
# ----------------------------
# Ensures flexibility depending on data source

# Case A: Check if raw FASTQs are already present
if compgen -G "${reads}/*_1.fastq.gz" > /dev/null; then
    echo "Found raw FASTQs in $reads. Using local files."

# Case B: Download from links
elif [ -f samples_links.txt ]; then
    echo "Downloading raw reads from links in samples_links.txt..."
    while read -r url; do
        wget -P "$reads" "$url"
    done < samples_links.txt
    echo "Download complete. Raw reads saved in: $reads"

# Case C: Download from SRA accessions
elif [ -f sra_ids.txt ]; then
    echo "Downloading raw reads from SRA accessions in sra_ids.txt..."
    while read -r sra; do
        fasterq-dump --split-files -O "$reads" "$sra"
        gzip "$reads/${sra}_1.fastq" "$reads/${sra}_2.fastq"
    done < sra_ids.txt
    echo "SRA download complete. Raw reads saved in: $reads"

# No input case
else
    echo "ERROR: No FASTQs found, and no samples_links.txt or sra_ids.txt provided."
    echo "Please provide input data using one of the three methods."
    exit 1
fi

# ------------------------------------------------
#            Downloading & Indexing Reference
# ------------------------------------------------
ref_dir="/DISK1/WGS_analysis/supporting_files/hg38"
mkdir -p "$ref_dir"

# Download hg38 reference genome
if [ ! -f "${ref_dir}/hg38.fa" ]; then
    echo "Downloading hg38 reference genome..."
    wget -P "$ref_dir" https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
    gunzip "${ref_dir}/hg38.fa.gz"
fi

# Index reference (for BWA, samtools, GATK)
if [ ! -f "${ref_dir}/hg38.fa.bwt" ]; then
    echo "Indexing reference genome..."
    bwa index "${ref_dir}/hg38.fa"
    samtools faidx "${ref_dir}/hg38.fa"
    gatk CreateSequenceDictionary \
        -R "${ref_dir}/hg38.fa" \
        -O "${ref_dir}/hg38.dict"
fi

# -------------------------------------------------------
#            Downloading Known Variant Sites of Reference
# -------------------------------------------------------
# Download known sites (dbSNP for BQSR)
if [ ! -f "${ref_dir}/Homo_sapiens_assembly38.dbsnp138.vcf" ]; then
    echo "Downloading dbSNP known sites for hg38..."
    wget -P "$ref_dir" https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf
    wget -P "$ref_dir" https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.idx
fi



# =====================================================
#                 STEP 1: Quality Control
# ====================================================
# Run FastQC on all raw FASTQ files to check per-sample quality
# Summarize QC reports with MultiQC (HTML report)

echo "STEP 1: Running FastQC + MultiQC..."
for fq in "$reads"/*_1.fastq.gz; do
    base=$(basename "$fq" _1.fastq.gz)
    fastqc "${reads}/${base}_1.fastq.gz" -o "$qc/"
    fastqc "${reads}/${base}_2.fastq.gz" -o "$qc/"
done

# Run MultiQC to summarize FastQC reports
multiqc "$qc/" -o "$qc/"

# Automatically open the MultiQC HTML report (if interactive)
report_path="${qc}/multiqc_report.html"
if [ -f "$report_path" ]; then
    echo ""
    echo "Opening MultiQC report for your review..."
    xdg-open "$report_path" >/dev/null 2>&1 || true
else
    echo "MultiQC report not found at expected location: $report_path"
fi

# Prompt user to check QC before proceeding
echo ""
read -rp "Please review the MultiQC report. Press Enter to proceed to the next step..."

# =====================================================
#                 STEP 2: BWA-MEM Alignment
# ====================================================

echo "STEP 2: Mapping reads with BWA-MEM..."

for fq in "${reads}"/*_1.fastq.gz; do
    base=$(basename "$fq" _1.fastq.gz)
    echo "  Aligning sample: $base"

    # bwa mem -> convert to BAM -> sort
    bwa mem -t 4 -R "@RG\tID:${base}\tPL:ILLUMINA\tSM:${base}" \
        "$ref" \
        "${reads}/${base}_1.fastq.gz" \
        "${reads}/${base}_2.fastq.gz" \
        | samtools view -b - \
        | samtools sort -o "${aligned_reads}/${base}_sorted.bam" -T "${aligned_reads}/${base}.tmp"

    # index and basic stats on the sorted BAM
    samtools index "${aligned_reads}/${base}_sorted.bam"
    samtools flagstat "${aligned_reads}/${base}_sorted.bam" > "${aligned_reads}/${base}_flagstat.txt"
done


# =====================================================
#                 STEP 3: Mark Duplicates + Sort
# ====================================================
# MarkDuplicatesSpark removes PCR/optical duplicates
# Important for accurate variant calling
# Summarize duplicate metrics with MultiQC


echo "STEP 3: Marking duplicates and sorting..."
for sam in "$aligned_reads"/*.sam; do
    base=$(basename "$sam" .sam)
    gatk MarkDuplicatesSpark \
    -I "$sam" \
    -O "${aligned_reads}/${base}_sorted_dedup.bam" \
    --metrics-file "${aligned_reads}/${base}_dup_metrics.txt"

    samtools flagstat "${aligned_reads}/${base}_sorted_dedup.bam" \
        > "${aligned_reads}/${base}_dedup_flagstat.txt"
done
 
#Summarize Duplication metrics with MultiQC
echo "Running MultiQC on duplicate-marked BAMs..."
multiqc "${aligned_reads}/" -o "${aligned_reads}/multiqc_dedup_report"


# =====================================================
#                 STEP 4: Base Quality Recalibration (BQSR)
# ====================================================
# Base Quality Score Recalibration (BQSR):
# Uses known variant sites (dbSNP) to correct systematic sequencing errors


echo "STEP 4: Base quality score recalibration..."
for bam in "$aligned_reads"/*_sorted_dedup.bam; do
    base=$(basename "$bam" _sorted_dedup.bam)
    gatk BaseRecalibrator \
        -I "$bam" \
        -R "$ref" \
        --known-sites "$known_sites" \
        -O "${recal_table}/${base}_recal.table"

    gatk ApplyBQSR \
        -I "$bam" \
        -R "$ref" \
        --bqsr-recal-file "${recal_table}/${base}_recal.table" \
        -O "${dedup_reads}/${base}_sorted_dedup_bqsr.bam"
        
    samtools index "${dedup_reads}/${base}_sorted_dedup_bqsr.bam"

done
#Analysis ready reads are generated and saved to dedup_reads/


# =====================================================
#                 STEP 5: Alignment Metrics
# ====================================================
# Collect alignment metrics (coverage, error rates, insert sizes)
# MultiQC aggregates them across all samples

echo "STEP 5: Collecting alignment metrics..."
for bam in "$dedup_reads"/*_sorted_dedup_bqsr.bam; do
    base=$(basename "$bam" _sorted_dedup_bqsr.bam)
    gatk CollectAlignmentSummaryMetrics \
        -R "$ref" \
        -I "$bam" \
        -O "${dedup_reads}/${base}_alignment_metrics.txt"

    gatk CollectInsertSizeMetrics \
        -I "$bam" \
        -O "${dedup_reads}/${base}_insert_metrics.txt" \
        -H "${dedup_reads}/${base}_insert_histogram.pdf"
done
multiqc "$dedup_reads/" -o "${dedup_reads}/alignment_metrics_multiqc"



# =====================================================
#                 STEP 6: Variant Calling
# ====================================================
# Variant calling using GATK HaplotypeCaller
# Produces raw VCF, then splits into SNP and INDEL subsets

echo "STEP 6: Calling variants with HaplotypeCaller..."
for bam in "$dedup_reads"/*_sorted_dedup_bqsr.bam; do
    base=$(basename "$bam" _sorted_dedup_bqsr.bam)
    gatk HaplotypeCaller \
        -R "$ref" \
        -I "$bam" \
        -O "${results}/${base}_raw_variants.vcf"

    # Separate SNPs and INDELs
    gatk SelectVariants \
        -R "$ref" \
        -V "${results}/${base}_raw_variants.vcf" \
        --select-type SNP \
        -O "${snps}/${base}_raw_snps.vcf"

    gatk SelectVariants \
        -R "$ref" \
        -V "${results}/${base}_raw_variants.vcf" \
        --select-type INDEL \
        -O "${indels}/${base}_raw_indels.vcf"
done


# =====================================================
#           STEP 7: Variant Filtering
# =====================================================
# This step applies hard filters to SNPs and INDELs using GATK VariantFiltration.
# Filters are based on best-practice recommendations (Broad Institute) but 
# thresholds can be adjusted depending on project requirements.
# Please note if you have more than 30 samples, it is best to do VQSR based filtration over hard filtering
# Site-level filters (INFO fields):
#   - QD < 2.0        : Variants with low quality normalized by depth
#   - FS > 60 (SNPs)  : Strand bias (higher = more bias)
#   - FS > 200 (INDELs)
#   - MQ < 40.0       : Mapping quality of supporting reads
#   - MQRankSum < -12.5 : Difference in mapping quality between ref and alt alleles
#   - ReadPosRankSum < -8 (SNPs), < -20 (INDELs): Position bias of reads
#   - SOR > 4.0 (SNPs), > 10.0 (INDELs): Strand Odds Ratio, detects strand bias
#
# Sample/Genotype-level filters (FORMAT fields):
#   - DP < 10 : Low coverage genotypes
#   - GQ < 20 : Low confidence genotypes

echo "STEP 7: Filtering variants..."

# Filter SNPs
for vcf in "$snps"/*_raw_snps.vcf; do
    base=$(basename "$vcf" _raw_snps.vcf)

    gatk VariantFiltration \
        -R "$ref" \
        -V "$vcf" \
        -O "${snps}/${base}_filtered_snps.vcf" \
        --filter-name "QD_lt2"        --filter-expression "QD < 2.0" \
        --filter-name "FS_gt60"       --filter-expression "FS > 60.0" \
        --filter-name "MQ_lt40"       --filter-expression "MQ < 40.0" \
        --filter-name "MQRankSum_lt-12.5" --filter-expression "MQRankSum < -12.5" \
        --filter-name "ReadPosRankSum_lt-8" --filter-expression "ReadPosRankSum < -8.0" \
        --filter-name "SOR_gt4"       --filter-expression "SOR > 4.0" \
        --genotype-filter-name "LowDP" --genotype-filter-expression "DP < 10" \
        --genotype-filter-name "LowGQ" --genotype-filter-expression "GQ < 10"
done

# Filter INDELs
for vcf in "$indels"/*_raw_indels.vcf; do
    base=$(basename "$vcf" _raw_indels.vcf)

    gatk VariantFiltration \
        -R "$ref" \
        -V "$vcf" \
        -O "${indels}/${base}_filtered_indels.vcf" \
        --filter-name "QD_lt2"        --filter-expression "QD < 2.0" \
        --filter-name "FS_gt200"      --filter-expression "FS > 200.0" \
        --filter-name "ReadPosRankSum_lt-20" --filter-expression "ReadPosRankSum < -20.0" \
        --filter-name "SOR_gt10"      --filter-expression "SOR > 10.0" \
        --genotype-filter-name "LowDP" --genotype-filter-expression "DP < 10" \
        --genotype-filter-name "LowGQ" --genotype-filter-expression "GQ < 10"
done

# =====================================================
#                 STEP 8: Select PASS Variants
# =====================================================
# After VariantFiltration:
#   - Site-level filters (marked in FILTER column)
#   - Genotype-level filters (marked in FORMAT/FT field)
#
# This step:
#   - Keeps only variants with FILTER=PASS
#   - Excludes genotypes flagged as filtered (LowGQ, LowDP)

echo "STEP 8: Selecting PASS variants..."

# SNPs
for vcf in "$snps"/*_filtered_snps.vcf; do
    base=$(basename "$vcf" _filtered_snps.vcf)
    gatk SelectVariants \
        -R "$ref" \
        -V "$vcf" \
        --exclude-filtered \
        --set-filtered-gt-to-nocall \
        -O "${snps}/${base}_PASS_snps.vcf"
done

# INDELs
for vcf in "$indels"/*_filtered_indels.vcf; do
    base=$(basename "$vcf" _filtered_indels.vcf)
    gatk SelectVariants \
        -R "$ref" \
        -V "$vcf" \
        --exclude-filtered \
        --set-filtered-gt-to-nocall \
        -O "${indels}/${base}_PASS_indels.vcf"
done




## =====================================================
#                 STEP 9: Variant Annotation
# =====================================================
# GATK Funcotator (Functional Annotator):
#   - Adds functional and biological context to variants
#   - Annotates with gene names, transcripts, protein changes,
#     and other metadata from reference data sources
#
# Requirements:
#   - Funcotator data sources for hg38 must be downloaded
#     and extracted beforehand
#   - Use `--ref-version` consistent with your reference (here: hg38)
#
# Output:
#   - Annotated SNPs and INDELs VCF files
#   - Downstream conversion to tabular format for easy inspection
# =====================================================

echo "STEP 9: Annotating variants with Funcotator..."

# ------------------------------
# Annotate SNP variants
# ------------------------------
for vcf in "$snps"/*_PASS_snps.vcf; do
    base=$(basename "$vcf" _PASS_snps.vcf)
    gatk Funcotator \
        --variant "$vcf" \
        --reference "$ref" \
        --ref-version hg38 \
        --data-sources-path "$FUNCOTATOR_DATASOURCES" \
        --output "${snps}/${base}_PASS_snps_annotated.vcf" \
        --output-file-format VCF
done

# ------------------------------
# Annotate INDEL variants
# ------------------------------
for vcf in "$indels"/*_PASS_indels.vcf; do
    base=$(basename "$vcf" _PASS_indels.vcf)
    gatk Funcotator \
        --variant "$vcf" \
        --reference "$ref" \
        --ref-version hg38 \
        --data-sources-path "$FUNCOTATOR_DATASOURCES" \
        --output "${indels}/${base}_PASS_indels_annotated.vcf" \
        --output-file-format VCF
done


# =====================================================
# (Optional) STEP 10: Convert Annotated VCF → Table
# =====================================================
# GATK VariantsToTable:
#   - Extracts key fields from VCF into tabular format
#   - Useful for summaries, downstream filtering, visualization
#
# Example fields:
#   - AC: Allele count
#   - AN: Allele number
#   - DP: Depth of coverage
#   - AF: Allele frequency
#   - FUNCOTATION: Functional annotations
# =====================================================

echo "STEP 10: Extracting annotations into table..."

for vcf in "$snps"/*_PASS_snps_annotated.vcf; do
    base=$(basename "$vcf" _PASS_snps_annotated.vcf)
    gatk VariantsToTable \
        -V "$vcf" \
        -F AC -F AN -F DP -F AF -F FUNCOTATION \
        -O "${results}/${base}_annotated_snps.table"
done

for vcf in "$indels"/*_PASS_indels_annotated.vcf; do
    base=$(basename "$vcf" _PASS_indels_annotated.vcf)
    gatk VariantsToTable \
        -V "$vcf" \
        -F AC -F AN -F DP -F AF -F FUNCOTATION \
        -O "${results}/${base}_annotated_indels.table"
done

echo "Pipeline completed successfully!"

