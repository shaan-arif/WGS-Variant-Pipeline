# WGS-VariantPipeline
A Bash-based workflow for variant calling and annotation from whole-genome sequencing data

## Introduction
This repository contains a bash-based pipeline for germline variant calling and annotation from human whole-genome sequencing (WGS) data. This pipeline is based on based on GATK4 Best Practices.The workflow automates essential steps including quality control, read alignment, variant discovery, and functional annotation of genomic variants. Designed for reproducibility and scalability, the pipeline integrates widely used tools (e.g., BWA, SAMtools, GATK) to streamline the analysis from raw FASTQ reads to annotated variant datasets. It provides a flexible framework for researchers working on population genomics, medical genomics, or evolutionary studies.


## Features
- Automates WGS analysis from raw FASTQ to annotated variants

- Includes QC, alignment, variant calling, and annotation

- Uses standard tools (BWA, SAMtools, GATK)

---

## 📂 Repository Structure

```
WGS_analysis/
│
├── data/                # Raw input data (FASTQ, SRA, or download links)
│   ├── raw_reads/
│   └── recal_table/
│
├── output/              
│   ├── aligned_reads/   # BAM files after alignment
│   ├── dedup_reads/     # Post-duplicate removal + BQSR BAMs
│   ├── qc/              # FastQC + MultiQC reports
│   ├── results/         # Raw + filtered + annotated variants
│   │   ├── snps/
│   │   └── indels/
│
├── scripts/
│   └── variant_calling.sh   # Main pipeline script
│
└── supporting_files/    # Reference genome, indexes, dbSNP, Funcotator data
```

---

## ⚙️ Requirements

* Conda (recommended)
* Linux environment (tested on Ubuntu 20.04)
* ≥ 8 CPU cores and ≥ 32 GB RAM (per sample for WGS)
* Tools:

  * **BWA**
  * **SAMtools**
  * **GATK 4**
  * **FastQC**
  * **MultiQC**
  * **SRA Toolkit** (optional if downloading SRA reads)
  * **wget**, **gzip**, **xdg-open** (for downloading resources and reports)

---

## 🐍 Create Conda Environment

You can install all dependencies into an isolated environment:

```bash
# Create environment
conda create -n wgs_pipeline -y python=3.10

# Activate environment
conda activate wgs_pipeline

# Install tools
conda install -c bioconda -c conda-forge \
    bwa \
    samtools \
    gatk4 \
    fastqc \
    multiqc \
    sra-tools \
    wget
```

Confirm installations:

```bash
bwa --version
samtools --version
gatk --version
fastqc --version
multiqc --version
```

---

## 📥 Input Data Preparation

The pipeline accepts raw paired-end FASTQ reads. You can provide input in **three ways**:

1. Place FASTQ files in `data/raw_reads/`:

   ```
   Sample1_1.fastq.gz, Sample1_2.fastq.gz
   Sample2_1.fastq.gz, Sample2_2.fastq.gz
   ```
2. Provide `samples_links.txt` with FTP/HTTP links (will auto-download).
3. Provide `sra_ids.txt` with SRA accession numbers (requires SRA Toolkit).

---

## 🔬 Reference Genome and Known Sites

The script will automatically:

* Download and index **hg38 reference genome** (FASTA, BWA index, SAMtools index, GATK dict).
* Download **dbSNP known sites** for BQSR.

Ensure adequate storage: \~5–10 GB for reference files.

---

## 🛠️ Funcotator Setup

Funcotator is required for functional annotation of variants. The pipeline needs the corresponding data sources to annotate variants.

- Ensure gatk4 is installed

The gatk4 installed in your wgs_pipeline environment includes Funcotator:

```
conda activate wgs_pipeline
gatk --version
```
- Download Funcotator Data Sources

Run the provided helper script from the root of the cloned repository:

```
bash scripts/setup_funcotator.sh
```

By default, the data sources will be downloaded to:

```
./supporting_files/funcotator_data/
```

Once downloaded, variant_calling.sh automatically detects this path.
---

## ▶️ Running the Pipeline

Make the script executable:

```bash
chmod +x scripts/variant_calling.sh
```

Run:

```bash
./scripts/variant_calling.sh
```

---

## 📊 Pipeline Workflow

The pipeline runs in **10 steps**:

1. **Input Data Prep** → Reads are located/downloaded (local, links, or SRA).
2. **Reference Setup** → hg38 reference genome and dbSNP are downloaded + indexed.
3. **QC** → FastQC on raw reads + MultiQC summary.
4. **Alignment** → BWA-MEM → sorted BAMs.
5. **Mark Duplicates** → Remove PCR/optical duplicates (MarkDuplicatesSpark).
6. **BQSR** → Base quality recalibration with dbSNP.
7. **Alignment Metrics** → Collect coverage, insert sizes, alignment stats.
8. **Variant Calling** → HaplotypeCaller → Raw SNPs + INDELs VCFs.
9. **Variant Filtering** → Hard filters (QD, FS, MQ, etc. + genotype filters GQ < 20, DP < 10).
10. **Select PASS Variants** → Keep only high-confidence SNPs/INDELs.
11. **Annotation** → Funcotator annotates variants with gene and functional impact.
12. **Convert to Table** → Key fields extracted for downstream analysis.

---

## 📝 Example Output

* QC reports → `output/qc/multiqc_report.html`
* BAM files → `output/dedup_reads/`
* Raw VCFs → `output/results/`
* Filtered VCFs → `output/results/snps/` and `indels/`
* Annotated VCFs → `output/results/*_annotated.vcf`
* Annotation tables → `output/results/*_annotated_*.table`

---

## 🧩 Notes

* For **>30 samples**, use **VQSR** instead of hard filters.
* Update `--data-sources-path` in **Step 9 (Funcotator)** to the actual location of downloaded Funcotator data sources.
* Supports hg38 (default) but can be adapted for other references.

---

## 📚 References

* [GATK Best Practices for Germline Short Variant Discovery](https://gatk.broadinstitute.org/hc/en-us/articles/360035535932)
* Funcotator Documentation
* MultiQC Documentation

