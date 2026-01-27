# AI-Enhanced scRNA-seq & Spatial Transcriptomics Pipeline

## Overview

This is a comprehensive **single-cell RNA-seq and spatial transcriptomics pipeline** for lung cancer. It integrates AI modules (scVI, CellTypist), QC, normalization, clustering, differential gene expression, CNV simulation, variant calling, pathway enrichment, GRN inference, and produces a detailed **HTML report**.  
Designed to be **reproducible and Docker-ready**, with all reference and raw data excluded from GitHub via `.gitignore`.

**Key Features**

- Preprocessing & QC (filtering, mitochondrial content, gene filtering)
- Normalization, scaling, and highly variable gene selection
- AI-based latent representation using **scVI**
- Cell type annotation with **CellTypist**
- Differential gene expression analysis per cluster
- CNV simulation and visualization
- Variant calling using BAM/FASTA
- Pathway enrichment (KEGG & GO) via GSEApy
- Gene Regulatory Network (GRN) inference using GraphicalLassoCV
- Subtype, EMT, and pseudotime analysis
- Automated HTML report and CSV exports
- Dockerized for reproducibility

---

## Folder Structure

├── data/ # Input data (FASTQ, matrices, reference genomes)
├── scripts/ # Pipeline Python scripts
├── results/ # Final CSV outputs
├── diff_results/ # Differential expression results
├── cnv_results/ # CNV simulation results
├── vcf_results/ # Variant calling outputs
├── enrichment_results/ # Pathway enrichment results
├── grn_results/ # Gene regulatory network outputs
├── figures/ # UMAP, cluster, and CNV plots
├── templates/ # HTML report templates
├── .gitignore
├── Dockerfile
├── environment.yml
├── README.md


**🔬 Complete Workflow Overview**

Raw FASTQ Files
   ↓
Read Alignment (external/preprocessing)
   ↓
BAM File
   ↓
10X Feature-Barcode Matrix
   ↓
Quality Control
   ↓
Normalization & HVG Selection
   ↓
AI-based Latent Representation (scVI)
   ↓
Clustering (Leiden) & UMAP
   ↓
Cell Type Annotation (CellTypist)
   ↓
Differential Gene Expression
   ↓
CNV Simulation
   ↓
Variant Calling (Samtools + BCFtools)
   ↓
Pathway Enrichment (GO / KEGG)
   ↓
Subtype / EMT / Pseudotime
   ↓
Gene Regulatory Network Inference
   ↓
Automated HTML Report

**📥 Input Data**

🔹 Raw Sequencing Reads (FASTQ)

Paired-end FASTQ files (Illumina format):

data/fastq/sample_R1.fastq.gz
data/fastq/sample_R2.fastq.gz


These files are used for:

Read alignment

BAM generation

Variant calling

⚠️ Alignment (FASTQ → BAM) is assumed to be performed prior to scRNA-seq matrix generation, or via an external workflow (e.g., Cell Ranger / STARsolo).

🔹 scRNA-seq Expression Matrix (10X Genomics)
data/filtered_feature_bc_matrix/


Contains:

barcodes.tsv.gz

features.tsv.gz

matrix.mtx.gz

Used directly by Scanpy.

🔹 Reference Genome

GRCh38.p14

data/GCF_000001405.40_GRCh38.p14_genomic.fna

🔹 BAM File (for Variant Calling)
data/reads.bam


Generated from FASTQ alignment and used for:

Variant calling with Samtools + BCFtools

**⚙️ Software Requirements**
🔹 Operating System

Linux (Ubuntu 20.04+ recommended)

macOS supported

🔹 Core Tools & Libraries
| Tool         | Purpose                |
| ------------ | ---------------------- |
| Python ≥ 3.9 | Pipeline execution     |
| Scanpy       | scRNA-seq analysis     |
| scVI-tools   | AI latent modeling     |
| CellTypist   | Cell type annotation   |
| Samtools     | BAM processing         |
| BCFtools     | Variant calling        |
| pysam        | BAM handling           |
| gseapy       | GO / KEGG enrichment   |
| scikit-learn | GRN inference          |
| NetworkX     | Graph construction     |
| Jinja2       | HTML report generation |


🔹 Python Installation
pip install scanpy scvi-tools celltypist gseapy pysam \
            networkx scikit-learn jinja2 pandas numpy

**🐳 Running the Pipeline (Docker)**

If you already have the Docker image built:

docker run --rm \
  -v $(pwd):/workdir \
  <your-docker-image-name>

The pipeline:

Automatically skips completed steps

Logs execution to pipeline.log

Saves intermediate .h5ad files

Generates figures, CSVs, and an HTML report

**🧠 AI-Enhanced Components**
🔹 scVI

Deep generative model

Noise correction

Robust latent embedding

🔹 CellTypist

Automatic cell type annotation

Immune and pan-tissue models supported

**📊 Downstream Analyses**

Differential gene expression (cluster-wise)

CNV profile simulation (chromosome-level)

Variant calling from BAM

GO & KEGG enrichment

EMT scoring

Pseudotime inference

Gene regulatory network inference

**📑 HTML Report**

Automatically generated:

final_report.html


Includes:

UMAP visualizations

Marker genes

Pathway enrichment summaries

Timestamped reproducibility metadata

⚠️ Important Notes

FASTQ → BAM alignment is not performed inside this script

CNV, subtype, EMT, and pseudotime are simulated placeholders

Intended for research and method development

**🧩 Use Cases**

Cancer single-cell transcriptomics

Tumor heterogeneity analysis

Biomarker discovery

AI-driven scRNA-seq analysis

Network biology
