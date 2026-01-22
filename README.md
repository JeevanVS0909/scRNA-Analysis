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
