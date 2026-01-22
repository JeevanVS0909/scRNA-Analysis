# === Base Python Environment ===
FROM python:3.10-slim

ENV DEBIAN_FRONTEND=noninteractive

# === Install system dependencies ===
RUN apt-get update && apt-get install -y \
    curl unzip samtools bcftools git perl wget \
    build-essential zlib1g-dev libssl-dev libhdf5-dev \
    libglib2.0-0 libsm6 libxext6 libxrender-dev \
    libdbi-perl libdbd-mysql-perl libjson-perl libwww-perl \
    libxml-simple-perl libdigest-md5-perl libglpk-dev libgmp-dev \
    libxml2-dev file python3-dev python3-pip python3-venv \
    && rm -rf /var/lib/apt/lists/*

# === Set working directory and copy all files ===
WORKDIR /app
COPY . /app

# === Install Python dependencies ===
RUN pip install --no-cache-dir \
    scanpy anndata matplotlib seaborn pandas numpy \
    scikit-learn pysam h5py jinja2 igraph leidenalg \
    gseapy plotly scvi-tools torch torchvision celltypist

# === Optional: Install VEP ===
WORKDIR /app/ensembl-vep-release-110
RUN perl INSTALL.pl --AUTO a --NO_HTSLIB || echo "Skipping VEP install (if not needed)"

# === Add VEP to PATH globally ===
RUN ln -sf /app/ensembl-vep-release-110/vep /usr/local/bin/vep

# === Reset working directory to app root ===
WORKDIR /app

# === Default command to run pipeline ===
CMD ["python", "pipeline.py"]
