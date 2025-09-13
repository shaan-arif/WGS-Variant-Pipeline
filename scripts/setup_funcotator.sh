#!/bin/bash
set -euo pipefail

# Directory to store Funcotator data (relative to repo root)
FUNCOTATOR_DIR="./supporting_files/funcotator_data"
mkdir -p "$FUNCOTATOR_DIR"

# Download Funcotator data
DATA_URL="https://storage.googleapis.com/gatk-software/gatk-best-practices/funcotator_dataSources.v1.7.20200521g.tar.gz"

echo "Downloading Funcotator data sources..."
wget -P "$FUNCOTATOR_DIR" "$DATA_URL"

echo "Extracting Funcotator data sources..."
tar -xzf "$FUNCOTATOR_DIR/funcotator_dataSources.v1.7.20200521g.tar.gz" -C "$FUNCOTATOR_DIR"

echo "Funcotator setup completed!"

