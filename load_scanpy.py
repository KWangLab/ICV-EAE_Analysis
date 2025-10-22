#!/usr/bin/env python3
"""
Load converted Seurat data into scanpy
This script loads the sparse matrix files exported from R into an AnnData object
"""

import scanpy as sc
import pandas as pd
import numpy as np
import scipy.io
from scipy.sparse import csr_matrix
import os

# Set scanpy settings
sc.settings.verbosity = 3
sc.settings.set_figure_params(dpi=80, facecolor='white')

print("Loading exported Seurat data into scanpy...")

# Load sparse matrix files
print("Loading sparse count matrix...")
counts_mtx = scipy.io.mmread("counts.mtx").T.tocsr()  # Transpose and convert to CSR format

# Load gene names
print("Loading gene names...")
with open("genes.txt", "r") as f:
    gene_names = [line.strip() for line in f]

# Load cell barcodes
print("Loading cell barcodes...")
with open("barcodes.txt", "r") as f:
    cell_barcodes = [line.strip() for line in f]

print(f"Matrix dimensions: {counts_mtx.shape[0]} cells x {counts_mtx.shape[1]} genes")

# Create AnnData object
print("Creating AnnData object...")
adata = sc.AnnData(X=counts_mtx)
adata.var_names = gene_names
adata.obs_names = cell_barcodes

# Load metadata
print("Loading metadata...")
metadata = pd.read_csv("metadata.csv", index_col=0)
adata.obs = metadata

print("AnnData object created successfully!")
print(adata)

print("\nCell metadata columns:")
print(adata.obs.columns.tolist())

# Check for and load dimensionality reductions
embeddings_loaded = []

# Load Cell Ranger analysis coordinates
analysis_base_path = os.path.join("Aggregated", "outs", "count", "analysis")

# Load tSNE from Cell Ranger analysis
tsne_path = os.path.join(analysis_base_path, "tsne", "gene_expression_2_components", "projection.csv")
if os.path.exists(tsne_path):
    print("\nLoading tSNE coordinates from Cell Ranger analysis...")
    tsne_coords = pd.read_csv(tsne_path)
    # Match cell barcodes with AnnData object
    tsne_coords = tsne_coords.set_index('Barcode').reindex(adata.obs_names)
    adata.obsm["X_tsne"] = tsne_coords[['TSNE-1', 'TSNE-2']].values
    embeddings_loaded.append("tSNE")
elif os.path.exists("tsne.csv"):
    print("Loading tSNE coordinates...")
    tsne_coords = pd.read_csv("tsne.csv", index_col=0)
    adata.obsm["X_tsne"] = tsne_coords.values
    embeddings_loaded.append("tSNE")

# Load UMAP from Cell Ranger analysis
umap_path = os.path.join(analysis_base_path, "umap", "gene_expression_2_components", "projection.csv")
if os.path.exists(umap_path):
    print("Loading UMAP coordinates from Cell Ranger analysis...")
    umap_coords = pd.read_csv(umap_path)
    # Match cell barcodes with AnnData object
    umap_coords = umap_coords.set_index('Barcode').reindex(adata.obs_names)
    adata.obsm["X_umap"] = umap_coords[['UMAP-1', 'UMAP-2']].values
    embeddings_loaded.append("UMAP")
elif os.path.exists("umap.csv"):
    print("Loading UMAP coordinates...")
    umap_coords = pd.read_csv("umap.csv", index_col=0)
    adata.obsm["X_umap"] = umap_coords.values
    embeddings_loaded.append("UMAP")

# Load clusters from Cell Ranger analysis
clusters_path = os.path.join(analysis_base_path, "clustering", "gene_expression_graphclust", "clusters.csv")
if os.path.exists(clusters_path):
    print("Loading cluster assignments from Cell Ranger analysis...")
    clusters = pd.read_csv(clusters_path)
    # Match cell barcodes with AnnData object
    clusters = clusters.set_index('Barcode').reindex(adata.obs_names)
    adata.obs['graphclust'] = clusters['Cluster'].values
    print("Added Cell Ranger clusters as 'graphclust' column")

if os.path.exists("pca.csv"):
    print("Loading PCA coordinates...")
    pca_coords = pd.read_csv("pca.csv", index_col=0)
    adata.obsm["X_pca"] = pca_coords.values
    embeddings_loaded.append("PCA")

if embeddings_loaded:
    print(f"Loaded embeddings: {', '.join(embeddings_loaded)}")
else:
    print("No dimensionality reduction coordinates found.")

print("\nAvailable embeddings:")
print(list(adata.obsm.keys()))

# Save the AnnData object
print("\nSaving AnnData object...")
adata.write("converted_seurat_object.h5ad")
print("AnnData object saved as 'converted_seurat_object.h5ad'")

# Show some basic information
print(f"\nSummary:")
print(f"- {adata.n_obs} cells")
print(f"- {adata.n_vars} genes")
print(f"- Metadata columns: {len(adata.obs.columns)}")
print(f"- Embeddings: {len(adata.obsm.keys())}")

print("\nFirst few cells metadata:")
print(adata.obs.head())

print("\nData successfully loaded into scanpy!")
