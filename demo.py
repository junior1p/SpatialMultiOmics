"""
SpatialMultiOmics — Demo with synthetic spatial data.
"""

import numpy as np
import pandas as pd

# Synthetic spatial transcriptomics: 200 cells, 500 genes, coordinates in pixel units
np.random.seed(42)
n_cells = 200
n_genes = 500

# Cell type ground truth: 4 cell types
cell_types = ['T cells', 'Macrophages', 'Epithelial', 'Fibroblasts']
true_labels = np.random.choice(cell_types, n_cells)

# Spatial coordinates: cells distributed in a tissue-like 1000x1000 pixel region
# with realistic clustering by cell type
coordinates = np.zeros((n_cells, 2))
for i, ct in enumerate(cell_types):
    mask = true_labels == ct
    n = mask.sum()
    center = np.random.rand(2) * 800 + 100
    coordinates[mask] = center + np.random.randn(n, 2) * 60

# Gene expression: 4 marker genes per cell type (negative binomial-like)
marker_genes = {
    'T cells': ['CD3D', 'CD3E', 'CD4', 'IL7R'],
    'Macrophages': ['CD68', 'CD163', 'MSR1', 'CSF1R'],
    'Epithelial': ['EPCAM', 'KRT18', 'KRT19', 'CLDN3'],
    'Fibroblasts': ['COL1A1', 'COL3A1', 'FAP', 'THY1'],
}
expression = np.random.negative_binomial(5, 0.5, (n_cells, n_genes))
for i, ct in enumerate(true_labels):
    for j, gene in enumerate(marker_genes[ct]):
        gene_idx = hash(gene) % n_genes
        expression[i, gene_idx] += np.random.poisson(50)

# Synthetic spatial proteomics: same cells, 10 proteins
n_proteins = 10
protein_markers = ['CD3', 'CD4', 'CD8', 'CD68', 'CD163', 'EPCAM', 'KRT18', 'COL1', 'aSMA', 'PD1']
protein_expression = np.random.normal(2, 0.5, (n_cells, n_proteins))
for i, ct in enumerate(true_labels):
    prot_map = {
        'T cells': [0, 1, 2, 0, 0, 0, 0, 0, 0, 1],  # CD3, CD4, CD8 high
        'Macrophages': [0, 0, 0, 1, 1, 0, 0, 0, 0, 0],  # CD68, CD163 high
        'Epithelial': [0, 0, 0, 0, 0, 1, 1, 0, 0, 0],  # EPCAM, KRT18 high
        'Fibroblasts': [0, 0, 0, 0, 0, 0, 0, 1, 1, 0],  # COL1, aSMA high
    }
    for j, val in enumerate(prot_map[ct]):
        if val:
            protein_expression[i, j] += np.random.poisson(4)

# Save synthetic data
tx_df = pd.DataFrame(expression, columns=[f'gene_{i}' for i in range(n_genes)])
tx_df['x'] = coordinates[:, 0]
tx_df['y'] = coordinates[:, 1]
tx_df.to_csv('/tmp/synthetic_transcriptomics.csv', index=False)

prot_df = pd.DataFrame(protein_expression, columns=protein_markers)
prot_df['x'] = coordinates[:, 0]
prot_df['y'] = coordinates[:, 1]
prot_df.to_csv('/tmp/synthetic_proteomics.csv', index=False)

print("=== SpatialMultiOmics Demo ===")
print(f"Synthetic data: {n_cells} cells, {n_genes} genes, {n_proteins} proteins")
print(f"Cell types: {cell_types}")
print(f"Spatial extent: {coordinates.min():.0f} to {coordinates.max():.0f} pixels")
print(f"Marker genes per cell type: {4} genes × {len(cell_types)} types = {4*len(cell_types)} total")
print("\n=== Expected Outputs ===")
print("1. shared_labels.csv — cell-type assignment per cell")
print("2. co_localization.csv — Jones-Scornecchi scores for each cell-type pair")
print("3. niche_composition.csv — neighborhood composition per cell")
print("4. nmf_factors.png — UMAP of NMF factors colored by cell type")
print("5. spatial_map.png — tissue map with cells colored by cell type")
print("\nNote: Full implementation requires sklearn.decomposition.NMF and scipy.spatial.")
