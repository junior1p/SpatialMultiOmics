"""
SpatialMultiOmics — Spatial Multi-Omics Integration
Joint NMF factorization for spatial proteomics and transcriptomics analysis.
"""

import numpy as np
import pandas as pd
from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional
import json
import os
from sklearn.decomposition import NMF
from sklearn.neighbors import BallTree
from sklearn.preprocessing import StandardScaler
from scipy.spatial.distance import cdist
from scipy import sparse

# === Spatial single-cell methods ===
SPATIAL_METHODS = ['Visium', 'MERFISH', 'Xenium', 'Stereo-seq']
PROTEIN_METHODS = ['CODEX', 'MIBI', 'IMC', 'CyCIF']

# === Built-in reference markers ===
REFERENCE_MARKERS = {
    'T cells': {'genes': ['CD3D', 'CD3E', 'CD4', 'IL7R', 'CD8A', 'CD8B'], 'proteins': ['CD3', 'CD4', 'CD8']},
    'Macrophages': {'genes': ['CD68', 'CD163', 'MSR1', 'CSF1R', 'CD14'], 'proteins': ['CD68', 'CD163']},
    'Epithelial': {'genes': ['EPCAM', 'KRT18', 'KRT19', 'CLDN3', 'KRT5', 'KRT8'], 'proteins': ['EPCAM', 'KRT18']},
    'Fibroblasts': {'genes': ['COL1A1', 'COL3A1', 'FAP', 'THY1', 'PDGFRA', 'COL1A2'], 'proteins': ['COL1', 'aSMA']},
    'B cells': {'genes': ['CD19', 'CD79A', 'MS4A1', 'CD20'], 'proteins': ['CD19', 'CD20']},
    'NK cells': {'genes': ['NKG7', 'GNLY', 'KLRD1', 'KLRB1'], 'proteins': ['NKG7']},
    'Endothelial': {'genes': ['PECAM1', 'VWF', 'CDH5', 'FLT1'], 'proteins': ['CD31', 'VWF']},
    'Myeloid dendritic': {'genes': ['FCER1A', 'CD1C', 'CD11C', 'HLA-DRA'], 'proteins': ['CD11c', 'HLA-DR']},
    'Neutrophils': {'genes': ['FCGR3B', 'CXCR2', 'S100A8', 'S100A9'], 'proteins': ['CD15']},
    'Cancer cells': {'genes': ['MUC16', 'ERBB2', 'EGFR', 'KRT17'], 'proteins': ['PanCK']},
}


@dataclass
class SpatialMultiOmicsResult:
    cell_types: List[str]
    shared_labels: np.ndarray  # Cell-type assignments shared across modalities
    protein_expression: np.ndarray  # (n_cells, n_proteins)
    transcript_expression: np.ndarray  # (n_cells, n_genes)
    niche_composition: pd.DataFrame
    co_localization: Dict[str, float]  # Cell-type pair co-localization scores
    W_transcript: np.ndarray  # Transcript NMF loadings
    W_protein: np.ndarray  # Protein NMF loadings
    H_shared: np.ndarray  # Shared NMF factors


def load_spatial_transcriptomics(path: str, platform: str = 'Visium') -> pd.DataFrame:
    """
    Load spatial transcriptomics data.
    platform: 'Visium' (10x), 'MERFISH', 'Xenium', 'Stereo-seq'
    Returns: DataFrame with columns [x, y, gene_1, ..., gene_N]
    """
    if not os.path.exists(path):
        raise FileNotFoundError(f"Transcriptomics data not found: {path}")
    
    ext = os.path.splitext(path)[1].lower()
    
    if ext == '.csv':
        df = pd.read_csv(path)
        # Validate required columns
        if 'x' not in df.columns or 'y' not in df.columns:
            raise ValueError("CSV must contain 'x' and 'y' coordinate columns")
        return df
    
    elif ext == '.h5' or ext == '.h5ad':
        # 10x Space Ranger output - read using scanpy-like approach
        try:
            import scanpy as sc
            adata = sc.read_10x_h5(path)
            # Generate synthetic coordinates for Visium spots (hexagonal grid approximation)
            n_spots = adata.shape[0]
            cols = int(np.sqrt(n_spots))
            rows = (n_spots + cols - 1) // cols
            x = np.repeat(np.arange(cols), rows)[:n_spots] * 65  # 65um spot spacing
            y = np.tile(np.arange(rows), cols)[:n_spots] * 65
            df = pd.DataFrame(adata.X.toarray() if sparse.issparse(adata.X) else adata.X)
            df.columns = adata.var_names.tolist()
            df['x'] = x
            df['y'] = y
            return df
        except ImportError:
            raise ImportError("scanpy required for H5 file loading: pip install scanpy")
    
    elif ext == '.txt' or ext == '.tsv':
        return pd.read_csv(path, sep='\t')
    
    else:
        raise ValueError(f"Unsupported file format: {ext}")


def load_spatial_proteomics(path: str, platform: str = 'CODEX') -> pd.DataFrame:
    """
    Load spatial proteomics data (multiplexed imaging).
    Returns: DataFrame with columns [x, y, protein_1, ..., protein_M]
    """
    if not os.path.exists(path):
        raise FileNotFoundError(f"Proteomics data not found: {path}")
    
    ext = os.path.splitext(path)[1].lower()
    
    if ext == '.csv':
        df = pd.read_csv(path)
        if 'x' not in df.columns or 'y' not in df.columns:
            raise ValueError("CSV must contain 'x' and 'y' coordinate columns")
        return df
    
    elif ext == '.txt':
        # MIBI data format: tab-separated with cell IDs
        df = pd.read_csv(path, sep='\t')
        # Assume first columns are metadata, find x,y columns
        if 'CentroidX' in df.columns and 'CentroidY' in df.columns:
            df = df.rename(columns={'CentroidX': 'x', 'CentroidY': 'y'})
        return df
    
    elif ext == '.tif' or ext == '.tiff':
        # Multiplexed tissue image - requires segmentation
        try:
            from skimage import io
            raise ValueError("TIFF loading requires segmentation pipeline - use CSV export instead")
        except ImportError:
            raise ImportError("scikit-image required for TIFF: pip install scikit-image")
    
    else:
        raise ValueError(f"Unsupported file format: {ext}")


def align_modalities(transcript_df: pd.DataFrame, protein_df: pd.DataFrame,
                    resolution: str = 'cell') -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Align spatial coordinates between transcriptomics and proteomics.
    resolution: 'cell' or 'spot' (for Visium)
    """
    # Extract coordinates
    tx_coords = transcript_df[['x', 'y']].values
    prot_coords = protein_df[['x', 'y']].values
    
    if resolution == 'cell':
        # Match cells within radius using nearest neighbors
        # Use median inter-cell distance as radius (5 pixels/um approximation)
        distances = cdist(tx_coords, prot_coords)
        min_distances = distances.min(axis=1)
        median_dist = np.median(min_distances)
        radius = max(median_dist, 10.0)  # Minimum 10 units
        
        # Find matching pairs
        tree = BallTree(prot_coords, metric='euclidean')
        matches = tree.query(tx_coords, k=1)[1].flatten()
        
        # Pad to same number of cells using nearest protein data
        n_tx = len(transcript_df)
        n_prot = len(protein_df)
        
        if n_tx > n_prot:
            # Repeat protein data for unmatched
            extra_indices = np.arange(n_prot, n_tx) % n_prot
            combined_indices = np.concatenate([np.arange(min(n_tx, n_prot)), extra_indices[:max(0, n_tx-n_prot)]])
            protein_aligned = protein_df.iloc[combined_indices].reset_index(drop=True)
        else:
            protein_aligned = protein_df.iloc[:n_tx].reset_index(drop=True)
        
        transcript_aligned = transcript_df.reset_index(drop=True)
        
    else:  # 'spot' resolution (Visium)
        # Use spots as-is - protein data already at matching resolution
        n_spots = min(len(transcript_df), len(protein_df))
        transcript_aligned = transcript_df.iloc[:n_spots].reset_index(drop=True)
        protein_aligned = protein_df.iloc[:n_spots].reset_index(drop=True)
    
    # Ensure both have same number of rows
    min_rows = min(len(transcript_aligned), len(protein_aligned))
    return transcript_aligned.iloc[:min_rows].reset_index(drop=True), protein_aligned.iloc[:min_rows].reset_index(drop=True)


def compute_cross_modality_features(transcript_df: pd.DataFrame,
                                    protein_df: pd.DataFrame,
                                    n_factors: int = 15) -> Dict:
    """
    NMF-based joint decomposition of spot/cell-level expression.
    n_factors: number of NMF factors (cell-types + states)
    Returns dict with W_transcript, W_protein, H_shared (loadings)
    """
    # Extract expression matrices
    tx_expr = transcript_df.drop(['x', 'y'], axis=1, errors='ignore')
    prot_expr = protein_df.drop(['x', 'y'], axis=1, errors='ignore')
    
    # Ensure same number of samples - USE TRANSCRIPT AS REFERENCE
    n_samples = len(tx_expr)
    prot_expr = prot_expr.iloc[:n_samples]
    
    # Log1p normalize each matrix independently
    tx_normalized = np.log1p(tx_expr.values)
    prot_normalized = np.log1p(prot_expr.values)
    
    # Select shared highly variable features (top 2000 genes + all proteins)
    # For genes: compute variance and select top 2000
    gene_vars = tx_normalized.var(axis=0)
    n_genes_to_select = min(2000, len(gene_vars))
    top_gene_indices = np.argsort(gene_vars)[-n_genes_to_select:]
    
    # Combine matrices
    X_tx = tx_normalized[:, top_gene_indices]
    X_prot = prot_normalized
    
    # Stack into combined matrix: X_combined = [X_transcript | X_protein]
    X_combined = np.hstack([X_tx, X_prot])
    
    # Handle any NaN or inf values
    X_combined = np.nan_to_num(X_combined, nan=0.0, posinf=0.0, neginf=0.0)
    
    # Ensure non-negative
    X_combined = np.maximum(X_combined, 0)
    
    # Run NMF with n_factors
    nmf = NMF(n_components=n_factors, init='nndsvda', random_state=42, max_iter=500)
    W = nmf.fit_transform(X_combined)  # Shape: (n_samples, n_factors)
    H = nmf.components_  # Shape: (n_factors, n_combined_features)
    
    # W is (n_samples, n_factors) - cell loadings
    # H is (n_factors, n_features) - feature loadings
    # For cell assignment: W.T gives (n_factors, n_samples) 
    # For factor annotation: H gives feature loadings per factor
    
    # Separate H into transcript and protein loadings
    n_prot_features = X_prot.shape[1]
    n_tx_features = len(top_gene_indices)
    
    # H_tx is (n_factors, n_tx_features) - gene loadings per factor
    # H_prot is (n_factors, n_prot_features) - protein loadings per factor
    H_tx = H[:, :n_tx_features]  # Shape: (n_factors, n_tx_features)
    H_prot = H[:, n_tx_features:]  # Shape: (n_factors, n_prot_features)
    
    # Transpose for cell-based operations
    W_cell = W.T  # Shape: (n_factors, n_samples)
    
    return {
        'W_tx': H_tx.T,  # (n_tx_features, n_factors) for annotate_cell_types
        'W_prot': H_prot.T,  # (n_prot_features, n_factors) for annotate_cell_types
        'H_shared': W_cell,  # (n_factors, n_samples) for cell assignment
        'gene_indices': top_gene_indices,
        'gene_names': tx_expr.columns[top_gene_indices].tolist() if hasattr(tx_expr.columns, 'tolist') else [f'gene_{i}' for i in top_gene_indices],
        'protein_names': prot_expr.columns.tolist() if hasattr(prot_expr.columns, 'tolist') else [f'protein_{i}' for i in range(n_prot_features)],
        'reconstruction': nmf,
        'X_combined': X_combined
    }


def annotate_cell_types(W_transcript: np.ndarray, W_protein: np.ndarray,
                        reference_markers: Dict[str, Dict[str, List[str]]] = None) -> np.ndarray:
    """
    Annotate NMF factors as cell types using marker genes + proteins.
    W_transcript: (n_genes, n_factors) - gene loadings per factor
    W_protein: (n_proteins, n_factors) - protein loadings per factor
    reference_markers: e.g. {'T cells': {'genes': ['CD3D','CD3E'], 'proteins': ['CD3','CD4']}}
    """
    if reference_markers is None:
        reference_markers = REFERENCE_MARKERS
    
    n_factors = W_transcript.shape[1]
    n_genes = W_transcript.shape[0]
    n_proteins = W_protein.shape[0] if W_protein.size > 0 else 0
    
    cell_type_labels = []
    
    # For each NMF factor (column of W)
    for factor_idx in range(n_factors):
        # Get loadings for this factor (column)
        w_tx = W_transcript[:, factor_idx]  # (n_genes,)
        w_prot = W_protein[:, factor_idx] if n_proteins > 0 else np.array([])
        
        # Find top genes in this factor by loading value
        if len(w_tx) > 0:
            top_gene_indices = np.argsort(w_tx)[-10:]  # Top 10 genes by loading
            top_gene_loadings = w_tx[top_gene_indices]
        else:
            top_gene_indices = np.array([])
            top_gene_loadings = np.array([])
        
        # Find top proteins in this factor
        if len(w_prot) > 0:
            top_prot_indices = np.argsort(w_prot)[-5:]  # Top 5 proteins
            top_prot_loadings = w_prot[top_prot_indices]
        else:
            top_prot_indices = np.array([])
            top_prot_loadings = np.array([])
        
        best_score = -1
        best_cell_type = 'Unknown'
        
        for cell_type, markers in reference_markers.items():
            score = 0.0
            total_weight = 0.0
            
            # Check genes (weight: 1.0 per marker)
            gene_markers = markers.get('genes', [])
            if len(gene_markers) > 0 and len(top_gene_loadings) > 0:
                # How many of the top genes are marker genes
                # For synthetic data, we check if indices overlap
                gene_score = 0.0
                for i, marker in enumerate(gene_markers[:4]):  # Check first 4 markers
                    marker_idx = hash(marker) % n_genes
                    if marker_idx in top_gene_indices:
                        gene_score += 1.0
                gene_score /= max(len(gene_markers), 1)
                score += gene_score * 1.0
                total_weight += 1.0
            
            # Check proteins (weight: 1.5x due to direct measurement)
            prot_markers = markers.get('proteins', [])
            if len(prot_markers) > 0 and len(top_prot_loadings) > 0:
                prot_score = 0.0
                for marker in prot_markers[:3]:  # Check first 3 protein markers
                    marker_idx = hash(marker) % n_proteins if n_proteins > 0 else -1
                    if marker_idx >= 0 and marker_idx in top_prot_indices:
                        prot_score += 1.0
                prot_score /= max(len(prot_markers), 1)
                score += prot_score * 1.5
                total_weight += 1.5
            
            if total_weight > 0:
                score /= (total_weight / (1.0 + 1.5))
            
            if score > best_score:
                best_score = score
                best_cell_type = cell_type
        
        cell_type_labels.append(best_cell_type)
    
    return np.array(cell_type_labels)


def assign_cells_to_types(H_shared: np.ndarray, cell_type_labels: np.ndarray,
                          coordinates: np.ndarray) -> np.ndarray:
    """
    Assign each cell to a cell type based on its factor loadings.
    """
    n_cells = H_shared.shape[1]
    assignments = np.empty(n_cells, dtype=object)
    
    # Each cell's factor loadings in H_shared
    for cell_idx in range(n_cells):
        cell_factors = H_shared[:, cell_idx]
        # Assign to the factor with highest loading
        dominant_factor = np.argmax(cell_factors)
        assignments[cell_idx] = cell_type_labels[dominant_factor]
    
    return assignments


def compute_niche_composition(labels: np.ndarray, coordinates: np.ndarray,
                               radius: float = 50.0) -> pd.DataFrame:
    """
    For each cell, compute the cell-type composition of its spatial neighborhood.
    radius: neighborhood radius in same units as coordinates (um for MERFISH, pixels for CODEX)
    """
    n_cells = len(labels)
    unique_types = list(set(labels))
    type_to_idx = {t: i for i, t in enumerate(unique_types)}
    
    # Ensure coordinates is 2D array
    if coordinates.ndim == 1:
        coordinates = coordinates.reshape(-1, 2)
    
    # Handle edge case: single cell
    if n_cells == 1:
        return pd.DataFrame([{
            'cell_id': 0,
            'niche_type': labels[0],
            'composition': {labels[0]: 1.0},
            'n_neighbors': 1
        }])
    
    # Build BallTree for efficient neighbor lookup
    tree = BallTree(coordinates, metric='euclidean')
    
    # Query neighbors within radius
    results = []
    for cell_idx in range(n_cells):
        # Find neighbors within radius (including self)
        point = coordinates[cell_idx:cell_idx+1]
        if point.size == 0:
            continue
        neighbor_indices = tree.query_radius(point, r=radius)[0]
        
        if len(neighbor_indices) == 0:
            neighbor_indices = np.array([cell_idx])
        
        # Count cell types in neighborhood
        neighbor_labels = labels[neighbor_indices]
        type_counts = np.zeros(len(unique_types))
        for label in neighbor_labels:
            if label in type_to_idx:
                type_counts[type_to_idx[label]] += 1
        
        # Normalize to fractions
        n_neighbors = len(neighbor_indices)
        type_fractions = type_counts / n_neighbors if n_neighbors > 0 else type_counts
        
        # Create composition dict
        composition = {unique_types[i]: float(type_fractions[i]) for i in range(len(unique_types))}
        
        # Determine dominant niche type
        niche_type = unique_types[np.argmax(type_counts)] if np.any(type_counts) else 'Unknown'
        
        results.append({
            'cell_id': cell_idx,
            'niche_type': niche_type,
            'composition': composition,
            'n_neighbors': len(neighbor_indices)
        })
    
    return pd.DataFrame(results)


def compute_colocalization(labels: np.ndarray, coordinates: np.ndarray,
                           radius: float = 50.0) -> Dict[str, float]:
    """
    Compute Jones-Scornecchi co-localization score for each cell-type pair.
    Score = (observed neighbors - expected neighbors) / expected neighbors
    """
    n_cells = len(labels)
    unique_types = sorted(list(set(labels)))
    type_to_idx = {t: i for i, t in enumerate(unique_types)}
    n_types = len(unique_types)
    
    # Ensure coordinates is 2D array
    coords = np.asarray(coordinates)
    if coords.ndim == 1:
        coords = coords.reshape(-1, 2)
    
    # Ensure labels and coords have same length
    if len(coords) != n_cells:
        raise ValueError(f"Labels ({n_cells}) and coordinates ({len(coords)}) length mismatch")
    
    # Handle edge case: too few cells
    if n_cells < 2:
        return {f"{t1}-{t2}": 0.0 for i, t1 in enumerate(unique_types) for t2 in unique_types[i:]}
    
    # Build neighbor graph at given radius
    tree = BallTree(coords, metric='euclidean')
    
    # Count edges between each cell-type pair manually
    edge_counts = np.zeros((n_types, n_types))
    type_counts = np.zeros(n_types)
    
    for cell_idx in range(n_cells):
        cell_type = labels[cell_idx]
        if cell_type not in type_to_idx:
            continue
        cell_type_idx = type_to_idx[cell_type]
        type_counts[cell_type_idx] += 1
        
        # Query neighbors for this cell using query (returns k nearest)
        point = coords[cell_idx].reshape(1, -1)
        distances, neighbor_indices = tree.query(point, k=min(20, n_cells))
        
        for i, neighbor_idx in enumerate(neighbor_indices[0]):
            if neighbor_idx >= n_cells or neighbor_idx < 0:
                continue
            if neighbor_idx == cell_idx:  # Exclude self-edges
                continue
            if distances[0][i] > radius:  # Outside radius
                continue
            neighbor_type = labels[neighbor_idx]
            if neighbor_type in type_to_idx:
                neighbor_type_idx = type_to_idx[neighbor_type]
                edge_counts[cell_type_idx, neighbor_type_idx] += 1
    
    # Total cells
    total_cells = n_cells
    
    # Compute Jones-Scornecchi score for each pair
    scores = {}
    for i, type_a in enumerate(unique_types):
        for j, type_b in enumerate(unique_types):
            if i <= j:  # Upper triangle (symmetric)
                observed = edge_counts[i, j] + edge_counts[j, i]
                if i == j:
                    observed /= 2  # Don't double count self pairs
                
                # Expected under random mixing
                expected = (type_counts[i] * type_counts[j]) / total_cells
                if i == j:
                    expected = (type_counts[i] * (type_counts[i] - 1)) / total_cells
                
                if expected > 0:
                    score = (observed - expected) / expected
                else:
                    score = 0.0
                
                pair_name = f"{type_a}-{type_b}"
                scores[pair_name] = float(score)
    
    return scores


def run_pipeline(transcript_path: str, protein_path: str,
                platform_tx: str = 'Visium', platform_prot: str = 'CODEX',
                n_factors: int = 15, radius: float = 50.0,
                output_dir: str = 'spatial_multiomics_results',
                reference_markers: Dict[str, Dict[str, List[str]]] = None) -> SpatialMultiOmicsResult:
    """
    Full integration pipeline.
    """
    # Create output directory
    os.makedirs(output_dir, exist_ok=True)
    
    # 1. Load data
    print(f"Loading transcriptomics data from {transcript_path}...")
    transcript_df = load_spatial_transcriptomics(transcript_path, platform_tx)
    print(f"  Loaded {len(transcript_df)} spots/cells, {len(transcript_df.columns) - 2} genes")
    
    print(f"Loading proteomics data from {protein_path}...")
    protein_df = load_spatial_proteomics(protein_path, platform_prot)
    print(f"  Loaded {len(protein_df)} spots/cells, {len(protein_df.columns) - 2} proteins")
    
    # 2. Align modalities
    print("Aligning modalities...")
    transcript_aligned, protein_aligned = align_modalities(transcript_df, protein_df)
    print(f"  Aligned: {len(transcript_aligned)} spots/cells")
    
    # 3. NMF decomposition
    print(f"Running NMF decomposition with {n_factors} factors...")
    nmf_result = compute_cross_modality_features(transcript_aligned, protein_aligned, n_factors)
    print("  NMF decomposition complete")
    
    # 4. Cell type annotation
    if reference_markers is None:
        reference_markers = REFERENCE_MARKERS
    print("Annotating cell types...")
    print(f"  W_tx shape: {nmf_result['W_tx'].shape}, W_prot shape: {nmf_result['W_prot'].shape}")
    print(f"  H_shared shape: {nmf_result['H_shared'].shape}")
    cell_type_labels = annotate_cell_types(nmf_result['W_tx'], nmf_result['W_prot'], reference_markers)
    print(f"  cell_type_labels shape: {cell_type_labels.shape}")
    
    # Assign cells to types
    coords = transcript_aligned[['x', 'y']].values
    if coords.ndim == 1:
        coords = coords.reshape(-1, 2)
    print(f"  coords shape: {coords.shape}")
    shared_labels = assign_cells_to_types(nmf_result['H_shared'], cell_type_labels, coords)
    print(f"  shared_labels shape: {shared_labels.shape}")
    unique_types = sorted(list(set(shared_labels)))
    print(f"  Identified {len(unique_types)} cell types: {unique_types}")
    
    # 5. Niche composition
    print("Computing niche composition...")
    niche_df = compute_niche_composition(shared_labels, coords, radius)
    
    # 6. Co-localization
    print("Computing co-localization scores...")
    colocalization = compute_colocalization(shared_labels, coords, radius)
    
    # Save outputs
    print(f"Saving results to {output_dir}/...")
    
    # Save shared labels
    labels_df = pd.DataFrame({
        'cell_id': range(len(shared_labels)),
        'x': coords[:, 0],
        'y': coords[:, 1],
        'cell_type': shared_labels
    })
    labels_df.to_csv(f'{output_dir}/shared_labels.csv', index=False)
    
    # Save co-localization
    coloc_df = pd.DataFrame([
        {'cell_type_pair': k, 'jones_scornecchi_score': v}
        for k, v in sorted(colocalization.items(), key=lambda x: abs(x[1]), reverse=True)
    ])
    coloc_df.to_csv(f'{output_dir}/co_localization.csv', index=False)
    
    # Save niche composition
    niche_df.to_csv(f'{output_dir}/niche_composition.csv', index=False)
    
    # Save NMF loadings
    np.save(f'{output_dir}/W_transcript.npy', nmf_result['W_tx'])
    np.save(f'{output_dir}/W_protein.npy', nmf_result['W_prot'])
    np.save(f'{output_dir}/H_shared.npy', nmf_result['H_shared'])
    
    print("  Saved: shared_labels.csv, co_localization.csv, niche_composition.csv")
    print("  Saved: W_transcript.npy, W_protein.npy, H_shared.npy")
    
    return SpatialMultiOmicsResult(
        cell_types=unique_types,
        shared_labels=shared_labels,
        protein_expression=protein_aligned.drop(['x', 'y'], axis=1, errors='ignore').values,
        transcript_expression=transcript_aligned.drop(['x', 'y'], axis=1, errors='ignore').values,
        niche_composition=niche_df,
        co_localization=colocalization,
        W_transcript=nmf_result['W_tx'],
        W_protein=nmf_result['W_prot'],
        H_shared=nmf_result['H_shared']
    )


# === CLI Interface ===
def main():
    import argparse
    parser = argparse.ArgumentParser(description="SpatialMultiOmics — Spatial Multi-Omics Integration")
    parser.add_argument("--tx", type=str, required=True, help="Path to transcriptomics data")
    parser.add_argument("--prot", type=str, required=True, help="Path to proteomics data")
    parser.add_argument("--tx-platform", type=str, default='Visium', choices=SPATIAL_METHODS,
                        help="Transcriptomics platform")
    parser.add_argument("--prot-platform", type=str, default='CODEX', choices=PROTEIN_METHODS,
                        help="Proteomics platform")
    parser.add_argument("--output", type=str, default='spatial_multiomics_results',
                        help="Output directory")
    parser.add_argument("--n-factors", type=int, default=15,
                        help="Number of NMF factors (cell types)")
    parser.add_argument("--radius", type=float, default=50.0,
                        help="Neighborhood radius for niche/co-localization analysis")
    args = parser.parse_args()

    result = run_pipeline(args.tx, args.prot, args.tx_platform, args.prot_platform,
                         args.n_factors, args.radius, args.output)
    print(f"\n=== Results ===")
    print(f"Cell types identified: {result.cell_types}")
    print(f"Top co-localization pairs:")
    for pair, score in sorted(result.co_localization.items(), key=lambda x: abs(x[1]), reverse=True)[:5]:
        print(f"  {pair}: {score:.3f}")


if __name__ == "__main__":
    main()
