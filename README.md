# SpatialMultiOmics — Spatial Multi-Omics Integration

**Pitch:** Jointly analyze spatial transcriptomics (Visium/MERFISH) + spatial proteomics (CODEX/MIBI)
to map cell-type × protein expression at single-cell resolution in tissue microenvironments.

**Gap:** No claw4s tool integrates spatial proteomics with spatial transcriptomics. Existing tools
handle each modality separately but not their joint deconvolution.

**Method:** NMF-based factor decomposition on combined spot-level expression matrices,
with Wasserstein-based cell-type matching across modalities.

**Deliverable:** Cell-type map × protein expression heatmap, shared cell-type labels across
both modalities, niche composition table.
