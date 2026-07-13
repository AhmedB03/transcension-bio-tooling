# Transcension Labs: Core Structural Bioinformatics Workflows

A repository of high-velocity computational biology pipelines developed by Transcension Labs to analyze cross-species genetic sequence variants and execute 3D structural protein inference.

## Pipeline Overview

This infrastructure is designed to translate extreme longevity and high-fidelity DNA master-repair mechanisms from long-lived fauna into platforms for human cellular resilience.

## Core Modules

- **Phase 1 (`cirbp_variant_pipeline.py`):** Automated programmatic ingestion of cross-species sequence data from NCBI and UniProt. Executes global pairwise sequence alignment via `Bio.Align.PairwiseAligner` utilizing BLOSUM62 matrices, automatically identifying structural variant deltas and generating high-throughput batch arrays.
- **Phase 2 (`phase2_esmfold_structural_pipeline.py`):** A high-throughput 3D structural inference engine communicating with ESMFold Transformer APIs. Built with disk-cached execution loops, automated rate-limit exponential backoff, global $C_\alpha$ backbone superimposition, local window RMSD calculations, and atomic coordinate tracking.

## Technical Stack

- Biopython
- NumPy
- Pandas
- SciPy
- Requests
