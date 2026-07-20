# CIRBP Comparative Structural Bioinformatics

A personal computational biology project for comparing human and bowhead whale
cold-inducible RNA-binding protein (CIRBP) sequences and exploring
hypothesis-generating structural differences.

The repository combines reproducible sequence retrieval, global alignment,
variant mapping, ESMFold inference, structural confidence analysis, backbone
superimposition, and an interactive Streamlit dashboard.

## Project workflow

### Phase 1: sequence and variant mapping

`cirbp_variant_pipeline.py`:

- retrieves human CIRBP (`UniProt Q14011`) and the bowhead whale sequence
  template (`NCBI YBV31766.1`);
- performs global pairwise alignment with Biopython's `PairwiseAligner` and
  BLOSUM62 scoring;
- reports substitutions and indels with residue-level coordinates; and
- prepares mutation configurations for structure prediction.

### Phase 2: structural prediction and comparison

`phase2_esmfold_structural_pipeline.py`:

- submits wild-type and variant sequences to the ESMFold API;
- caches PDB responses to avoid redundant inference requests;
- extracts global and C-terminal pLDDT confidence scores;
- superimposes matched alpha-carbon backbones; and
- exports global and local RMSD summaries with aligned coordinate matrices.

### Interactive research dashboard

`app.py` renders the sequence deltas, confidence-aware RMSD comparisons, and
locally cached PDB structures. The 3D workspace uses `py3Dmol` through
Streamlit's native iframe renderer and highlights the CIRBP C-terminal region
and residue 151.

## Scientific scope

This is an exploratory software project, not a validated therapeutic platform.
Its outputs are computational hypotheses that require experimental testing.
In particular:

- ESMFold models are predictions, not experimentally determined structures.
- RMSD values in low-pLDDT or intrinsically disordered regions should not be
  interpreted as stable conformational changes.
- Sequence or structural differences do not establish improved DNA repair,
  genome stability, safety, or clinical benefit.
- Nothing in this repository is medical advice or a recommendation for human
  experimentation.

## Installation

Python 3.11 or newer is recommended.

```bash
python -m venv venv
venv\Scripts\activate
python -m pip install -r requirements.txt
```

## Usage

Run the sequence pipeline:

```bash
python cirbp_variant_pipeline.py
```

Run structural inference after Phase 1 has generated its mutation file:

```bash
python phase2_esmfold_structural_pipeline.py
```

Launch the dashboard:

```bash
streamlit run app.py
```

By default, generated artifacts are read from `outputs/`. Set
`TRANSCENSION_DATA_DIR` to use a different artifact directory.

## Generated artifacts

Sequence outputs, request payloads, coordinate matrices, PDB files, and analysis
logs are intentionally excluded from Git. They can be regenerated locally by
running the two pipelines in order.

Expected layout:

```text
outputs/
  phase1_results/
  phase2_results/
    pdb/
```

## Technology

- Biopython
- NumPy
- Pandas
- SciPy
- Requests
- Streamlit
- Plotly
- py3Dmol
