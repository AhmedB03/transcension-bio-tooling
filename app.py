"""CIRBP Comparative Structure Explorer — interactive research dashboard.

Run locally from the repository root with ``streamlit run app.py``. By default,
the app reads private Phase 1 and Phase 2 artifacts from ``outputs/``. Set
``TRANSCENSION_DATA_DIR`` to point at another artifact root.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Any, Final

import pandas as pd
import plotly.graph_objects as go
import streamlit as st


APP_ROOT: Final = Path(__file__).resolve().parent
DATA_ROOT: Final = Path(
    os.environ.get("TRANSCENSION_DATA_DIR", APP_ROOT / "outputs")
).expanduser()
PHASE1_CSV: Final = DATA_ROOT / "phase1_results" / "cirbp_variants.csv"
PHASE2_CSV: Final = DATA_ROOT / "phase2_results" / "phase2_structural_analysis.csv"
PHASE2_PDB_DIR: Final = DATA_ROOT / "phase2_results" / "pdb"

RUN_DATE: Final = "2026-07-13"
PROGRAM_NAME: Final = "CIRBP [Balaena mysticetus → Homo sapiens]"
PLDDT_CONFIDENCE_BOUNDARY: Final = 70.0
VIEWER_HEIGHT: Final = 520

COLORS: Final = {
    "background": "#071014",
    "surface": "#0D181E",
    "surface_raised": "#122129",
    "border": "#20343D",
    "text": "#E8F2F4",
    "muted": "#9BB0B6",
    "cyan": "#48D7CC",
    "cyan_dim": "#2B8E8A",
    "amber": "#F1B85B",
    "red": "#FF7373",
    "blue": "#71A7FF",
}

PHASE1_FALLBACK: Final = pd.DataFrame(
    [
        ("N126S", "N", "S", 1.0, "Conserved"),
        ("S148G", "S", "G", 0.0, "Conserved"),
        ("G150S", "G", "S", 0.0, "Conserved"),
        ("Y151C", "Y", "C", -2.0, "Non-Conserved Hotspot"),
        ("S152G", "S", "G", 0.0, "Conserved"),
    ],
    columns=["Mutation", "Human", "Whale", "BLOSUM62", "Classification"],
)

PHASE2_REQUIRED_COLUMNS: Final = {
    "Model_ID",
    "Mutation_ID",
    "Model_Type",
    "Global_CA_RMSD_Angstrom",
    "Local_140_160_CA_RMSD_Angstrom",
    "Mean_pLDDT_Global",
    "Mean_pLDDT_C_terminal_120_172",
    "Mean_pLDDT_Locus_140_160",
}

MODEL_LABELS: Final = {
    "human_wild_type": "Human wild type",
    "N126S": "N126S single variant",
    "S148G": "S148G single variant",
    "G150S": "G150S single variant",
    "Y151C": "Y151C hotspot",
    "S152G": "S152G single variant",
    "fully_whaleized": "Fully whaleized multi-mutant",
}
MODEL_ORDER: Final = tuple(MODEL_LABELS)


st.set_page_config(
    page_title="CIRBP Comparative Structure Explorer",
    layout="wide",
    initial_sidebar_state="expanded",
)


def inject_theme() -> None:
    """Apply a compact, clinical dark theme using stable Streamlit test IDs."""
    st.markdown(
        f"""
        <style>
        :root {{
            --tl-bg: {COLORS['background']};
            --tl-surface: {COLORS['surface']};
            --tl-surface-raised: {COLORS['surface_raised']};
            --tl-border: {COLORS['border']};
            --tl-text: {COLORS['text']};
            --tl-muted: {COLORS['muted']};
            --tl-cyan: {COLORS['cyan']};
            --tl-amber: {COLORS['amber']};
            --tl-red: {COLORS['red']};
        }}
        html, body, [class*="css"] {{
            font-family: "Fira Sans", "Segoe UI", system-ui, sans-serif;
        }}
        .stApp {{
            background:
                radial-gradient(circle at 82% 3%, rgba(72, 215, 204, 0.07), transparent 28rem),
                var(--tl-bg);
            color: var(--tl-text);
        }}
        [data-testid="stSidebar"] {{
            background: #091419;
            border-right: 1px solid var(--tl-border);
        }}
        [data-testid="stSidebar"] > div:first-child {{ padding-top: 1.5rem; }}
        [data-testid="stMetric"] {{
            min-height: 8.25rem;
            padding: 1.1rem 1.2rem;
            background: linear-gradient(145deg, rgba(18, 33, 41, 0.96), rgba(11, 24, 30, 0.96));
            border: 1px solid var(--tl-border);
            border-radius: 0.65rem;
            box-shadow: 0 12px 28px rgba(0, 0, 0, 0.15);
        }}
        [data-testid="stMetricLabel"] {{
            color: var(--tl-muted);
            letter-spacing: 0.055em;
            text-transform: uppercase;
        }}
        [data-testid="stMetricValue"] {{
            color: var(--tl-text);
            font-family: "Fira Code", "Cascadia Code", monospace;
            font-variant-numeric: tabular-nums;
        }}
        [data-testid="stDataFrame"] {{
            border: 1px solid var(--tl-border);
            border-radius: 0.65rem;
            overflow: hidden;
        }}
        [data-testid="stPlotlyChart"] {{
            padding: 0.4rem;
            background: rgba(13, 24, 30, 0.72);
            border: 1px solid var(--tl-border);
            border-radius: 0.65rem;
        }}
        [data-testid="stCustomComponentV1"],
        [data-testid="stIFrame"] {{
            width: 100% !important;
            overflow: hidden;
            background: linear-gradient(145deg, rgba(13, 24, 30, 0.96), rgba(7, 16, 20, 0.98));
            border: 1px solid var(--tl-border);
            border-radius: 0.65rem;
            box-shadow: inset 0 0 3rem rgba(72, 215, 204, 0.025);
        }}
        [data-testid="stCustomComponentV1"] iframe,
        [data-testid="stIFrame"] iframe {{
            width: 100% !important;
            border: 0 !important;
        }}
        .tl-sidebar-brand {{
            padding: 0.2rem 0 1.1rem;
            border-bottom: 1px solid var(--tl-border);
            margin-bottom: 1.15rem;
        }}
        .tl-sidebar-brand__mark {{
            color: var(--tl-cyan);
            font: 600 0.72rem/1.2 "Fira Code", monospace;
            letter-spacing: 0.15em;
            text-transform: uppercase;
        }}
        .tl-sidebar-brand__name {{
            margin-top: 0.45rem;
            color: var(--tl-text);
            font-size: 1.05rem;
            font-weight: 620;
            line-height: 1.35;
        }}
        .tl-meta {{ display: grid; gap: 0.65rem; margin-top: 0.75rem; }}
        .tl-meta__row {{
            display: grid;
            grid-template-columns: 0.55rem 1fr;
            gap: 0.65rem;
            align-items: start;
            color: var(--tl-muted);
            font-size: 0.79rem;
            line-height: 1.35;
        }}
        .tl-meta__dot {{
            width: 0.48rem;
            height: 0.48rem;
            margin-top: 0.23rem;
            border-radius: 50%;
            background: var(--tl-cyan);
            box-shadow: 0 0 0.8rem rgba(72, 215, 204, 0.45);
        }}
        .tl-meta__label {{
            display: block;
            margin-bottom: 0.1rem;
            color: #789098;
            font: 500 0.66rem/1.2 "Fira Code", monospace;
            letter-spacing: 0.08em;
            text-transform: uppercase;
        }}
        .tl-viewer-legend {{
            display: flex;
            flex-wrap: wrap;
            gap: 0.65rem 1.15rem;
            margin: 0.6rem 0 1rem;
            padding: 0.75rem 0.9rem;
            color: var(--tl-muted);
            background: rgba(13, 24, 30, 0.66);
            border: 1px solid var(--tl-border);
            border-radius: 0.55rem;
            font-size: 0.8rem;
        }}
        .tl-viewer-legend__item {{
            display: inline-flex;
            gap: 0.45rem;
            align-items: center;
        }}
        .tl-viewer-legend__swatch {{
            display: inline-block;
            width: 0.78rem;
            height: 0.78rem;
            border: 1px solid rgba(255, 255, 255, 0.3);
            border-radius: 50%;
        }}
        .tl-structure-stats {{
            display: grid;
            grid-template-columns: repeat(3, minmax(0, 1fr));
            gap: 0.65rem;
            margin: 0.35rem 0 1rem;
        }}
        .tl-structure-stat {{
            padding: 0.75rem 0.85rem;
            background: rgba(18, 33, 41, 0.78);
            border: 1px solid var(--tl-border);
            border-radius: 0.5rem;
        }}
        .tl-structure-stat__label {{
            display: block;
            margin-bottom: 0.25rem;
            color: #789098;
            font: 500 0.64rem/1.2 "Fira Code", monospace;
            letter-spacing: 0.075em;
            text-transform: uppercase;
        }}
        .tl-structure-stat__value {{
            color: var(--tl-text);
            font: 600 0.9rem/1.35 "Fira Code", monospace;
            font-variant-numeric: tabular-nums;
        }}
        .tl-hero {{
            margin: 0.15rem 0 2rem;
            padding: 1.3rem 0 1.55rem;
            border-bottom: 1px solid var(--tl-border);
        }}
        .tl-hero__eyebrow, .tl-section__index, .tl-rec__eyebrow {{
            color: var(--tl-cyan);
            font: 600 0.7rem/1.3 "Fira Code", monospace;
            letter-spacing: 0.14em;
            text-transform: uppercase;
        }}
        .tl-hero h1 {{
            margin: 0.55rem 0 0.45rem;
            color: var(--tl-text);
            font-size: clamp(1.85rem, 4vw, 3.15rem);
            font-weight: 610;
            letter-spacing: -0.035em;
            line-height: 1.08;
        }}
        .tl-hero p {{
            max-width: 54rem;
            margin: 0;
            color: var(--tl-muted);
            font-size: 1rem;
            line-height: 1.65;
        }}
        .tl-section {{ margin: 2.65rem 0 1.15rem; }}
        .tl-section h2 {{
            margin: 0.35rem 0 0.3rem;
            color: var(--tl-text);
            font-size: clamp(1.35rem, 2vw, 1.85rem);
            font-weight: 600;
            letter-spacing: -0.02em;
        }}
        .tl-section p {{
            max-width: 62rem;
            margin: 0;
            color: var(--tl-muted);
            line-height: 1.55;
        }}
        .tl-signal {{
            display: inline-flex;
            align-items: center;
            gap: 0.45rem;
            margin: 0.5rem 0 0.9rem;
            padding: 0.35rem 0.55rem;
            color: var(--tl-amber);
            background: rgba(241, 184, 91, 0.08);
            border: 1px solid rgba(241, 184, 91, 0.3);
            border-radius: 0.3rem;
            font: 500 0.72rem/1.25 "Fira Code", monospace;
            letter-spacing: 0.04em;
        }}
        .tl-rec {{
            padding: clamp(1.2rem, 3vw, 2rem);
            background: linear-gradient(115deg, rgba(72, 215, 204, 0.08), transparent 48%), var(--tl-surface);
            border: 1px solid var(--tl-border);
            border-left: 3px solid var(--tl-cyan);
            border-radius: 0.65rem;
        }}
        .tl-rec h3 {{
            margin: 0.55rem 0 0.75rem;
            color: var(--tl-text);
            font-size: 1.35rem;
            line-height: 1.3;
        }}
        .tl-rec p {{
            max-width: 72rem;
            margin: 0.5rem 0;
            color: #B8C9CD;
            line-height: 1.65;
        }}
        .tl-rec strong {{ color: var(--tl-text); }}
        .tl-rec__gate {{
            margin-top: 1.15rem !important;
            padding-top: 1rem;
            border-top: 1px solid var(--tl-border);
            color: var(--tl-amber) !important;
            font-family: "Fira Code", monospace;
            font-size: 0.8rem;
        }}
        div[data-baseweb="select"] > div {{
            min-height: 2.8rem;
            background: var(--tl-surface-raised);
            border-color: var(--tl-border);
        }}
        :focus-visible {{
            outline: 2px solid var(--tl-cyan) !important;
            outline-offset: 2px !important;
        }}
        footer {{ visibility: hidden; }}
        @media (max-width: 700px) {{
            [data-testid="stMetric"] {{ min-height: 7rem; }}
            .tl-hero {{ margin-bottom: 1.2rem; }}
            .tl-section {{ margin-top: 2rem; }}
        }}
        @media (prefers-reduced-motion: reduce) {{
            *, *::before, *::after {{
                scroll-behavior: auto !important;
                transition-duration: 0.01ms !important;
                animation-duration: 0.01ms !important;
            }}
        }}
        @media (max-width: 640px) {{
            .tl-structure-stats {{ grid-template-columns: 1fr; }}
            .tl-viewer-legend {{ display: grid; grid-template-columns: 1fr; }}
        }}
        </style>
        """,
        unsafe_allow_html=True,
    )


@st.cache_data(show_spinner=False)
def read_csv_cached(path_string: str, modified_ns: int) -> pd.DataFrame:
    """Read a CSV with its modification time included in the cache key."""
    del modified_ns
    return pd.read_csv(path_string)


def read_existing_csv(path: Path) -> pd.DataFrame:
    if not path.is_file():
        raise FileNotFoundError(path)
    return read_csv_cached(str(path), path.stat().st_mtime_ns).copy()


def load_phase1_table() -> tuple[pd.DataFrame, bool]:
    """Load the private Phase 1 matrix or return the verified demo fallback."""
    try:
        frame = read_existing_csv(PHASE1_CSV)
        required = {
            "Variant_ID",
            "Human_Amino_Acid",
            "Whale_Amino_Acid",
            "BLOSUM62_Score",
            "Substitution_Type",
        }
        missing = required - set(frame.columns)
        if missing:
            raise ValueError(f"missing columns: {sorted(missing)}")
        table = frame.rename(
            columns={
                "Variant_ID": "Mutation",
                "Human_Amino_Acid": "Human",
                "Whale_Amino_Acid": "Whale",
                "BLOSUM62_Score": "BLOSUM62",
                "Substitution_Type": "Classification",
            }
        )[["Mutation", "Human", "Whale", "BLOSUM62", "Classification"]]
        table["BLOSUM62"] = pd.to_numeric(table["BLOSUM62"], errors="raise")
        table.loc[table["Mutation"] == "Y151C", "Classification"] = "Non-Conserved Hotspot"
        return table, True
    except (FileNotFoundError, OSError, ValueError, pd.errors.ParserError):
        return PHASE1_FALLBACK.copy(), False


def load_phase2_table() -> pd.DataFrame:
    """Load and validate the structural summary used by both Plotly charts."""
    frame = read_existing_csv(PHASE2_CSV)
    missing = PHASE2_REQUIRED_COLUMNS - set(frame.columns)
    if missing:
        raise ValueError(f"missing required columns: {sorted(missing)}")
    numeric_columns = [
        "Global_CA_RMSD_Angstrom",
        "Local_140_160_CA_RMSD_Angstrom",
        "Mean_pLDDT_Global",
        "Mean_pLDDT_C_terminal_120_172",
        "Mean_pLDDT_Locus_140_160",
    ]
    for column in numeric_columns:
        frame[column] = pd.to_numeric(frame[column], errors="raise")
        if frame[column].isna().any():
            raise ValueError(f"column {column!r} contains null values")
    if frame.empty:
        raise ValueError("the structural summary contains no models")
    if frame["Model_ID"].duplicated().any():
        duplicates = frame.loc[frame["Model_ID"].duplicated(), "Model_ID"].tolist()
        raise ValueError(f"duplicate Model_ID values: {duplicates}")
    return frame


@st.cache_data(show_spinner=False)
def read_pdb_cached(path_string: str, modified_ns: int) -> tuple[str, str, int]:
    """Read and minimally validate one Phase 2 PDB artifact.

    ``modified_ns`` is intentionally unused in the function body; including it
    in the cache key invalidates the cached structure when Phase 2 rewrites the
    PDB. Only direct children of the configured private PDB directory are read.
    """
    del modified_ns
    pdb_root = PHASE2_PDB_DIR.resolve(strict=False)
    pdb_path = Path(path_string).resolve(strict=True)
    if pdb_path.parent != pdb_root:
        raise ValueError("PDB path escapes the configured Phase 2 structure directory")
    if pdb_path.suffix.lower() != ".pdb":
        raise ValueError("structure artifact must use the .pdb extension")
    if pdb_path.stat().st_size > 5_000_000:
        raise ValueError("structure artifact exceeds the 5 MB viewer safety limit")

    pdb_text = pdb_path.read_text(encoding="utf-8")
    atom_lines = [
        line for line in pdb_text.splitlines() if line.startswith(("ATOM  ", "HETATM"))
    ]
    if not atom_lines:
        raise ValueError("structure artifact contains no ATOM or HETATM records")

    chain_ids = sorted({line[21].strip() for line in atom_lines if len(line) >= 26})
    chain_id = "A" if "A" in chain_ids else (chain_ids[0] if chain_ids else "")
    residue_151_present = any(
        line[21].strip() == chain_id
        and line[22:26].strip().lstrip("-").isdigit()
        and int(line[22:26]) == 151
        for line in atom_lines
    )
    if not residue_151_present:
        raise ValueError(f"target residue 151 is absent from chain {chain_id or '[blank]'}")
    return pdb_text, chain_id, len(atom_lines)


def available_pdb_models() -> list[str]:
    """Return available model IDs in deterministic pipeline order."""
    return [
        model_id
        for model_id in MODEL_ORDER
        if (PHASE2_PDB_DIR / f"{model_id}.pdb").is_file()
    ]


def load_pdb_model(model_id: str) -> tuple[str, str, int]:
    """Load a whitelisted model ID and return PDB text, chain ID, and atom count."""
    if model_id not in MODEL_LABELS:
        raise ValueError(f"unsupported structural model: {model_id!r}")
    pdb_path = PHASE2_PDB_DIR / f"{model_id}.pdb"
    stat = pdb_path.stat()
    return read_pdb_cached(str(pdb_path), stat.st_mtime_ns)


def build_molecular_viewer(
    py3dmol: Any,
    pdb_text: str,
    chain_id: str,
    *,
    auto_rotate: bool,
    focus_tail: bool,
) -> Any:
    """Build a dark-mode py3Dmol scene with explicit CIRBP locus encoding."""
    viewer = py3dmol.view(width="100%", height=VIEWER_HEIGHT)
    viewer.addModel(pdb_text, "pdb")
    viewer.setBackgroundColor(COLORS["background"])
    viewer.setViewStyle({"style": "outline", "color": COLORS["border"], "width": 0.08})

    chain_selector = {"chain": chain_id} if chain_id else {}
    tail_selector = {**chain_selector, "resi": "120-172"}
    target_selector = {**chain_selector, "resi": 151}
    target_ca_selector = {**target_selector, "atom": "CA"}

    viewer.setStyle(
        chain_selector,
        {"cartoon": {"color": "#A8BBC2", "opacity": 0.92}},
    )
    viewer.addStyle(
        tail_selector,
        {"cartoon": {"color": "#FF9D3F", "opacity": 1.0}},
    )
    viewer.addStyle(
        target_selector,
        {
            "cartoon": {"color": COLORS["red"]},
            "stick": {"color": COLORS["red"], "radius": 0.23},
        },
    )
    viewer.addStyle(
        target_ca_selector,
        {"sphere": {"color": COLORS["red"], "scale": 0.42}},
    )
    viewer.addResLabels(
        target_selector,
        {
            "font": "Arial",
            "fontSize": 13,
            "fontColor": "#FFFFFF",
            "backgroundColor": "#B91C1C",
            "backgroundOpacity": 0.84,
            "showBackground": True,
        },
    )

    hover_start = """function(atom, viewer) {
        if (!atom.__tlLabel) {
            atom.__tlLabel = viewer.addLabel(
                atom.resn + atom.resi + ' · ' + atom.atom,
                {position: atom, backgroundColor: '#122129',
                 backgroundOpacity: 0.92, fontColor: '#E8F2F4', fontSize: 12}
            );
        }
    }"""
    hover_end = """function(atom, viewer) {
        if (atom.__tlLabel) {
            viewer.removeLabel(atom.__tlLabel);
            delete atom.__tlLabel;
        }
    }"""
    viewer.setHoverable(chain_selector, True, hover_start, hover_end)
    viewer.zoomTo(tail_selector if focus_tail else chain_selector)
    if auto_rotate:
        viewer.spin("y", 0.35)
    return viewer


def model_metrics(frame: pd.DataFrame | None, model_id: str) -> tuple[str, str]:
    """Format selected-model confidence and displacement metrics for the viewer."""
    if frame is None:
        return "n/a", "n/a"
    model_row = frame.loc[frame["Model_ID"] == model_id]
    if model_row.empty:
        return "n/a", "n/a"
    row = model_row.iloc[0]
    plddt = float(row["Mean_pLDDT_Locus_140_160"])
    rmsd = float(row["Local_140_160_CA_RMSD_Angstrom"])
    return f"{plddt:.2f}", f"{rmsd:.3f} Å"


def section_header(index: str, title: str, description: str) -> None:
    st.markdown(
        f"""
        <section class="tl-section">
            <div class="tl-section__index">Section {index}</div>
            <h2>{title}</h2>
            <p>{description}</p>
        </section>
        """,
        unsafe_allow_html=True,
    )


def render_sidebar(phase2_available: bool) -> None:
    with st.sidebar:
        st.markdown(
            """
            <div class="tl-sidebar-brand">
                <div class="tl-sidebar-brand__mark">CIRBP Comparative Bioinformatics</div>
                <div class="tl-sidebar-brand__name">Research Dashboard v1.0</div>
            </div>
            """,
            unsafe_allow_html=True,
        )
        st.selectbox(
            "Target optimization program",
            options=[PROGRAM_NAME],
            index=0,
            help="Select the active cross-species optimization program.",
        )
        st.markdown("#### Pipeline metadata")
        cache_value = "Active" if phase2_available else "Awaiting artifacts"
        cache_color = COLORS["cyan"] if phase2_available else COLORS["amber"]
        st.markdown(
            f"""
            <div class="tl-meta">
                <div class="tl-meta__row">
                    <span class="tl-meta__dot"></span>
                    <span><span class="tl-meta__label">Run date</span>{RUN_DATE}</span>
                </div>
                <div class="tl-meta__row">
                    <span class="tl-meta__dot" style="background:{cache_color}"></span>
                    <span><span class="tl-meta__label">Cache status</span>{cache_value}</span>
                </div>
                <div class="tl-meta__row">
                    <span class="tl-meta__dot"></span>
                    <span><span class="tl-meta__label">Inference backend</span>ESMFold Transformer API</span>
                </div>
            </div>
            """,
            unsafe_allow_html=True,
        )
        st.markdown("---")
        st.caption("Private structural artifacts remain local and are excluded from Git tracking.")


def style_phase1_table(frame: pd.DataFrame) -> pd.io.formats.style.Styler:
    def highlight_hotspot(row: pd.Series) -> list[str]:
        if row["Mutation"] == "Y151C":
            style = "background-color: rgba(255, 115, 115, 0.16); color: #FFE4E4; font-weight: 650;"
            return [style] * len(row)
        return [""] * len(row)

    return (
        frame.style.apply(highlight_hotspot, axis=1)
        .format({"BLOSUM62": "{:+.1f}"})
        .set_properties(subset=["Mutation", "BLOSUM62"], **{"font-family": "monospace"})
    )


def render_phase1() -> None:
    section_header(
        "01",
        "The Evolutionary Delta",
        "Sequence-level differences isolated from the human reference and the verified bowhead CIRBP template.",
    )
    metric_length, metric_identity, metric_variants = st.columns(3)
    metric_length.metric("Total sequence length", "172 aa")
    metric_identity.metric("Sequence identity", "97.09%")
    metric_variants.metric("Detected variants", "5 substitutions", "0 indels")
    table, from_private_artifact = load_phase1_table()
    if not from_private_artifact:
        st.caption("Phase 1 CSV unavailable or invalid; displaying the embedded verified five-variant matrix.")
    st.markdown(
        '<div class="tl-signal">HOTSPOT SIGNAL // Y151C // BLOSUM62 −2.0 // NON-CONSERVED</div>',
        unsafe_allow_html=True,
    )
    st.dataframe(
        style_phase1_table(table),
        width="stretch",
        hide_index=True,
        column_config={
            "Mutation": st.column_config.TextColumn("Mutation", width="small"),
            "Human": st.column_config.TextColumn("Human WT", width="small"),
            "Whale": st.column_config.TextColumn("Bowhead", width="small"),
            "BLOSUM62": st.column_config.NumberColumn("BLOSUM62", format="%+.1f"),
            "Classification": st.column_config.TextColumn("Classification", width="large"),
        },
    )


def clinical_chart_layout(figure: go.Figure, height: int = 460) -> go.Figure:
    figure.update_layout(
        height=height,
        margin=dict(l=42, r=24, t=60, b=58),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color=COLORS["muted"], family="Fira Sans, Segoe UI, sans-serif"),
        title_font=dict(color=COLORS["text"], size=16),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="left", x=0, font=dict(size=11)),
        hoverlabel=dict(bgcolor=COLORS["surface_raised"], bordercolor=COLORS["border"], font_color=COLORS["text"]),
        bargap=0.22,
        bargroupgap=0.08,
    )
    axis_style = dict(
        gridcolor="rgba(42, 67, 77, 0.34)",
        linecolor=COLORS["border"],
        tickfont=dict(color=COLORS["muted"], size=11),
        title_font=dict(color=COLORS["muted"], size=12),
        automargin=True,
    )
    figure.update_xaxes(**axis_style)
    figure.update_yaxes(**axis_style, zerolinecolor=COLORS["border"])
    return figure


def model_display_names(frame: pd.DataFrame) -> pd.Series:
    labels = {"human_wild_type": "Human WT", "fully_whaleized": "Full whale"}
    return frame["Model_ID"].map(labels).fillna(frame["Model_ID"])


def build_rmsd_bar_chart(frame: pd.DataFrame) -> go.Figure:
    labels = model_display_names(frame)
    figure = go.Figure()
    figure.add_trace(
        go.Bar(
            name="Global Cα RMSD",
            x=labels,
            y=frame["Global_CA_RMSD_Angstrom"],
            marker=dict(color=COLORS["cyan_dim"], line=dict(color=COLORS["cyan"], width=1)),
            text=frame["Global_CA_RMSD_Angstrom"].map(lambda value: f"{value:.2f}"),
            textposition="outside",
            cliponaxis=False,
            hovertemplate="%{x}<br>Global RMSD: %{y:.3f} Å<extra></extra>",
        )
    )
    figure.add_trace(
        go.Bar(
            name="Local locus RMSD · 140–160",
            x=labels,
            y=frame["Local_140_160_CA_RMSD_Angstrom"],
            marker=dict(
                color=COLORS["amber"],
                line=dict(color="#FFD792", width=1),
                pattern=dict(shape="/", solidity=0.18),
            ),
            text=frame["Local_140_160_CA_RMSD_Angstrom"].map(lambda value: f"{value:.2f}"),
            textposition="outside",
            cliponaxis=False,
            hovertemplate="%{x}<br>Local RMSD: %{y:.3f} Å<extra></extra>",
        )
    )
    figure.update_layout(
        title="Backbone divergence by model",
        barmode="group",
        yaxis_title="Cα RMSD (Å)",
        xaxis_title=None,
        yaxis_range=[0, max(1.0, float(frame["Local_140_160_CA_RMSD_Angstrom"].max()) * 1.24)],
    )
    return clinical_chart_layout(figure, height=480)


def _scatter_trace(
    figure: go.Figure,
    subset: pd.DataFrame,
    name: str,
    color: str,
    symbol: str,
    size: int,
) -> None:
    if subset.empty:
        return
    figure.add_trace(
        go.Scatter(
            name=name,
            x=subset["Mean_pLDDT_Locus_140_160"],
            y=subset["Local_140_160_CA_RMSD_Angstrom"],
            mode="markers+text",
            text=model_display_names(subset),
            textposition="top center",
            textfont=dict(size=10, color=COLORS["text"]),
            marker=dict(size=size, color=color, symbol=symbol, line=dict(color=COLORS["text"], width=1)),
            customdata=subset[["Mean_pLDDT_Global", "Model_Type"]],
            hovertemplate=(
                "%{text}<br>Locus pLDDT: %{x:.2f}<br>Local RMSD: %{y:.3f} Å"
                "<br>Global pLDDT: %{customdata[0]:.2f}<extra></extra>"
            ),
        )
    )


def build_confidence_scatter(frame: pd.DataFrame) -> go.Figure:
    figure = go.Figure()
    hotspot = frame[frame["Mutation_ID"] == "Y151C"]
    reference = frame[frame["Model_Type"] == "Reference"]
    full_whale = frame[frame["Model_Type"] == "Fully_Whaleized"]
    other_variants = frame[(frame["Model_Type"] == "Single_Variant") & (frame["Mutation_ID"] != "Y151C")]
    _scatter_trace(figure, other_variants, "Single variants", COLORS["cyan"], "diamond", 13)
    _scatter_trace(figure, reference, "Human reference", COLORS["blue"], "circle", 14)
    _scatter_trace(figure, full_whale, "Fully whaleized", COLORS["amber"], "star", 17)
    _scatter_trace(figure, hotspot, "Y151C hotspot", COLORS["red"], "x", 16)
    x_min = min(45.0, float(frame["Mean_pLDDT_Locus_140_160"].min()) - 3.0)
    x_max = max(76.0, float(frame["Mean_pLDDT_Locus_140_160"].max()) + 3.0)
    figure.add_vrect(
        x0=x_min,
        x1=PLDDT_CONFIDENCE_BOUNDARY,
        fillcolor=COLORS["amber"],
        opacity=0.055,
        line_width=0,
        layer="below",
    )
    figure.add_vline(
        x=PLDDT_CONFIDENCE_BOUNDARY,
        line=dict(color=COLORS["amber"], width=1.5, dash="dash"),
        annotation_text="pLDDT 70 boundary",
        annotation_position="top right",
        annotation_font=dict(color=COLORS["amber"], size=10),
    )
    figure.add_annotation(
        x=x_min + 1.0,
        y=float(frame["Local_140_160_CA_RMSD_Angstrom"].max()) * 1.12,
        text="IDR-consistent low-confidence regime",
        showarrow=False,
        xanchor="left",
        font=dict(color=COLORS["amber"], size=10),
    )
    figure.update_layout(
        title="C-terminal confidence boundary",
        xaxis_title="Mean locus pLDDT · residues 140–160",
        yaxis_title="Local Cα RMSD (Å)",
        xaxis_range=[x_min, x_max],
        yaxis_range=[-0.35, max(1.0, float(frame["Local_140_160_CA_RMSD_Angstrom"].max()) * 1.23)],
    )
    return clinical_chart_layout(figure, height=500)


PLOTLY_CONFIG: Final = {
    "displaylogo": False,
    "responsive": True,
    "modeBarButtonsToRemove": ["lasso2d", "select2d"],
}


def render_phase2() -> pd.DataFrame | None:
    section_header(
        "02",
        "3D Geometric Divergence",
        "Global backbone displacement and local C-terminal behavior after Cα superimposition to the human wild-type reference.",
    )
    try:
        frame = load_phase2_table()
    except FileNotFoundError:
        st.warning("Phase 2 structural analysis is unavailable. Generate the private CSV before opening this dashboard.")
        st.code(
            "python phase2_esmfold_structural_pipeline.py\n"
            f"# Expected artifact: {PHASE2_CSV}",
            language="bash",
        )
        return None
    except (OSError, ValueError, pd.errors.ParserError) as exc:
        st.error(f"The Phase 2 CSV failed schema validation. Repair or regenerate it. Detail: {exc}")
        return None
    if len(frame) != 7:
        st.warning(f"Expected 7 structural models; received {len(frame)}. Charts show available data.")
    st.plotly_chart(
        build_rmsd_bar_chart(frame), width="stretch", config=PLOTLY_CONFIG, key="rmsd_grouped_bar"
    )
    st.caption(
        "Grouped bars encode the same models with color and pattern. Local RMSD is measured after global superimposition, preserving locus displacement in the human reference frame."
    )
    st.plotly_chart(
        build_confidence_scatter(frame), width="stretch", config=PLOTLY_CONFIG, key="confidence_scatter"
    )
    st.caption(
        "All modeled loci fall below pLDDT 70, consistent with an intrinsically disordered C-terminal regime. RMSD ranking is a hypothesis-prioritization signal, not proof of a stable conformational state."
    )
    with st.expander("View accessible structural metrics table"):
        display = frame.copy()
        display.insert(0, "Model", model_display_names(display))
        st.dataframe(
            display[
                [
                    "Model",
                    "Global_CA_RMSD_Angstrom",
                    "Local_140_160_CA_RMSD_Angstrom",
                    "Mean_pLDDT_Global",
                    "Mean_pLDDT_Locus_140_160",
                ]
            ],
            width="stretch",
            hide_index=True,
            column_config={
                "Model": "Model",
                "Global_CA_RMSD_Angstrom": st.column_config.NumberColumn("Global RMSD (Å)", format="%.3f"),
                "Local_140_160_CA_RMSD_Angstrom": st.column_config.NumberColumn("Local RMSD (Å)", format="%.3f"),
                "Mean_pLDDT_Global": st.column_config.NumberColumn("Global pLDDT", format="%.2f"),
                "Mean_pLDDT_Locus_140_160": st.column_config.NumberColumn("Locus pLDDT", format="%.2f"),
            },
        )
    return frame


def render_recommendation(frame: pd.DataFrame | None) -> None:
    section_header(
        "03",
        "Candidate Prioritization Log",
        "Confidence-aware interpretation for a possible experimental follow-up.",
    )
    hotspot_local_rmsd = "7.882 Å"
    hotspot_plddt = "56.29"
    if frame is not None:
        hotspot = frame.loc[frame["Mutation_ID"] == "Y151C"]
        if not hotspot.empty:
            hotspot_local_rmsd = f"{float(hotspot.iloc[0]['Local_140_160_CA_RMSD_Angstrom']):.3f} Å"
            hotspot_plddt = f"{float(hotspot.iloc[0]['Mean_pLDDT_Locus_140_160']):.2f}"
    st.markdown(
        f"""
        <div class="tl-rec">
            <div class="tl-rec__eyebrow">Candidate recommendation // validation required</div>
            <h3>Prioritize Y151C within the C-terminal glycine-rich domain</h3>
            <p>
                The C-terminal glycine-/RGG-rich region is compatible with disordered,
                condensate-associated behavior, but a single predicted structure cannot establish
                a stable conformation or mechanism. Within the five evolutionary substitutions,
                <strong>Y151C</strong> is the only non-conserved BLOSUM62 event and produces the
                largest modeled local displacement ({hotspot_local_rmsd}).
            </p>
            <p>
                Treat Y151C as a <strong>candidate for controlled experimental comparison</strong>
                of expression, condensate dynamics, and DNA-repair-associated phenotypes. Its locus
                pLDDT ({hotspot_plddt}) places it in a low-confidence, IDR-consistent regime; this
                result is useful for prioritization only and does not establish function, genome
                stabilization, safety, or clinical benefit.
            </p>
            <p class="tl-rec__gate">
                NEXT GATE // ensemble structure/disorder analysis → LLPS assay → NHEJ/HR reporter → off-target and genome-stability profiling
            </p>
        </div>
        """,
        unsafe_allow_html=True,
    )


def render_structure_model(
    model_id: str,
    py3dmol: Any,
    *,
    auto_rotate: bool,
    focus_tail: bool,
) -> None:
    """Render one validated local Phase 2 model through Streamlit's native iframe."""
    pdb_text, chain_id, atom_count = load_pdb_model(model_id)
    viewer = build_molecular_viewer(
        py3dmol,
        pdb_text,
        chain_id,
        auto_rotate=auto_rotate,
        focus_tail=focus_tail,
    )
    with st.container(key=f"structure_viewer_{model_id}"):
        st.iframe(
            viewer._make_html(),
            width="stretch",
            height=VIEWER_HEIGHT + 12,
            tab_index=0,
        )
    st.caption(
        f"{MODEL_LABELS[model_id]} · chain {chain_id or '[blank]'} · "
        f"{atom_count:,} atoms · drag to rotate · scroll to zoom"
    )


def render_structural_workspace(frame: pd.DataFrame | None) -> None:
    """Render the interactive Phase 2 PDB inspection workspace."""
    section_header(
        "04",
        "Interactive 3D Structural Workspace",
        "Inspect the modeled CIRBP coordinate space, compare variants to the human reference, and isolate the C-terminal engineering locus.",
    )
    model_ids = available_pdb_models()
    if not model_ids:
        st.warning(
            "No Phase 2 PDB structures are available. Run the structural pipeline before opening the 3D workspace."
        )
        st.code(
            "python phase2_esmfold_structural_pipeline.py\n"
            f"# Expected directory: {PHASE2_PDB_DIR}",
            language="bash",
        )
        return

    try:
        import py3Dmol
    except ImportError as exc:
        st.error(
            "The py3Dmol molecular viewer dependency is unavailable. Install the project requirements "
            f"and restart Streamlit. Detail: {exc}"
        )
        st.code("pip install -r requirements.txt", language="bash")
        return

    default_model = "Y151C" if "Y151C" in model_ids else model_ids[0]
    selector_column, comparison_column, motion_column = st.columns([1.7, 1.0, 1.0])
    with selector_column:
        selected_model = st.selectbox(
            "Structural model",
            options=model_ids,
            index=model_ids.index(default_model),
            format_func=lambda model_id: MODEL_LABELS[model_id],
            help="Select one of the PDB structures generated and cached by Phase 2.",
            key="structure_model_selector",
        )
    with comparison_column:
        compare_to_human = st.toggle(
            "Compare with Human WT",
            value=selected_model != "human_wild_type" and "human_wild_type" in model_ids,
            disabled=selected_model == "human_wild_type" or "human_wild_type" not in model_ids,
            help="Render the human reference beside the selected variant using the same visual encoding.",
            key="compare_structure_toggle",
        )
        focus_tail = st.toggle(
            "Focus C-terminal tail",
            value=False,
            help="Center the camera on residues 120–172 instead of the full chain.",
            key="focus_tail_toggle",
        )
    with motion_column:
        auto_rotate = st.toggle(
            "Auto-rotate model",
            value=False,
            help="Enable slow rotation for presentation mode. Leave off when reduced motion is preferred.",
            key="auto_rotate_toggle",
        )
        st.caption("Manual drag, pan, and zoom remain active when auto-rotation is off.")

    locus_plddt, local_rmsd = model_metrics(frame, selected_model)
    st.markdown(
        f"""
        <div class="tl-structure-stats">
            <div class="tl-structure-stat">
                <span class="tl-structure-stat__label">Selected model</span>
                <span class="tl-structure-stat__value">{MODEL_LABELS[selected_model]}</span>
            </div>
            <div class="tl-structure-stat">
                <span class="tl-structure-stat__label">Locus pLDDT · 140–160</span>
                <span class="tl-structure-stat__value">{locus_plddt}</span>
            </div>
            <div class="tl-structure-stat">
                <span class="tl-structure-stat__label">Local Cα RMSD · 140–160</span>
                <span class="tl-structure-stat__value">{local_rmsd}</span>
            </div>
        </div>
        <div class="tl-viewer-legend" aria-label="Molecular viewer color legend">
            <span class="tl-viewer-legend__item">
                <span class="tl-viewer-legend__swatch" style="background:#A8BBC2"></span>
                Core protein · slate
            </span>
            <span class="tl-viewer-legend__item">
                <span class="tl-viewer-legend__swatch" style="background:#FF9D3F"></span>
                C-terminal tail · residues 120–172 · orange
            </span>
            <span class="tl-viewer-legend__item">
                <span class="tl-viewer-legend__swatch" style="background:{COLORS['red']}"></span>
                Engineering target · residue 151 · red sphere/sticks
            </span>
        </div>
        """,
        unsafe_allow_html=True,
    )

    try:
        if compare_to_human:
            reference_column, variant_column = st.columns(2)
            with reference_column:
                st.markdown("#### Human wild type")
                render_structure_model(
                    "human_wild_type",
                    py3Dmol,
                    auto_rotate=auto_rotate,
                    focus_tail=focus_tail,
                )
            with variant_column:
                st.markdown(f"#### {MODEL_LABELS[selected_model]}")
                render_structure_model(
                    selected_model,
                    py3Dmol,
                    auto_rotate=auto_rotate,
                    focus_tail=focus_tail,
                )
        else:
            render_structure_model(
                selected_model,
                py3Dmol,
                auto_rotate=auto_rotate,
                focus_tail=focus_tail,
            )
    except (FileNotFoundError, OSError, ValueError, UnicodeError) as exc:
        st.error(f"The selected PDB could not be rendered. Regenerate or repair the artifact. Detail: {exc}")
        return

    st.warning(
        "Interpretation boundary: residues 120–172 are in a low-confidence, IDR-consistent regime. "
        "The displayed ESMFold coordinates support spatial hypothesis generation; they do not establish "
        "a single stable tail conformation or a causal genome-stabilization mechanism."
    )


def main() -> None:
    inject_theme()
    render_sidebar(PHASE2_CSV.is_file())
    st.markdown(
        """
        <header class="tl-hero">
            <div class="tl-hero__eyebrow">Cross-species protein optimization // CIRBP</div>
            <h1>Structural Discovery Console</h1>
            <p>
                Sequence delta isolation, single-sequence structural inference, and confidence-aware
                candidate ranking for the bowhead-to-human CIRBP program.
            </p>
        </header>
        """,
        unsafe_allow_html=True,
    )
    render_phase1()
    phase2_frame = render_phase2()
    render_recommendation(phase2_frame)
    render_structural_workspace(phase2_frame)


if __name__ == "__main__":
    main()
