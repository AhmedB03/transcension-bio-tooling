#!/usr/bin/env python3
"""Run ESMFold inference and quantify CIRBP structural deviations.

The pipeline consumes the Phase 1 ``cirbp_esmfold_mutations.json`` manifest,
reconstructs the human wild-type sequence, submits the WT, each single-event
variant, and the fully whaleized sequence to the public ESM Atlas API, caches
the PDB responses, and performs confidence and C-alpha geometry analysis.

Primary outputs
---------------
* ``pdb/*.pdb``: one cached ESMFold model per mutation identifier.
* ``phase2_structural_analysis.csv``: model-level pLDDT and RMSD metrics.
* ``phase2_aligned_ca_coordinates.csv``: residue-level C-alpha coordinates in
  the globally superimposed human reference frame.
* ``phase2_structural_analysis.log``: retrieval, validation, and severity log.

Local RMSD is intentionally measured *after global C-alpha superimposition*.
It therefore reports displacement of residues 140-160 in the common human
reference frame, rather than fitting away motion within that local window.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import math
import random
import re
import sys
import time
from dataclasses import dataclass
from email.utils import parsedate_to_datetime
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np
import pandas as pd
import requests
from Bio import Align
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import PDBParser, Structure, Superimposer
from Bio.PDB.Atom import Atom
from scipy.spatial.distance import cdist


LOGGER = logging.getLogger("cirbp_phase2")
DEFAULT_ENDPOINT = "https://api.esmatlas.com/foldSequence/v1/pdb/"
AA_PATTERN = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
SAFE_ID_PATTERN = re.compile(r"[^A-Za-z0-9_.-]+")
CTERMINAL_WINDOW = (120, 172)
MUTATION_LOCUS = (140, 160)


class PipelineError(RuntimeError):
    """Raised when retrieval, structural parsing, or analysis invariants fail."""


@dataclass(frozen=True)
class InferenceJob:
    model_id: str
    mutation_id: str
    model_type: str
    sequence: str


@dataclass
class ParsedModel:
    job: InferenceJob
    path: Path
    structure: Structure.Structure
    chain_id: str
    ca_atoms: dict[int, Atom]
    residue_letters: dict[int, str]
    plddt: dict[int, float]
    raw_confidence_scale: str


class ESMFoldClient:
    """Rate-aware ESM Atlas client with retry/backoff and sequence-safe cache."""

    def __init__(
        self,
        endpoint: str,
        connect_timeout: float = 15.0,
        read_timeout: float = 300.0,
        retries: int = 6,
        base_backoff: float = 2.0,
        request_interval: float = 1.0,
    ) -> None:
        if retries < 1 or min(connect_timeout, read_timeout, base_backoff) <= 0:
            raise ValueError("timeouts/backoff must be positive and retries must be >= 1")
        self.endpoint = endpoint
        self.timeout = (connect_timeout, read_timeout)
        self.retries = retries
        self.base_backoff = base_backoff
        self.request_interval = max(0.0, request_interval)
        self.session = requests.Session()
        self.session.headers.update(
            {
                "User-Agent": "TranscensionLabs-CIRBP-Phase2/1.0",
                "Accept": "chemical/x-pdb,text/plain;q=0.9,*/*;q=0.1",
                "Content-Type": "text/plain",
            }
        )

    @staticmethod
    def _retry_after_seconds(value: str | None) -> float | None:
        if not value:
            return None
        try:
            return max(0.0, float(value))
        except ValueError:
            try:
                target = parsedate_to_datetime(value)
                return max(0.0, target.timestamp() - time.time())
            except (TypeError, ValueError, OverflowError):
                return None

    @staticmethod
    def _validate_pdb_text(text: str, sequence_length: int) -> None:
        if not text.strip() or "ATOM  " not in text:
            snippet = text[:160].replace("\n", " ")
            raise PipelineError(f"ESMFold returned no PDB ATOM records: {snippet!r}")
        ca_count = sum(
            1 for line in text.splitlines()
            if line.startswith("ATOM  ") and line[12:16].strip() == "CA"
        )
        if ca_count != sequence_length:
            raise PipelineError(
                f"PDB C-alpha count {ca_count} does not match sequence length {sequence_length}"
            )

    def fold(self, job: InferenceJob, pdb_path: Path, force: bool = False) -> Path:
        metadata_path = pdb_path.with_suffix(".request.json")
        sequence_sha256 = hashlib.sha256(job.sequence.encode("ascii")).hexdigest()
        expected_metadata = {
            "model_id": job.model_id,
            "mutation_id": job.mutation_id,
            "sequence_sha256": sequence_sha256,
            "sequence_length": len(job.sequence),
            "endpoint": self.endpoint,
        }

        if not force and pdb_path.exists() and metadata_path.exists():
            try:
                cached_meta = json.loads(metadata_path.read_text(encoding="utf-8"))
                cached_pdb = pdb_path.read_text(encoding="utf-8")
                if cached_meta == expected_metadata:
                    self._validate_pdb_text(cached_pdb, len(job.sequence))
                    LOGGER.info("Cache hit: %s", pdb_path.name)
                    return pdb_path
            except (OSError, json.JSONDecodeError, PipelineError) as exc:
                LOGGER.warning("Ignoring invalid cache for %s: %s", job.model_id, exc)

        last_error: Exception | None = None
        for attempt in range(1, self.retries + 1):
            try:
                LOGGER.info(
                    "ESMFold request %d/%d: %s (%d aa)",
                    attempt, self.retries, job.model_id, len(job.sequence),
                )
                response = self.session.post(
                    self.endpoint, data=job.sequence.encode("ascii"), timeout=self.timeout
                )
                if response.status_code == 200:
                    self._validate_pdb_text(response.text, len(job.sequence))
                    pdb_path.parent.mkdir(parents=True, exist_ok=True)
                    temp_pdb = pdb_path.with_suffix(".pdb.tmp")
                    temp_meta = metadata_path.with_suffix(".json.tmp")
                    temp_pdb.write_text(response.text.rstrip() + "\n", encoding="utf-8")
                    temp_meta.write_text(
                        json.dumps(expected_metadata, indent=2) + "\n", encoding="utf-8"
                    )
                    temp_pdb.replace(pdb_path)
                    temp_meta.replace(metadata_path)
                    LOGGER.info("Saved %s", pdb_path)
                    if self.request_interval:
                        time.sleep(self.request_interval)
                    return pdb_path

                snippet = response.text[:200].replace("\n", " ")
                last_error = PipelineError(
                    f"HTTP {response.status_code} from ESM Atlas: {snippet!r}"
                )
                if response.status_code != 429 and response.status_code < 500:
                    raise last_error
                retry_after = self._retry_after_seconds(response.headers.get("Retry-After"))
            except (requests.Timeout, requests.ConnectionError) as exc:
                last_error = exc
                retry_after = None
            except requests.RequestException as exc:
                raise PipelineError(f"Non-retryable ESMFold request failure: {exc}") from exc

            if attempt < self.retries:
                delay = retry_after if retry_after is not None else (
                    self.base_backoff * (2 ** (attempt - 1)) + random.uniform(0.0, 0.5)
                )
                LOGGER.warning("%s; backing off %.2fs", last_error, delay)
                time.sleep(delay)

        raise PipelineError(
            f"ESMFold inference exhausted {self.retries} attempts for {job.model_id}: {last_error}"
        ) from last_error


def validate_sequence(sequence: str, label: str) -> str:
    sequence = re.sub(r"\s+", "", str(sequence)).upper()
    if not AA_PATTERN.fullmatch(sequence):
        raise PipelineError(f"{label}: sequence is empty or contains non-standard residues")
    return sequence


def inverse_single_event(job: dict[str, Any]) -> str:
    """Recover the human reference from one independently mutated sequence."""
    sequence = validate_sequence(job.get("sequence", ""), str(job.get("mutation_id")))
    event_type = str(job.get("event_type"))
    start = int(job.get("human_start"))
    human_allele = str(job.get("human_allele", ""))
    whale_allele = str(job.get("whale_allele", ""))

    if event_type == "Substitution":
        offset = start - 1
        if sequence[offset : offset + len(whale_allele)] != whale_allele:
            raise PipelineError(f"{job.get('mutation_id')}: mutant allele/coordinate mismatch")
        return sequence[:offset] + human_allele + sequence[offset + len(whale_allele) :]
    if event_type == "Insertion":
        offset = start
        if sequence[offset : offset + len(whale_allele)] != whale_allele:
            raise PipelineError(f"{job.get('mutation_id')}: inserted allele/coordinate mismatch")
        return sequence[:offset] + sequence[offset + len(whale_allele) :]
    if event_type == "Deletion":
        offset = start - 1
        return sequence[:offset] + human_allele + sequence[offset:]
    raise PipelineError(f"Unsupported event type in manifest: {event_type!r}")


def load_jobs(manifest_path: Path) -> tuple[dict[str, Any], list[InferenceJob]]:
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise PipelineError(f"Unable to read Phase 1 manifest {manifest_path}: {exc}") from exc

    mutations = manifest.get("mutations")
    if not isinstance(mutations, list) or not mutations:
        raise PipelineError("Manifest must contain a non-empty `mutations` array")

    reconstructed = [inverse_single_event(item) for item in mutations]
    human_sequence = reconstructed[0]
    if any(sequence != human_sequence for sequence in reconstructed[1:]):
        raise PipelineError("Single-event jobs do not reconstruct one consistent human reference")

    jobs = [InferenceJob("human_wild_type", "WT", "Reference", human_sequence)]
    seen = {"WT"}
    for item in mutations:
        mutation_id = str(item.get("mutation_id", "")).strip()
        if not mutation_id or mutation_id in seen:
            raise PipelineError(f"Missing or duplicate mutation_id: {mutation_id!r}")
        seen.add(mutation_id)
        jobs.append(
            InferenceJob(
                model_id=mutation_id,
                mutation_id=mutation_id,
                model_type="Single_Variant",
                sequence=validate_sequence(item.get("sequence", ""), mutation_id),
            )
        )

    fully = manifest.get("fully_whaleized", {})
    full_sequence = validate_sequence(fully.get("sequence", ""), "fully_whaleized")
    if not bool(fully.get("verified_equal_to_target", False)):
        raise PipelineError("Phase 1 did not verify the fully whaleized target sequence")
    jobs.append(
        InferenceJob("fully_whaleized", "FULL_WHALE", "Fully_Whaleized", full_sequence)
    )
    return manifest, jobs


def safe_filename(identifier: str) -> str:
    filename = SAFE_ID_PATTERN.sub("_", identifier).strip("._")
    if not filename:
        raise PipelineError(f"Identifier cannot form a safe filename: {identifier!r}")
    return filename


def configure_logging(log_path: Path, level: str) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    formatter = logging.Formatter("%(asctime)s | %(levelname)s | %(message)s")
    LOGGER.setLevel(getattr(logging, level))
    LOGGER.handlers.clear()
    stream_handler = logging.StreamHandler(sys.stdout)
    stream_handler.setFormatter(formatter)
    file_handler = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    file_handler.setFormatter(formatter)
    LOGGER.addHandler(stream_handler)
    LOGGER.addHandler(file_handler)
    LOGGER.propagate = False


def parse_model(job: InferenceJob, path: Path) -> ParsedModel:
    try:
        structure = PDBParser(QUIET=True, PERMISSIVE=False).get_structure(job.model_id, path)
    except Exception as exc:
        raise PipelineError(f"Bio.PDB failed to parse {path}: {exc}") from exc
    models = list(structure.get_models())
    if len(models) != 1:
        raise PipelineError(f"{path}: expected one PDB model, found {len(models)}")
    chains = list(models[0].get_chains())
    if len(chains) != 1:
        raise PipelineError(f"{path}: expected one chain, found {[chain.id for chain in chains]}")

    residues = [
        residue for residue in chains[0].get_residues()
        if residue.id[0] == " " and "CA" in residue
    ]
    if len(residues) != len(job.sequence):
        raise PipelineError(
            f"{path.name}: parsed {len(residues)} C-alpha residues for {len(job.sequence)} aa"
        )

    ca_atoms: dict[int, Atom] = {}
    letters: dict[int, str] = {}
    raw_confidence: dict[int, float] = {}
    for position, residue in enumerate(residues, start=1):
        residue_name = residue.get_resname().upper()
        letter = protein_letters_3to1.get(residue_name)
        if not letter:
            raise PipelineError(f"{path.name}: unsupported residue {residue_name} at {position}")
        ca_atoms[position] = residue["CA"]
        letters[position] = letter
        raw_confidence[position] = float(residue["CA"].get_bfactor())

    pdb_sequence = "".join(letters.values())
    if pdb_sequence != job.sequence:
        mismatches = [
            index for index, (observed, expected) in enumerate(zip(pdb_sequence, job.sequence), 1)
            if observed != expected
        ]
        raise PipelineError(
            f"{path.name}: PDB/manifest sequence mismatch at positions {mismatches[:10]}"
        )

    values = np.asarray(list(raw_confidence.values()), dtype=np.float64)
    if not np.all(np.isfinite(values)) or np.min(values) < 0:
        raise PipelineError(f"{path.name}: invalid confidence values in B-factor column")
    # ESMFold deployments have emitted both [0,1] and [0,100] conventions.
    if np.max(values) <= 1.5:
        plddt = {position: value * 100.0 for position, value in raw_confidence.items()}
        confidence_scale = "0_to_1_scaled_to_100"
    elif np.max(values) <= 100.5:
        plddt = raw_confidence
        confidence_scale = "0_to_100"
    else:
        raise PipelineError(f"{path.name}: B-factor values exceed the pLDDT range")

    return ParsedModel(
        job=job,
        path=path,
        structure=structure,
        chain_id=chains[0].id,
        ca_atoms=ca_atoms,
        residue_letters=letters,
        plddt=plddt,
        raw_confidence_scale=confidence_scale,
    )


def sequence_correspondence(reference: str, moving: str) -> list[tuple[int, int]]:
    """Return one-based residue pairs from a deterministic global alignment."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -5.0
    aligner.extend_gap_score = -1.0
    alignment = aligner.align(reference, moving)[0]
    pairs: list[tuple[int, int]] = []
    ref_blocks, mov_blocks = alignment.aligned
    for (ref_start, ref_end), (mov_start, mov_end) in zip(ref_blocks, mov_blocks):
        if ref_end - ref_start != mov_end - mov_start:
            raise PipelineError("Unexpected unequal aligned sequence blocks")
        pairs.extend(
            (int(ref_index) + 1, int(mov_index) + 1)
            for ref_index, mov_index in zip(
                range(int(ref_start), int(ref_end)), range(int(mov_start), int(mov_end))
            )
        )
    if not pairs:
        raise PipelineError("Sequence alignment yielded no structural correspondence")
    return pairs


def window_mean(values: dict[int, float], start: int, end: int, label: str) -> float:
    selected = [value for position, value in values.items() if start <= position <= end]
    if not selected:
        raise PipelineError(f"No values available for {label} window {start}-{end}")
    return float(np.mean(np.asarray(selected, dtype=np.float64)))


def rmsd_from_coordinates(fixed: np.ndarray, moving: np.ndarray) -> float:
    if fixed.shape != moving.shape or fixed.ndim != 2 or fixed.shape[1] != 3:
        raise PipelineError(f"Invalid RMSD coordinate shapes: {fixed.shape}, {moving.shape}")
    # The diagonal of cdist contains distances between corresponding C-alpha atoms.
    distances = np.diag(cdist(fixed, moving, metric="euclidean"))
    return float(math.sqrt(float(np.mean(np.square(distances)))))


def analyze_model(
    reference: ParsedModel, moving: ParsedModel
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    pairs = sequence_correspondence(reference.job.sequence, moving.job.sequence)
    fixed_atoms = [reference.ca_atoms[ref_pos] for ref_pos, _ in pairs]
    moving_atoms = [moving.ca_atoms[mov_pos] for _, mov_pos in pairs]
    superimposer = Superimposer()
    superimposer.set_atoms(fixed_atoms, moving_atoms)
    global_rmsd = float(superimposer.rms)
    superimposer.apply(moving.structure.get_atoms())

    locus_pairs = [pair for pair in pairs if MUTATION_LOCUS[0] <= pair[0] <= MUTATION_LOCUS[1]]
    if len(locus_pairs) < 3:
        raise PipelineError(
            f"{moving.job.model_id}: insufficient mapped C-alpha atoms in locus {MUTATION_LOCUS}"
        )
    fixed_locus = np.asarray(
        [reference.ca_atoms[ref_pos].coord for ref_pos, _ in locus_pairs], dtype=np.float64
    )
    moving_locus = np.asarray(
        [moving.ca_atoms[mov_pos].coord for _, mov_pos in locus_pairs], dtype=np.float64
    )
    local_rmsd = rmsd_from_coordinates(fixed_locus, moving_locus)

    metrics = {
        "Model_ID": moving.job.model_id,
        "Mutation_ID": moving.job.mutation_id,
        "Model_Type": moving.job.model_type,
        "Sequence_Length": len(moving.job.sequence),
        "PDB_File": str(moving.path.resolve()),
        "Chain_ID": moving.chain_id,
        "CA_Pairs_Global": len(pairs),
        "CA_Pairs_Locus_140_160": len(locus_pairs),
        "Global_CA_RMSD_Angstrom": global_rmsd,
        "Local_140_160_CA_RMSD_Angstrom": local_rmsd,
        "Mean_pLDDT_Global": float(np.mean(list(moving.plddt.values()))),
        "Mean_pLDDT_C_terminal_120_172": window_mean(
            moving.plddt, *CTERMINAL_WINDOW, "C-terminal"
        ),
        "Mean_pLDDT_Locus_140_160": window_mean(
            moving.plddt, *MUTATION_LOCUS, "mutation locus"
        ),
        "Confidence_Input_Scale": moving.raw_confidence_scale,
    }

    coordinate_rows: list[dict[str, Any]] = []
    for ref_pos, mov_pos in pairs:
        fixed_coord = np.asarray(reference.ca_atoms[ref_pos].coord, dtype=np.float64)
        moving_coord = np.asarray(moving.ca_atoms[mov_pos].coord, dtype=np.float64)
        displacement = float(cdist(fixed_coord[None, :], moving_coord[None, :])[0, 0])
        if MUTATION_LOCUS[0] <= ref_pos <= MUTATION_LOCUS[1]:
            region = "Mutation_Locus_140_160"
        elif CTERMINAL_WINDOW[0] <= ref_pos <= CTERMINAL_WINDOW[1]:
            region = "C_Terminal_120_172"
        else:
            region = "Other"
        coordinate_rows.append(
            {
                "Model_ID": moving.job.model_id,
                "Mutation_ID": moving.job.mutation_id,
                "Reference_Residue_Index": ref_pos,
                "Model_Residue_Index": mov_pos,
                "Reference_Amino_Acid": reference.residue_letters[ref_pos],
                "Model_Amino_Acid": moving.residue_letters[mov_pos],
                "Aligned_CA_X": float(moving_coord[0]),
                "Aligned_CA_Y": float(moving_coord[1]),
                "Aligned_CA_Z": float(moving_coord[2]),
                "CA_Displacement_From_WT_Angstrom": displacement,
                "pLDDT": moving.plddt[mov_pos],
                "Region": region,
            }
        )
    return metrics, coordinate_rows


def log_severity(summary: pd.DataFrame) -> None:
    singles = summary.loc[summary["Model_Type"] == "Single_Variant"].copy()
    if singles.empty:
        LOGGER.warning("No single variants available for severity ranking")
        return
    ranked = singles.sort_values(
        ["Local_140_160_CA_RMSD_Angstrom", "Global_CA_RMSD_Angstrom"],
        ascending=False,
    )
    LOGGER.info("=== Single-variant spatial severity ranking (local RMSD primary) ===")
    for rank, row in enumerate(ranked.itertuples(index=False), start=1):
        LOGGER.info(
            "%d. %s | local140-160=%.4f A | global=%.4f A | "
            "locus_pLDDT=%.2f | global_pLDDT=%.2f",
            rank,
            row.Mutation_ID,
            row.Local_140_160_CA_RMSD_Angstrom,
            row.Global_CA_RMSD_Angstrom,
            row.Mean_pLDDT_Locus_140_160,
            row.Mean_pLDDT_Global,
        )
    worst = ranked.iloc[0]
    LOGGER.info(
        "Most severe single-point geometric deviation: %s "
        "(local %.4f A; global %.4f A)",
        worst["Mutation_ID"],
        worst["Local_140_160_CA_RMSD_Angstrom"],
        worst["Global_CA_RMSD_Angstrom"],
    )
    low_confidence = ranked.loc[ranked["Mean_pLDDT_Locus_140_160"] < 70.0]
    if not low_confidence.empty:
        LOGGER.warning(
            "%d/%d single-variant locus models have mean pLDDT <70. "
            "Treat the RMSD ranking as ESMFold model-state divergence, not as "
            "evidence of a stable mutation-induced conformational change.",
            len(low_confidence),
            len(ranked),
        )


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    script_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--manifest",
        type=Path,
        default=script_dir / "outputs" / "phase1_results" / "cirbp_esmfold_mutations.json",
    )
    parser.add_argument(
        "--output-dir", type=Path, default=script_dir / "outputs" / "phase2_results"
    )
    parser.add_argument("--endpoint", default=DEFAULT_ENDPOINT)
    parser.add_argument("--connect-timeout", type=float, default=15.0)
    parser.add_argument("--read-timeout", type=float, default=300.0)
    parser.add_argument("--retries", type=int, default=6)
    parser.add_argument("--base-backoff", type=float, default=2.0)
    parser.add_argument("--request-interval", type=float, default=1.0)
    parser.add_argument("--force", action="store_true", help="Ignore valid cached PDB files")
    parser.add_argument("--log-level", choices=("DEBUG", "INFO", "WARNING", "ERROR"), default="INFO")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    log_path = args.output_dir / "phase2_structural_analysis.log"
    configure_logging(log_path, args.log_level)
    try:
        manifest, jobs = load_jobs(args.manifest)
        LOGGER.info("Loaded Phase 1 manifest: %s", args.manifest.resolve())
        LOGGER.info("Prepared %d inference jobs (WT + variants + fully whaleized)", len(jobs))
        LOGGER.info("ESMFold endpoint: %s", args.endpoint)

        client = ESMFoldClient(
            endpoint=args.endpoint,
            connect_timeout=args.connect_timeout,
            read_timeout=args.read_timeout,
            retries=args.retries,
            base_backoff=args.base_backoff,
            request_interval=args.request_interval,
        )
        pdb_dir = args.output_dir / "pdb"
        parsed_models: list[ParsedModel] = []
        for job in jobs:
            pdb_path = pdb_dir / f"{safe_filename(job.model_id)}.pdb"
            client.fold(job, pdb_path, force=args.force)
            parsed = parse_model(job, pdb_path)
            parsed_models.append(parsed)
            LOGGER.info(
                "Validated %s | mean pLDDT %.2f | scale %s",
                job.model_id,
                np.mean(list(parsed.plddt.values())),
                parsed.raw_confidence_scale,
            )

        reference = parsed_models[0]
        if reference.job.model_type != "Reference":
            raise PipelineError("First parsed model is not the human reference")

        metric_rows: list[dict[str, Any]] = []
        coordinate_rows: list[dict[str, Any]] = []
        for parsed in parsed_models:
            metrics, coordinates = analyze_model(reference, parsed)
            metric_rows.append(metrics)
            coordinate_rows.extend(coordinates)
            LOGGER.info(
                "Geometry %s | global RMSD %.4f A | local140-160 RMSD %.4f A",
                parsed.job.model_id,
                metrics["Global_CA_RMSD_Angstrom"],
                metrics["Local_140_160_CA_RMSD_Angstrom"],
            )

        summary = pd.DataFrame(metric_rows)
        coordinates = pd.DataFrame(coordinate_rows)
        summary_path = args.output_dir / "phase2_structural_analysis.csv"
        coordinates_path = args.output_dir / "phase2_aligned_ca_coordinates.csv"
        summary.to_csv(summary_path, index=False, float_format="%.6f")
        coordinates.to_csv(coordinates_path, index=False, float_format="%.6f")
        log_severity(summary)

        run_metadata = {
            "schema_version": "1.0",
            "manifest": str(args.manifest.resolve()),
            "manifest_sha256": hashlib.sha256(args.manifest.read_bytes()).hexdigest(),
            "endpoint": args.endpoint,
            "model_count": len(parsed_models),
            "c_terminal_window": list(CTERMINAL_WINDOW),
            "mutation_locus": list(MUTATION_LOCUS),
            "local_rmsd_definition": "RMSD after global C-alpha superimposition",
            "human_accession": manifest.get("human_template", {}).get("accession"),
            "whale_accession": manifest.get("whale_target", {}).get("accession"),
        }
        metadata_path = args.output_dir / "phase2_run_metadata.json"
        metadata_path.write_text(json.dumps(run_metadata, indent=2) + "\n", encoding="utf-8")

        LOGGER.info("Wrote summary: %s", summary_path.resolve())
        LOGGER.info("Wrote aligned coordinates: %s", coordinates_path.resolve())
        LOGGER.info("Wrote run metadata: %s", metadata_path.resolve())
        print("\n=== Phase 2 Structural Summary ===")
        print(
            summary[
                [
                    "Model_ID", "Global_CA_RMSD_Angstrom",
                    "Local_140_160_CA_RMSD_Angstrom", "Mean_pLDDT_Global",
                    "Mean_pLDDT_C_terminal_120_172", "Mean_pLDDT_Locus_140_160",
                ]
            ].to_string(index=False)
        )
        return 0
    except (PipelineError, OSError, ValueError, KeyError, IndexError) as exc:
        LOGGER.exception("Phase 2 failed: %s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
