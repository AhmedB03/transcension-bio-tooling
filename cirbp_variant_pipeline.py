#!/usr/bin/env python3
"""Retrieve, align, and map human-to-bowhead CIRBP protein variants.

The default run retrieves canonical human CIRBP (UniProt Q14011), verifies
the requested bowhead accession, and falls back to an exact NCBI Protein
gene/taxonomy query when UniProt has no active bowhead record.

Outputs
-------
* cirbp_variants.csv: one row per non-identical alignment column.
* cirbp_esmfold_mutations.json: independent single-event sequences plus the
  fully whaleized sequence for downstream ESMFold screening.
* cirbp_alignment.txt: complete formatted global alignment.
* cirbp_sequences.fasta: exact input sequences and provenance-bearing headers.

Example
-------
python cirbp_variant_pipeline.py --output-dir phase1_results
"""

from __future__ import annotations

import argparse
import json
import logging
import random
import re
import sys
import time
from dataclasses import asdict, dataclass
from io import StringIO
from pathlib import Path
from typing import Any, Iterable, Sequence
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices


LOGGER = logging.getLogger("cirbp_variant_pipeline")
UNIPROT_BASE = "https://rest.uniprot.org/uniprotkb"
NCBI_EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
HUMAN_TAXON_ID = 9606
BOWHEAD_TAXON_ID = 27602
AA_PATTERN = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYBXZJUO]+$")


class PipelineError(RuntimeError):
    """Raised when an input, retrieval, validation, or mapping invariant fails."""


@dataclass(frozen=True)
class ProteinRecord:
    accession: str
    sequence: str
    organism: str
    taxon_id: int
    protein_name: str
    gene_names: tuple[str, ...]
    database: str
    source_url: str
    reviewed: bool | None = None

    def provenance(self) -> dict[str, Any]:
        payload = asdict(self)
        payload.pop("sequence")
        return payload


@dataclass(frozen=True)
class MutationEvent:
    event_id: str
    event_type: str
    human_start: int
    human_end: int
    whale_start: int
    whale_end: int
    human_allele: str
    whale_allele: str
    blosum62_score: float | None
    substitution_type: str


class RobustHTTPClient:
    """Small dependency-free HTTP client with retry/backoff and JSON checks."""

    def __init__(self, timeout: float = 30.0, retries: int = 4) -> None:
        if timeout <= 0 or retries < 1:
            raise ValueError("timeout must be > 0 and retries must be >= 1")
        self.timeout = timeout
        self.retries = retries
        self.user_agent = "TranscensionLabs-CIRBP-Phase1/1.0"

    def get_text(self, url: str, accept: str = "application/json") -> str:
        last_error: Exception | None = None
        for attempt in range(self.retries):
            request = Request(url, headers={"Accept": accept, "User-Agent": self.user_agent})
            try:
                with urlopen(request, timeout=self.timeout) as response:
                    status = getattr(response, "status", 200)
                    if status != 200:
                        raise PipelineError(f"Unexpected HTTP {status} from {url}")
                    charset = response.headers.get_content_charset() or "utf-8"
                    body = response.read().decode(charset)
                    if not body.strip():
                        raise PipelineError(f"Empty response from {url}")
                    return body
            except HTTPError as exc:
                last_error = exc
                # Retry rate limiting and transient server errors; fail fast on other 4xx.
                if exc.code < 500 and exc.code != 429:
                    break
            except (URLError, TimeoutError, OSError, PipelineError) as exc:
                last_error = exc

            if attempt + 1 < self.retries:
                delay = (2**attempt) + random.uniform(0.0, 0.25)
                LOGGER.warning("Request failed (%s); retrying in %.2fs", last_error, delay)
                time.sleep(delay)

        raise PipelineError(f"Failed to retrieve {url}: {last_error}") from last_error

    def get_json(self, url: str) -> dict[str, Any]:
        body = self.get_text(url, accept="application/json")
        try:
            payload = json.loads(body)
        except json.JSONDecodeError as exc:
            raise PipelineError(f"Non-JSON response from {url}: {exc}") from exc
        if not isinstance(payload, dict):
            raise PipelineError(f"Expected a JSON object from {url}")
        return payload


def _protein_name(entry: dict[str, Any]) -> str:
    description = entry.get("proteinDescription", {})
    candidates = [description.get("recommendedName")]
    candidates.extend(description.get("submissionNames", []))
    candidates.extend(description.get("alternativeNames", []))
    for candidate in candidates:
        if isinstance(candidate, dict):
            value = candidate.get("fullName", {}).get("value")
            if value:
                return str(value)
    return "unknown protein"


def _validate_sequence(sequence: str, label: str) -> str:
    cleaned = re.sub(r"\s+", "", sequence).upper()
    if not cleaned:
        raise PipelineError(f"{label}: empty amino-acid sequence")
    if not AA_PATTERN.fullmatch(cleaned):
        invalid = sorted(set(cleaned) - set("ACDEFGHIKLMNPQRSTVWYBXZJUO"))
        raise PipelineError(f"{label}: invalid amino-acid symbols: {invalid}")
    return cleaned


def fetch_uniprot(accession: str, client: RobustHTTPClient) -> ProteinRecord:
    accession = accession.strip().upper()
    url = f"{UNIPROT_BASE}/{accession}.json"
    entry = client.get_json(url)
    if entry.get("entryType") == "Inactive" or "inactiveReason" in entry:
        reason = entry.get("inactiveReason", {})
        raise PipelineError(
            f"UniProt {accession} is inactive: "
            f"{reason.get('inactiveReasonType', 'unknown')} / "
            f"{reason.get('deletedReason', 'unspecified')}"
        )
    organism = entry.get("organism", {})
    genes = tuple(
        str(item["geneName"]["value"])
        for item in entry.get("genes", [])
        if item.get("geneName", {}).get("value")
    )
    sequence = _validate_sequence(entry.get("sequence", {}).get("value", ""), accession)
    return ProteinRecord(
        accession=str(entry.get("primaryAccession", accession)),
        sequence=sequence,
        organism=str(organism.get("scientificName", "unknown")),
        taxon_id=int(organism.get("taxonId", -1)),
        protein_name=_protein_name(entry),
        gene_names=genes,
        database="UniProtKB",
        source_url=url,
        reviewed=entry.get("entryType") == "UniProtKB reviewed (Swiss-Prot)",
    )


def fetch_ncbi_exact_gene(
    gene: str, taxon_id: int, expected_organism: str, client: RobustHTTPClient
) -> ProteinRecord:
    """Resolve an exact gene/taxon hit from NCBI Protein, rejecting ambiguity."""
    query = f"txid{taxon_id}[Organism:exp] AND {gene}[Gene]"
    search_url = f"{NCBI_EUTILS_BASE}/esearch.fcgi?" + urlencode(
        {"db": "protein", "term": query, "retmode": "json", "retmax": 100}
    )
    search = client.get_json(search_url).get("esearchresult", {})
    ids = list(search.get("idlist", []))
    if not ids:
        raise PipelineError(f"NCBI Protein returned no exact {gene}/taxon {taxon_id} hit")

    summary_url = f"{NCBI_EUTILS_BASE}/esummary.fcgi?" + urlencode(
        {"db": "protein", "id": ",".join(ids), "retmode": "json"}
    )
    summary = client.get_json(summary_url).get("result", {})
    candidates = []
    for uid in summary.get("uids", []):
        item = summary.get(str(uid), {})
        if int(item.get("taxid", -1)) == taxon_id:
            candidates.append(item)
    if len(candidates) != 1:
        accessions = [item.get("accessionversion", item.get("caption")) for item in candidates]
        raise PipelineError(
            f"Expected exactly one NCBI {gene}/taxon {taxon_id} record; "
            f"found {len(candidates)}: {accessions}"
        )

    item = candidates[0]
    accession = str(item.get("accessionversion") or item.get("caption"))
    fetch_url = f"{NCBI_EUTILS_BASE}/efetch.fcgi?" + urlencode(
        {"db": "protein", "id": accession, "rettype": "fasta", "retmode": "text"}
    )
    fasta = client.get_text(fetch_url, accept="text/plain")
    try:
        seq_record = SeqIO.read(StringIO(fasta), "fasta")
    except Exception as exc:
        raise PipelineError(f"Unable to parse NCBI FASTA for {accession}: {exc}") from exc

    organism = str(item.get("organism", "unknown"))
    if organism.casefold() != expected_organism.casefold():
        raise PipelineError(
            f"NCBI organism mismatch for {accession}: {organism!r} != {expected_organism!r}"
        )
    return ProteinRecord(
        accession=accession,
        sequence=_validate_sequence(str(seq_record.seq), accession),
        organism=organism,
        taxon_id=taxon_id,
        protein_name=str(item.get("title", "unknown protein")).split(" [", 1)[0],
        gene_names=(gene,),
        database="NCBI Protein",
        source_url=fetch_url,
        reviewed=None,
    )


def read_local_fasta(
    path: Path, accession: str, organism: str, taxon_id: int, gene: str
) -> ProteinRecord:
    try:
        record = SeqIO.read(path, "fasta")
    except Exception as exc:
        raise PipelineError(f"Unable to read exactly one FASTA record from {path}: {exc}") from exc
    return ProteinRecord(
        accession=accession,
        sequence=_validate_sequence(str(record.seq), str(path)),
        organism=organism,
        taxon_id=taxon_id,
        protein_name=str(record.description),
        gene_names=(gene,),
        database="local FASTA",
        source_url=str(path.resolve()),
        reviewed=None,
    )


def validate_identity(record: ProteinRecord, taxon_id: int, gene: str) -> None:
    if record.taxon_id != taxon_id:
        raise PipelineError(
            f"{record.accession}: taxon mismatch {record.taxon_id}; expected {taxon_id}"
        )
    names = {name.upper() for name in record.gene_names}
    protein_text = record.protein_name.casefold()
    if gene.upper() not in names and "cold-inducible rna-binding protein" not in protein_text:
        raise PipelineError(
            f"{record.accession}: record is not annotated as {gene}: "
            f"genes={record.gene_names}, protein={record.protein_name!r}"
        )


def configure_aligner() -> tuple[Align.PairwiseAligner, Any]:
    matrix = substitution_matrices.load("BLOSUM62")
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = matrix
    # BLOSUM62 is expressed in half-bit log-odds units. An affine gap model
    # charges -11 when a gap is opened and -1 for every subsequent residue.
    # These standard protein-alignment penalties strongly discourage fragmented
    # gaps while still permitting biologically plausible indels.
    aligner.open_gap_score = -11.0
    aligner.extend_gap_score = -1.0
    return aligner, matrix


def _blosum_score(matrix: Any, human_aa: str, whale_aa: str) -> float:
    try:
        return float(matrix[human_aa, whale_aa])
    except (IndexError, KeyError) as exc:
        raise PipelineError(
            f"BLOSUM62 has no score for residue pair {human_aa}/{whale_aa}"
        ) from exc


def _substitution_class(human_aa: str, whale_aa: str, score: float | None) -> str:
    # Per the requested binary scheme, exact matches and substitutions with a
    # non-negative BLOSUM62 log-odds score are evolutionarily conserved;
    # negative-scoring substitutions and all gaps are non-conserved.
    if human_aa == whale_aa:
        return "Conserved"
    return "Conserved" if score is not None and score >= 0 else "Non-Conserved"


def extract_mapping(
    alignment: Align.Alignment, human: ProteinRecord, whale: ProteinRecord, matrix: Any
) -> tuple[pd.DataFrame, list[MutationEvent], str]:
    """Parse Biopython alignment coordinates without fragile text parsing."""
    coordinates = np.asarray(alignment.coordinates, dtype=np.int64)
    if coordinates.shape[0] != 2 or coordinates.shape[1] < 2:
        raise PipelineError(f"Unexpected alignment coordinate shape: {coordinates.shape}")

    rows: list[dict[str, Any]] = []
    events: list[MutationEvent] = []
    reconstructed_whale: list[str] = []

    for column in range(coordinates.shape[1] - 1):
        h0, h1 = (int(value) for value in coordinates[0, column : column + 2])
        w0, w1 = (int(value) for value in coordinates[1, column : column + 2])
        dh, dw = h1 - h0, w1 - w0

        if dh > 0 and dw > 0:
            if dh != dw:
                raise PipelineError(f"Unequal diagonal block lengths at coordinate column {column}")
            reconstructed_whale.append(whale.sequence[w0:w1])
            for offset in range(dh):
                h_index, w_index = h0 + offset + 1, w0 + offset + 1
                h_aa, w_aa = human.sequence[h0 + offset], whale.sequence[w0 + offset]
                if h_aa == w_aa:
                    continue
                score = _blosum_score(matrix, h_aa, w_aa)
                event_id = f"{h_aa}{h_index}{w_aa}"
                substitution_type = _substitution_class(h_aa, w_aa, score)
                events.append(
                    MutationEvent(
                        event_id, "Substitution", h_index, h_index, w_index, w_index,
                        h_aa, w_aa, score, substitution_type
                    )
                )
                rows.append(
                    {
                        "Human_Residue_Index": h_index,
                        "Human_Amino_Acid": h_aa,
                        "Whale_Amino_Acid": w_aa,
                        "Substitution_Type": substitution_type,
                        "Whale_Residue_Index": w_index,
                        "Alignment_Operation": "Substitution",
                        "BLOSUM62_Score": score,
                        "Variant_ID": event_id,
                    }
                )
        elif dh > 0 and dw == 0:
            deleted = human.sequence[h0:h1]
            if len(deleted) == 1:
                event_id = f"{deleted}{h0 + 1}del"
            else:
                event_id = f"{deleted[0]}{h0 + 1}_{deleted[-1]}{h1}del"
            events.append(
                MutationEvent(
                    event_id, "Deletion", h0 + 1, h1, w0, w0,
                    deleted, "-", None, "Non-Conserved"
                )
            )
            for offset, h_aa in enumerate(deleted):
                rows.append(
                    {
                        "Human_Residue_Index": h0 + offset + 1,
                        "Human_Amino_Acid": h_aa,
                        "Whale_Amino_Acid": "-",
                        "Substitution_Type": "Non-Conserved",
                        "Whale_Residue_Index": pd.NA,
                        "Alignment_Operation": "Deletion",
                        "BLOSUM62_Score": np.nan,
                        "Variant_ID": event_id,
                    }
                )
        elif dh == 0 and dw > 0:
            inserted = whale.sequence[w0:w1]
            reconstructed_whale.append(inserted)
            left, right = h0, h0 + 1
            event_id = f"{left}_{right}ins{inserted}"
            events.append(
                MutationEvent(
                    event_id, "Insertion", h0, h0, w0 + 1, w1,
                    "-", inserted, None, "Non-Conserved"
                )
            )
            for offset, w_aa in enumerate(inserted):
                rows.append(
                    {
                        # Insertions are anchored after this human residue; 0 means N-terminal.
                        "Human_Residue_Index": h0,
                        "Human_Amino_Acid": "-",
                        "Whale_Amino_Acid": w_aa,
                        "Substitution_Type": "Non-Conserved",
                        "Whale_Residue_Index": w0 + offset + 1,
                        "Alignment_Operation": "Insertion",
                        "BLOSUM62_Score": np.nan,
                        "Variant_ID": event_id,
                    }
                )
        else:
            raise PipelineError(f"Zero-length alignment segment at coordinate column {column}")

    columns = [
        "Human_Residue_Index", "Human_Amino_Acid", "Whale_Amino_Acid",
        "Substitution_Type", "Whale_Residue_Index", "Alignment_Operation",
        "BLOSUM62_Score", "Variant_ID",
    ]
    frame = pd.DataFrame(rows, columns=columns)
    if not frame.empty:
        frame["Human_Residue_Index"] = frame["Human_Residue_Index"].astype("Int64")
        frame["Whale_Residue_Index"] = frame["Whale_Residue_Index"].astype("Int64")
        frame["BLOSUM62_Score"] = frame["BLOSUM62_Score"].astype("Float64")

    reconstructed = "".join(reconstructed_whale)
    if reconstructed != whale.sequence:
        raise PipelineError("Alignment-coordinate reconstruction does not equal whale sequence")
    return frame, events, reconstructed


def single_event_sequence(human_sequence: str, event: MutationEvent) -> str:
    """Apply one event to the human reference; coordinates are one-based inclusive."""
    if event.event_type == "Substitution":
        offset = event.human_start - 1
        result = human_sequence[:offset] + event.whale_allele + human_sequence[offset + 1 :]
    elif event.event_type == "Deletion":
        start, end = event.human_start - 1, event.human_end
        result = human_sequence[:start] + human_sequence[end:]
    elif event.event_type == "Insertion":
        # human_start is the number of reference residues preceding the insertion.
        offset = event.human_start
        result = human_sequence[:offset] + event.whale_allele + human_sequence[offset:]
    else:
        raise PipelineError(f"Unsupported event type: {event.event_type}")
    return result


def build_esmfold_manifest(
    human: ProteinRecord, whale: ProteinRecord, events: Sequence[MutationEvent],
    fully_whaleized_sequence: str, scoring: dict[str, Any]
) -> dict[str, Any]:
    batch = []
    for event in events:
        sequence = single_event_sequence(human.sequence, event)
        batch.append(
            {
                "job_name": f"CIRBP_human_{event.event_id}",
                "mutation_id": event.event_id,
                "event_type": event.event_type,
                "human_start": event.human_start,
                "human_end": event.human_end,
                "whale_start": event.whale_start,
                "whale_end": event.whale_end,
                "human_allele": event.human_allele,
                "whale_allele": event.whale_allele,
                "blosum62_score": event.blosum62_score,
                "substitution_type": event.substitution_type,
                "sequence": sequence,
                "sequence_length": len(sequence),
            }
        )
    return {
        "schema_version": "1.0",
        "purpose": "Independent single-event ESMFold screen for human-to-bowhead CIRBP variants",
        "human_template": human.provenance(),
        "whale_target": whale.provenance(),
        "alignment_scoring": scoring,
        "mutation_count": len(events),
        "mutations": batch,
        "fully_whaleized": {
            "job_name": "CIRBP_human_fully_whaleized",
            "mutation_ids": [event.event_id for event in events],
            "sequence": fully_whaleized_sequence,
            "sequence_length": len(fully_whaleized_sequence),
            "verified_equal_to_target": fully_whaleized_sequence == whale.sequence,
        },
    }


def write_fasta(records: Iterable[ProteinRecord], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            header = (
                f">{record.database}|{record.accession}|{record.organism} "
                f"taxon={record.taxon_id} {record.protein_name}"
            )
            handle.write(header + "\n")
            for start in range(0, len(record.sequence), 80):
                handle.write(record.sequence[start : start + 80] + "\n")


def resolve_records(args: argparse.Namespace, client: RobustHTTPClient) -> tuple[ProteinRecord, ProteinRecord]:
    human = (
        read_local_fasta(args.human_fasta, args.human_accession, "Homo sapiens", HUMAN_TAXON_ID, "CIRBP")
        if args.human_fasta
        else fetch_uniprot(args.human_accession, client)
    )
    validate_identity(human, HUMAN_TAXON_ID, "CIRBP")

    if args.whale_fasta:
        whale = read_local_fasta(
            args.whale_fasta, args.whale_accession, "Balaena mysticetus",
            BOWHEAD_TAXON_ID, "CIRBP"
        )
    else:
        try:
            whale = fetch_uniprot(args.whale_accession, client)
            validate_identity(whale, BOWHEAD_TAXON_ID, "CIRBP")
        except PipelineError as exc:
            if not args.allow_ncbi_fallback:
                raise
            LOGGER.warning("Requested whale UniProt accession rejected: %s", exc)
            LOGGER.warning("Resolving exact CIRBP/taxon %d record from NCBI Protein", BOWHEAD_TAXON_ID)
            whale = fetch_ncbi_exact_gene("CIRBP", BOWHEAD_TAXON_ID, "Balaena mysticetus", client)
    validate_identity(whale, BOWHEAD_TAXON_ID, "CIRBP")
    return human, whale


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--human-accession", default="Q14011")
    parser.add_argument("--whale-accession", default="A0A0E1R708")
    parser.add_argument("--human-fasta", type=Path, help="Offline single-record human FASTA override")
    parser.add_argument("--whale-fasta", type=Path, help="Offline single-record whale FASTA override")
    parser.add_argument(
        "--allow-ncbi-fallback", action=argparse.BooleanOptionalAction, default=True,
        help="Resolve exact bowhead CIRBP from NCBI if the supplied UniProt ID fails validation",
    )
    script_dir = Path(__file__).resolve().parent
    parser.add_argument(
        "--output-dir", type=Path, default=script_dir / "outputs" / "phase1_results"
    )
    parser.add_argument("--timeout", type=float, default=30.0)
    parser.add_argument("--retries", type=int, default=4)
    parser.add_argument("--log-level", choices=("DEBUG", "INFO", "WARNING", "ERROR"), default="INFO")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s | %(levelname)s | %(message)s",
    )
    try:
        args.output_dir.mkdir(parents=True, exist_ok=True)
        client = RobustHTTPClient(timeout=args.timeout, retries=args.retries)
        human, whale = resolve_records(args, client)
        aligner, matrix = configure_aligner()
        alignment = aligner.align(human.sequence, whale.sequence)[0]
        variants, events, reconstructed = extract_mapping(alignment, human, whale, matrix)

        scoring = {
            "mode": "global",
            "substitution_matrix": "BLOSUM62",
            "open_gap_penalty": -11.0,
            "extend_gap_penalty": -1.0,
        }
        manifest = build_esmfold_manifest(human, whale, events, reconstructed, scoring)

        csv_path = args.output_dir / "cirbp_variants.csv"
        json_path = args.output_dir / "cirbp_esmfold_mutations.json"
        alignment_path = args.output_dir / "cirbp_alignment.txt"
        fasta_path = args.output_dir / "cirbp_sequences.fasta"
        variants.to_csv(csv_path, index=False)
        json_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        alignment_path.write_text(str(alignment) + "\n", encoding="utf-8")
        write_fasta((human, whale), fasta_path)

        counts = alignment.counts()
        # Biopython 1.85 exposes identities/mismatches rather than an `aligned`
        # aggregate. Their sum is the number of residue-residue columns.
        identities = int(counts.identities)
        aligned_non_gap = identities + int(counts.mismatches)
        substitutions = sum(event.event_type == "Substitution" for event in events)
        insertions = sum(event.event_type == "Insertion" for event in events)
        deletions = sum(event.event_type == "Deletion" for event in events)

        print("=== CIRBP Phase 1: Global Alignment Summary ===")
        print(f"Human: {human.database} {human.accession} | {human.organism} | {len(human.sequence)} aa")
        print(f"Whale: {whale.database} {whale.accession} | {whale.organism} | {len(whale.sequence)} aa")
        print("Scoring: global BLOSUM62, gap open=-11, gap extend=-1")
        print(f"Alignment score: {alignment.score:.1f}")
        print(f"Aligned non-gap residues: {aligned_non_gap}")
        print(f"Identity: {identities}/{aligned_non_gap} ({100.0 * identities / aligned_non_gap:.2f}%)")
        print(f"Mutation events: {len(events)} (substitutions={substitutions}, insertions={insertions}, deletions={deletions})")
        print(f"Variant alignment columns: {len(variants)}")
        print(f"Fully whaleized sequence verified: {reconstructed == whale.sequence}")
        print("\n=== Best Global Alignment ===")
        print(alignment)
        print("=== Mutation IDs ===")
        print(json.dumps([event.event_id for event in events]))
        print("=== Outputs ===")
        for path in (csv_path, json_path, alignment_path, fasta_path):
            print(path.resolve())
        return 0
    except (PipelineError, ValueError, OSError) as exc:
        LOGGER.error("Phase 1 failed: %s", exc)
        return 1


if __name__ == "__main__":
    sys.exit(main())
