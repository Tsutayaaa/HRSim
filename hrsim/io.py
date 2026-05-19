"""Sequence loading helpers for HRSim."""

from __future__ import annotations

from pathlib import Path

from hrsim.models import normalize_sequence


class SequenceIO:
    """Utilities for loading sequence text from FASTA or GenBank files."""

    @staticmethod
    def load_sequence(path: str | Path) -> str:
        file_path = Path(path)
        suffix = file_path.suffix.lower()

        if suffix in {".fa", ".fasta", ".fna"}:
            return SequenceIO._load_fasta(file_path)
        if suffix in {".gb", ".gbk", ".genbank"}:
            return SequenceIO._load_genbank(file_path)

        raise ValueError(
            f"Unsupported file type for {file_path.name!r}. "
            "Expected FASTA or GenBank."
        )

    @staticmethod
    def _load_fasta(path: Path) -> str:
        lines = path.read_text().splitlines()
        sequence_lines = [line.strip() for line in lines if not line.startswith(">")]
        sequence = normalize_sequence("".join(sequence_lines))
        if not sequence:
            raise ValueError(f"No FASTA sequence content found in {path}.")
        return sequence

    @staticmethod
    def _load_genbank(path: Path) -> str:
        try:
            from Bio import SeqIO  # type: ignore
        except ImportError as exc:
            raise ImportError(
                "GenBank parsing requires Biopython. Install it with "
                "`pip install biopython` or provide FASTA input instead."
            ) from exc

        with path.open() as handle:
            record = SeqIO.read(handle, "genbank")
        sequence = normalize_sequence(str(record.seq))
        if not sequence:
            raise ValueError(f"No GenBank sequence content found in {path}.")
        return sequence
