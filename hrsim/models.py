"""Core data models for HRSim."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List


COMPLEMENT_TABLE = str.maketrans("ACGTacgtnN", "TGCAtgcanN")


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return sequence.translate(COMPLEMENT_TABLE)[::-1]


def normalize_sequence(sequence: str) -> str:
    """Normalize raw sequence text into uppercase DNA characters."""
    return "".join(sequence.split()).upper()


@dataclass(frozen=True)
class Segment:
    """A traceable DNA segment."""

    id: str
    sequence: str
    source: str
    strand: str = "+"

    def __post_init__(self) -> None:
        normalized = normalize_sequence(self.sequence)
        if not normalized:
            raise ValueError(f"Segment {self.id!r} has an empty sequence.")
        if self.strand not in {"+", "-"}:
            raise ValueError(
                f"Segment {self.id!r} has invalid strand {self.strand!r}; "
                "expected '+' or '-'."
            )
        object.__setattr__(self, "sequence", normalized)

    def oriented_sequence(self) -> str:
        """Return the sequence as seen in the current orientation."""
        if self.strand == "+":
            return self.sequence
        return reverse_complement(self.sequence)

    def with_strand(self, strand: str) -> "Segment":
        """Clone the segment with a different strand."""
        return Segment(
            id=self.id,
            sequence=self.sequence,
            source=self.source,
            strand=strand,
        )


@dataclass
class DNAState:
    """An ordered DNA molecule described by segments."""

    segments: List[Segment] = field(default_factory=list)
    name: str = "unnamed"

    def get_sequence(self) -> str:
        """Return the concatenated sequence with each segment's orientation."""
        return "".join(segment.oriented_sequence() for segment in self.segments)

    def describe(self) -> str:
        """Return a concise textual representation for reporting."""
        parts = [
            f"{segment.id}[{segment.source},{segment.strand}]"
            for segment in self.segments
        ]
        return f"{self.name}: " + " - ".join(parts)

    def copy(self, *, name: str | None = None) -> "DNAState":
        """Return a shallow copy of the DNA state."""
        return DNAState(segments=list(self.segments), name=name or self.name)
