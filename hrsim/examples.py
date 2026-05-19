"""Example builders and demos for HRSim."""

from __future__ import annotations

from typing import Tuple

from hrsim.models import DNAState, Segment
from hrsim.recombination import RecombinationEngine


def build_example_states() -> Tuple[DNAState, DNAState]:
    """Create the canonical A-H-B and C-H-D example."""
    genome = DNAState(
        name="genome",
        segments=[
            Segment(id="A", sequence="ATGCAA", source="genome", strand="+"),
            Segment(id="H1", sequence="GGGTTTCCC", source="genome", strand="+"),
            Segment(id="B", sequence="TTAACG", source="genome", strand="+"),
        ],
    )
    plasmid = DNAState(
        name="plasmid",
        segments=[
            Segment(id="C", sequence="CCGAAT", source="plasmid", strand="+"),
            Segment(id="H2", sequence="GGGTTTCCC", source="plasmid", strand="+"),
            Segment(id="D", sequence="GACTGA", source="plasmid", strand="+"),
        ],
    )
    return genome, plasmid


def demo() -> None:
    """Run a small end-to-end demonstration."""
    genome, plasmid = build_example_states()

    print("Input states")
    print(genome.describe())
    print(f"  sequence: {genome.get_sequence()}")
    print(plasmid.describe())
    print(f"  sequence: {plasmid.get_sequence()}")
    print()

    recombinant_1, recombinant_2 = RecombinationEngine.recombine(
        genome,
        plasmid,
        left_h_index=1,
        right_h_index=1,
        outcome_names=("A-H-D", "C-H-B"),
    )

    print("Recombination outcomes")
    print(recombinant_1.describe())
    print(f"  sequence: {recombinant_1.get_sequence()}")
    print(recombinant_2.describe())
    print(f"  sequence: {recombinant_2.get_sequence()}")
