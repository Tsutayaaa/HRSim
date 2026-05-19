"""Homologous recombination logic for HRSim."""

from __future__ import annotations

from typing import Iterable, List, Sequence, Tuple

from hrsim.models import DNAState, Segment


class RecombinationEngine:
    """Execute simple homologous recombination between two DNA states."""

    @staticmethod
    def recombine(
        left_state: DNAState,
        right_state: DNAState,
        left_h_index: int,
        right_h_index: int,
        *,
        outcome_names: Tuple[str, str] | None = None,
    ) -> Tuple[DNAState, DNAState]:
        """Perform HR between two DNA molecules."""

        left_h = left_state.segments[left_h_index]
        right_h = right_state.segments[right_h_index]

        if left_h.strand != right_h.strand:
            raise ValueError(
                "Homologous recombination requires homologous segments with the "
                f"same orientation, got {left_h.strand!r} and {right_h.strand!r}."
            )

        if left_h.oriented_sequence() != right_h.oriented_sequence():
            raise ValueError(
                "Homologous segments do not match by sequence identity in their "
                "current orientation."
            )

        left_prefix, left_suffix = RecombinationEngine._split_flanks(
            left_state.segments, left_h_index
        )
        right_prefix, right_suffix = RecombinationEngine._split_flanks(
            right_state.segments, right_h_index
        )

        left_name, right_name = outcome_names or (
            f"{left_state.name}_x_{right_state.name}_1",
            f"{left_state.name}_x_{right_state.name}_2",
        )

        recombined_left = DNAState(
            segments=list(left_prefix) + [left_h] + list(right_suffix),
            name=left_name,
        )
        recombined_right = DNAState(
            segments=list(right_prefix) + [right_h] + list(left_suffix),
            name=right_name,
        )
        return recombined_left, recombined_right

    @staticmethod
    def simulate_all_pairs(
        states: Sequence[DNAState],
        homologous_pairs: Iterable[Tuple[int, int, int, int]],
    ) -> List[Tuple[DNAState, DNAState]]:
        """Run multiple HR simulations from explicit homologous pair indexes."""

        outcomes: List[Tuple[DNAState, DNAState]] = []
        for left_state_idx, right_state_idx, left_h_idx, right_h_idx in homologous_pairs:
            outcomes.append(
                RecombinationEngine.recombine(
                    states[left_state_idx],
                    states[right_state_idx],
                    left_h_idx,
                    right_h_idx,
                )
            )
        return outcomes

    @staticmethod
    def _split_flanks(
        segments: Sequence[Segment], homologous_index: int
    ) -> Tuple[Sequence[Segment], Sequence[Segment]]:
        if homologous_index < 0 or homologous_index >= len(segments):
            raise IndexError(
                f"Homologous segment index {homologous_index} is out of range."
            )
        return segments[:homologous_index], segments[homologous_index + 1 :]
