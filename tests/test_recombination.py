"""Tests for the HRSim recombination core."""

from __future__ import annotations

import unittest

from hrsim.examples import build_example_states
from hrsim.models import DNAState, Segment
from hrsim.recombination import RecombinationEngine


class RecombinationEngineTests(unittest.TestCase):
    def test_recombine_swaps_flanks_and_preserves_homology(self) -> None:
        genome, plasmid = build_example_states()

        recombinant_1, recombinant_2 = RecombinationEngine.recombine(
            genome,
            plasmid,
            left_h_index=1,
            right_h_index=1,
            outcome_names=("A-H-D", "C-H-B"),
        )

        self.assertEqual(["A", "H1", "D"], [segment.id for segment in recombinant_1.segments])
        self.assertEqual(["C", "H2", "B"], [segment.id for segment in recombinant_2.segments])
        self.assertEqual("ATGCAAGGGTTTCCCGACTGA", recombinant_1.get_sequence())
        self.assertEqual("CCGAATGGGTTTCCCTTAACG", recombinant_2.get_sequence())
        self.assertEqual("genome", recombinant_1.segments[0].source)
        self.assertEqual("plasmid", recombinant_1.segments[2].source)

    def test_recombine_rejects_opposite_orientations(self) -> None:
        left = DNAState(
            name="left",
            segments=[
                Segment(id="A", sequence="AAAA", source="genome"),
                Segment(id="H1", sequence="GGGTTT", source="genome", strand="+"),
                Segment(id="B", sequence="CCCC", source="genome"),
            ],
        )
        right = DNAState(
            name="right",
            segments=[
                Segment(id="C", sequence="TTTT", source="plasmid"),
                Segment(id="H2", sequence="AAACCC", source="plasmid", strand="-"),
                Segment(id="D", sequence="GGGG", source="plasmid"),
            ],
        )

        with self.assertRaisesRegex(ValueError, "same orientation"):
            RecombinationEngine.recombine(left, right, 1, 1)

    def test_recombine_rejects_sequence_mismatch(self) -> None:
        left = DNAState(
            name="left",
            segments=[
                Segment(id="A", sequence="AAAA", source="genome"),
                Segment(id="H1", sequence="GGGTTT", source="genome"),
                Segment(id="B", sequence="CCCC", source="genome"),
            ],
        )
        right = DNAState(
            name="right",
            segments=[
                Segment(id="C", sequence="TTTT", source="plasmid"),
                Segment(id="H2", sequence="GGGTTA", source="plasmid"),
                Segment(id="D", sequence="GGGG", source="plasmid"),
            ],
        )

        with self.assertRaisesRegex(ValueError, "do not match"):
            RecombinationEngine.recombine(left, right, 1, 1)

    def test_simulate_all_pairs_runs_multiple_requests(self) -> None:
        genome, plasmid = build_example_states()
        outcomes = RecombinationEngine.simulate_all_pairs(
            [genome, plasmid],
            [(0, 1, 1, 1)],
        )

        self.assertEqual(1, len(outcomes))
        self.assertEqual("genome_x_plasmid_1", outcomes[0][0].name)
        self.assertEqual("genome_x_plasmid_2", outcomes[0][1].name)


if __name__ == "__main__":
    unittest.main()
