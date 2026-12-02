"""Regression checks for the optional transcriptome-wide CSS mode.

Run with: python -m unittest test_transcriptome_css.py
"""

import unittest

import pandas as pd

from t2aop_engine import (
    WHOLE_TRANSCRIPTOME_SET,
    build_sample_dict,
    build_transcriptome_mapping,
    compute_cosine_similarity_by_set,
)


class TranscriptomeCssTests(unittest.TestCase):
    def setUp(self):
        self.deseq = pd.DataFrame([
            ("S1", "A", 1.0, 0.01),
            ("S1", "B", 1.0, 0.01),
            ("S1", "C", 1.0, 1e-10),
            ("S1", "D", 1.0, 0.01),
            ("S2", "A", 1.0, 0.01),
            ("S2", "B", -1.0, 0.01),
            ("S2", "C", 1.0, 1e-10),
        ], columns=["sample", "gene_symbol", "log2FoldChange", "padj"])
        self.mapped = pd.DataFrame({
            "gene_symbol": ["A", "B"],
            "gene_set": ["MCGT", "MCGT"],
        })
        self.samples = build_sample_dict(self.deseq)

    def calculate(self, common_only=True, max_weight=5):
        transcriptome = build_transcriptome_mapping(self.deseq)
        both = pd.concat([self.mapped, transcriptome], ignore_index=True)
        return compute_cosine_similarity_by_set(
            self.samples, both, set_col="gene_set",
            common_genes_only=common_only, max_weight=max_weight,
            min_genes=2,
            return_diagnostics=True,
        )

    def test_all_measured_genes_include_unmapped_genes(self):
        mapping = build_transcriptome_mapping(self.deseq)
        self.assertEqual(set(mapping.gene_symbol), {"A", "B", "C", "D"})
        self.assertEqual(set(mapping.gene_set), {WHOLE_TRANSCRIPTOME_SET})

    def test_common_genes_and_weight_cap(self):
        matrices, diagnostics = self.calculate(common_only=True, max_weight=5)
        self.assertAlmostEqual(matrices["MCGT"].loc["S1", "S2"], 0.0)
        # C is absent from MCGT, but included in the transcriptome-wide CSS.
        # A and B have weights 2; C's weight is capped at 5.
        self.assertAlmostEqual(
            matrices[WHOLE_TRANSCRIPTOME_SET].loc["S1", "S2"], 25 / 33
        )
        whole = diagnostics[diagnostics.gene_set == WHOLE_TRANSCRIPTOME_SET]
        self.assertEqual(set(whole.n_genes_used), {3})  # D absent from S2

        capped2, _ = self.calculate(common_only=True, max_weight=2)
        self.assertAlmostEqual(
            capped2[WHOLE_TRANSCRIPTOME_SET].loc["S1", "S2"], 1 / 3
        )

    def test_union_includes_missing_genes_as_zeros(self):
        matrices, diagnostics = self.calculate(common_only=False)
        whole = diagnostics[diagnostics.gene_set == WHOLE_TRANSCRIPTOME_SET]
        self.assertEqual(set(whole.n_genes_used), {4})
        self.assertLess(
            matrices[WHOLE_TRANSCRIPTOME_SET].loc["S1", "S2"], 25 / 33
        )


if __name__ == "__main__":
    unittest.main()
