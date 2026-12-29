import copy
import tempfile
from pathlib import Path
import unittest

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from heart_orthomap import MappingTable, convert_anndata, expression_similarity_scores, load_mapping, mapping_coverage
from heart_orthomap.convert import require_rna_features


def fixture():
    edges = pd.DataFrame([
        ("m1", "h1", "M1", "H1", 80), ("m2", "h1", "M2", "H1", 90),
        ("m3", "h2", "M3", "H2", 99), ("m4", "h3", "M4", "H3", 60),
        ("m4", "h4", "M4", "H4", 70)],
        columns=["source_id", "target_id", "source_symbol", "target_symbol", "sequence_score"])
    table = MappingTable(edges, "mouse")
    data = ad.AnnData(X=sparse.csr_matrix([[1, 2, 4, 8, 16], [2, 3, 5, 7, 11]]),
        obs=pd.DataFrame({"stage": ["E11.5", "E12.5"], "sample": ["a", "b"]}, index=["cell2", "cell1"]),
        var=pd.DataFrame(index=["m1", "m2", "m3", "m4", "unmapped"]))
    data.layers["counts"] = data.X.copy()
    data.layers["lognorm"] = data.X.astype(float).copy()
    data.obsm["X_umap"] = np.array([[0., 1.], [2., 3.]])
    return data, table


def nucleotide_fixture():
    return pd.DataFrame({"source_id": ["m1", "m2"], "target_id": ["h1", "h1"],
                         "nucleotide_identity_pct": [80, 98], "source_aligned_fraction": [1, .2],
                         "target_aligned_fraction": [.9, 1]})


class ConversionTests(unittest.TestCase):
    def test_sum_sparse_no_source_duplication(self):
        data, table = fixture()
        before = data.copy()
        result = convert_anndata(data, table, strategy="sum", source_ambiguity="drop")
        np.testing.assert_array_equal(result.adata.X.toarray(), [[3, 4], [5, 5]])
        pd.testing.assert_frame_equal(result.adata.obs[before.obs.columns], before.obs)
        np.testing.assert_array_equal(result.adata.obsm["X_umap"], before.obsm["X_umap"])
        self.assertEqual((data.X != before.X).nnz, 0)
        self.assertEqual(result.report["aggregated_human_features"], 1)
        self.assertNotIn("lognorm", result.adata.layers)
        self.assertFalse(result.report["source_count_duplication"])

    def test_one2one_is_default(self):
        data, table = fixture()
        result = convert_anndata(data, table)
        self.assertEqual(result.adata.var_names.tolist(), ["h2"])
        np.testing.assert_array_equal(result.adata.X.toarray(), [[4], [5]])

    def test_layer_audit_reports_only_dropped_named_layers(self):
        data, table = fixture()
        data.layers["extra_counts"] = data.X.copy()
        result = convert_anndata(data, table, strategy="sum", source_ambiguity="drop",
                                 additional_count_layers=("extra_counts",))
        self.assertEqual(result.report["dropped_layers"], ["lognorm"])
        np.testing.assert_array_equal(result.adata.layers["extra_counts"].toarray(),
                                      result.adata.X.toarray())

    def test_raw_x_layer_audit_and_h5ad_roundtrip(self):
        data, table = fixture()
        result = convert_anndata(data, table, counts_layer=None)
        self.assertEqual(result.report["counts_layer"], "X")
        self.assertEqual(result.report["dropped_layers"], ["lognorm"])
        with tempfile.TemporaryDirectory() as temp:
            filename = Path(temp) / "raw_x.h5ad"
            result.adata.write_h5ad(filename)
            recovered = ad.read_h5ad(filename)
            np.testing.assert_array_equal(recovered.X.toarray(), [[4], [5]])
            self.assertEqual(list(recovered.uns["heart_orthomap"]["dropped_layers"]), ["lognorm"])

    def test_ambiguity_requires_explicit_policy(self):
        data, table = fixture()
        with self.assertRaisesRegex(ValueError, "multiple human"):
            convert_anndata(data, table, strategy="sum")

    def test_best_sequence_selects_not_sums(self):
        data, table = fixture()
        result = convert_anndata(data, table, strategy="best_sequence", source_ambiguity="drop")
        np.testing.assert_array_equal(result.adata.X.toarray(), [[2, 4], [3, 5]])
        self.assertEqual(result.report["aggregated_human_features"], 0)

    def test_expression_is_independent_from_sequence(self):
        data, table = fixture()
        scores = pd.DataFrame({"source_id": ["m1", "m2"], "target_id": ["h1", "h1"],
                               "expression_similarity": [.9, .2]})
        result = convert_anndata(data, table, strategy="best_expression", source_ambiguity="drop", scores=scores)
        np.testing.assert_array_equal(result.adata.X.toarray(), [[1, 4], [2, 5]])
        self.assertIn("expression_scores_sha256", result.report)

    def test_numeric_string_scores_are_normalized_before_thresholding(self):
        data, table = fixture()
        scores = pd.DataFrame({"source_id": ["m1", "m2"], "target_id": ["h1", "h1"],
                               "expression_similarity": ["0.9", "0.2"]})
        before = scores.copy(deep=True)
        result = convert_anndata(data, table, strategy="best_expression",
            source_ambiguity="drop", scores=scores, min_score=.5)
        np.testing.assert_array_equal(result.adata.X.toarray(), [[1], [2]])
        pd.testing.assert_frame_equal(scores, before)

    def test_legacy_abundance_selection_not_similarity(self):
        data, table = fixture()
        result = convert_anndata(data, table, strategy="highest_total_expression", source_ambiguity="drop")
        np.testing.assert_array_equal(result.adata.X.toarray(), [[2, 4], [3, 5]])
        self.assertEqual(result.report["aggregated_human_features"], 0)

    def test_context_selects_one_projection_applied_to_all_cells(self):
        data, table = fixture()
        data.layers["counts"] = sparse.csr_matrix([[6, 2, 4, 8, 16], [2, 10, 5, 7, 11]])
        result = convert_anndata(data, table, strategy="highest_total_expression", source_ambiguity="drop",
                                 expression_context=("stage", "E11.5"))
        self.assertEqual(result.adata.obs_names.tolist(), data.obs_names.tolist())
        np.testing.assert_array_equal(result.adata.X.toarray(), [[6, 4], [2, 5]])
        self.assertEqual(result.report["expression_context"]["cells"], 1)
        with self.assertRaisesRegex(ValueError, "No cells"):
            convert_anndata(data, table, strategy="highest_total_expression", expression_context=("stage", "E9"))

    def test_nucleotide_is_independent_and_alignment_coverage_matters(self):
        data, table = fixture()
        scores = nucleotide_fixture()
        kwargs = dict(strategy="best_nucleotide", source_ambiguity="drop", nucleotide_provenance="test CDS alignments")
        result = convert_anndata(data, table, nucleotide_scores=scores, **kwargs)
        np.testing.assert_array_equal(result.adata.X.toarray(), [[1, 4], [2, 5]])
        self.assertIn("nucleotide_scores_sha256", result.report)
        self.assertEqual(result.report["nucleotide_score_provenance"]["scored_pairs"], 2)
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "mapped.h5ad"
            result.adata.write_h5ad(path)
            self.assertEqual(ad.read_h5ad(path).uns["heart_orthomap"]["nucleotide_scores_sha256"],
                             result.report["nucleotide_scores_sha256"])
        with self.assertRaisesRegex(ValueError, "Missing comparison scores"):
            convert_anndata(data, table, nucleotide_scores=scores.iloc[:1], **kwargs)
        with self.assertRaisesRegex(ValueError, "explicit nucleotide scores"):
            convert_anndata(data, table, **kwargs)

    def test_invalid_nucleotide_schema(self):
        data, table = fixture()
        scores = nucleotide_fixture()
        for invalid in (scores.assign(source_aligned_fraction=100), scores.assign(nucleotide_identity_pct=np.nan),
                        scores.assign(source_aligned_fraction=True), scores.assign(nucleotide_identity_pct=80+7j),
                        scores.assign(nucleotide_identity_pct=pd.to_datetime([80, 98], unit="ns")),
                        scores.assign(nucleotide_identity_pct=pd.to_timedelta([80, 98], unit="ns")),
                        scores.assign(target_id="not_in_mapping"), pd.concat([scores, scores])):
            with self.assertRaises(ValueError):
                convert_anndata(data, table, strategy="best_nucleotide", nucleotide_scores=invalid,
                                nucleotide_provenance="test CDS alignments", source_ambiguity="drop")

    def test_coverage_has_unique_gene_denominators_and_distinct_scopes(self):
        data, table = fixture()
        result = convert_anndata(data, table, strategy="sum", source_ambiguity="drop")
        coverage = mapping_coverage(table, result).set_index(["perspective", "scope", "mapping_class"])
        self.assertEqual(coverage.loc[("human", "candidate_graph", "Many2One"), "genes"], 2)
        self.assertEqual(coverage.loc[("mouse", "candidate_graph", "One2Many"), "genes"], 1)
        self.assertEqual(coverage.loc[("human", "realized_projection", "One2Many"), "genes"], 1)
        self.assertEqual(coverage.loc[("human", "realized_projection", "One2One"), "denominator_genes"], 2)
        np.testing.assert_allclose(coverage.fraction.groupby(level=[0, 1]).sum(), 1)

    def test_coverage_rejects_unrelated_graph_with_the_same_gene_ids(self):
        data, table = fixture()
        result = convert_anndata(data, table, strategy="sum", source_ambiguity="drop")
        changed = table.edges.assign(target_id=table.edges.target_id.replace({"h1": "h2", "h2": "h1"}),
                                     target_symbol=table.edges.target_symbol.replace({"H1": "H2", "H2": "H1"}))
        with self.assertRaisesRegex(ValueError, "mapping graph"):
            mapping_coverage(MappingTable(changed, "mouse"), result)

    def test_expression_context_does_not_coerce_non_string_labels(self):
        data, table = fixture()
        data.obs["context"] = ["1", 1]
        data.layers["counts"] = sparse.csr_matrix([[6, 2, 4, 8, 16], [2, 10, 5, 7, 11]])
        result = convert_anndata(data, table, strategy="highest_total_expression", source_ambiguity="drop",
                                 expression_context=("context", "1"))
        self.assertEqual(result.report["expression_context"]["cells"], 1)
        np.testing.assert_array_equal(result.adata.X.toarray(), [[6, 4], [2, 5]])
        data.obs["context"] = pd.to_datetime(["2025-01-01", "2025-02-01"])
        with self.assertRaisesRegex(ValueError, "No cells"):
            convert_anndata(data, table, strategy="highest_total_expression",
                            expression_context=("context", "2025-01-01"))

    def test_missing_or_tied_scores_not_arbitrarily_resolved(self):
        data, table = fixture()
        for value in (80, np.nan):
            frame = table.edges.copy()
            frame.loc[frame.source_id == "m2", "sequence_score"] = value
            changed = MappingTable(frame, "mouse")
            with self.assertRaises(ValueError):
                convert_anndata(data, changed, strategy="best_sequence", source_ambiguity="drop")
            result = convert_anndata(data, changed, strategy="best_sequence", source_ambiguity="drop", tie_policy="drop")
            self.assertEqual(result.adata.var_names.tolist(), ["h2"])

    def test_repeated_edges_do_not_double_counts(self):
        data, table = fixture()
        doubled = MappingTable(pd.concat([table.edges, table.edges]), "mouse")
        expected = convert_anndata(data, table, strategy="sum", source_ambiguity="drop")
        observed = convert_anndata(data, doubled, strategy="sum", source_ambiguity="drop")
        np.testing.assert_array_equal(expected.adata.X.toarray(), observed.adata.X.toarray())

    def test_conflicting_duplicate_edges_and_types_fail(self):
        _, table = fixture()
        different = table.edges.iloc[[0]].copy()
        different.sequence_score = 0
        with self.assertRaises(ValueError):
            MappingTable(pd.concat([table.edges, different]), "mouse")
        changed = table.edges.copy()
        changed.human_perspective_type = "One2One"
        with self.assertRaises(ValueError):
            MappingTable(changed, "mouse")

    def test_dense_and_h5ad_roundtrip(self):
        data, table = fixture()
        data.layers["counts"] = data.X.toarray()
        result = convert_anndata(data, table, strategy="sum", source_ambiguity="drop", output_ids="symbol")
        self.assertEqual(result.adata.var_names.tolist(), ["H1", "H2"])
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "mapped.h5ad"
            result.adata.write_h5ad(path)
            recovered = ad.read_h5ad(path)
            np.testing.assert_array_equal(recovered.X.toarray(), result.adata.X.toarray())
            pd.testing.assert_frame_equal(recovered.obs, result.adata.obs)

    def test_invalid_counts_and_ids_fail(self):
        data, table = fixture()
        for value in (-1., .5, np.nan, np.inf, float(2**53)):
            bad = data.copy()
            matrix = bad.X.astype(float).toarray()
            matrix[0, 0] = value
            bad.layers["counts"] = matrix
            with self.subTest(value=value), self.assertRaises(ValueError):
                convert_anndata(bad, table)
        bad = data.copy()
        bad.var_names = ["m1", "m1", "m3", "m4", "unmapped"]
        with self.assertRaises(ValueError):
            convert_anndata(bad, table)

    def test_symbol_and_feature_key_inputs(self):
        data, table = fixture()
        data.var["symbols"] = ["M1", "M2", "M3", "M4", "Unknown"]
        result = convert_anndata(data, table, feature_key="symbols", feature_type="symbol")
        self.assertEqual(result.adata.var_names.tolist(), ["h2"])

    def test_symbol_ambiguity_is_local_but_degrees_are_global(self):
        data, table = fixture()
        edges = table.edges.copy()
        edges["source_symbol"] = edges.source_symbol.replace({"M2": "Shared", "M4": "Shared", "M3": "Myh6"})
        table = MappingTable(edges, "mouse")
        data = data[:, ["m1", "m3"]].copy()
        stable = convert_anndata(data, table)
        data.var_names = ["M1", "Myh6"]
        result = convert_anndata(data, table, feature_type="symbol")
        self.assertEqual(result.adata.var_names.tolist(), ["h2"])
        np.testing.assert_array_equal(result.adata.X.toarray(), [[4], [5]])
        self.assertEqual(result.decisions.set_index("source_id").loc["m1", "target_degree"], 2)
        self.assertEqual(result.report["candidate_graph_sha256"], stable.report["candidate_graph_sha256"])
        data.var_names = ["Shared", "Myh6"]
        with self.assertRaisesRegex(ValueError, "not unique stable IDs"):
            convert_anndata(data, table, feature_type="symbol", source_ambiguity="drop")

    def test_mixed_features_rejected_before_library_sizes_and_scoring(self):
        _, table = fixture()
        rna = ad.AnnData(X=sparse.csr_matrix([[1, 9], [2, 8], [3, 7]]),
                         var=pd.DataFrame(index=["m3", "other"]))
        rna.layers["counts"] = rna.X.copy()
        rna.var["feature_types"] = "Gene Expression"
        reference = rna.copy()
        reference.var_names = ["h2", "other"]
        mixed = ad.AnnData(X=sparse.csr_matrix([[1, 9, 0], [2, 8, 20], [3, 7, 90]]),
                           var=pd.DataFrame(index=["m3", "other", "chr1:1-1000"]))
        mixed.layers["counts"] = mixed.X.copy()
        mixed.var["feature_types"] = pd.Categorical(["Gene Expression", "Gene Expression", "Peaks"])
        groups = ["a", "b", "c"]
        np.testing.assert_array_equal(convert_anndata(rna, table).adata.obs.heart_orthomap_input_library_size,
                                      [10, 10, 10])
        with self.assertRaisesRegex(ValueError, "RNA"):
            convert_anndata(mixed, table)
        for left, right in ((mixed, reference), (rna, mixed)):
            with self.assertRaisesRegex(ValueError, "RNA"):
                expression_similarity_scores(left, right, table, source_groups=groups,
                                             reference_groups=groups, min_cells=1)

    def test_rna_feature_annotations(self):
        data, _ = fixture()
        for key in ("feature_types", "feature_type", "modality"):
            with self.subTest(key=key):
                data.var[key] = ["RNA", "GEX", "Gene Expression", "rna", "gex"]
                require_rna_features(data)
                data.var[key] = ["RNA"] * 4 + ["ATAC"]
                with self.assertRaisesRegex(ValueError, "RNA"):
                    require_rna_features(data)
                del data.var[key]

    def test_version_stripping_collision_fails(self):
        data, table = fixture()
        data.var_names = ["ENSMUSG1.1", "ENSMUSG1.2", "m3", "m4", "unmapped"]
        with self.assertRaises(ValueError):
            convert_anndata(data, table, strip_ensembl_versions=True)

    def test_constant_expression_profiles_missing_not_zero(self):
        source = ad.AnnData(X=sparse.csr_matrix([[1, 9], [1, 9], [1, 9]]),
            obs=pd.DataFrame(index=["a", "b", "c"]), var=pd.DataFrame(index=["m", "other"]))
        source.layers["counts"] = source.X.copy()
        reference = source.copy()
        reference.var_names = ["h", "other"]
        mapping = MappingTable(pd.DataFrame([("m", "h", "M", "H")], columns=["source_id", "target_id", "source_symbol", "target_symbol"]), "mouse")
        result = expression_similarity_scores(source, reference, mapping, source_groups=["g1", "g2", "g3"],
            reference_groups=["g1", "g2", "g3"], min_cells=1)
        self.assertTrue(np.isnan(result.expression_similarity.iloc[0]))

    def test_unequal_group_sizes_do_not_turn_roundoff_into_correlation(self):
        _, table = fixture()
        sizes = (10, 20, 30)
        groups = np.repeat(["a", "b", "c"], sizes)
        source = ad.AnnData(X=sparse.csr_matrix(np.repeat([[1, 1, 8], [1, 2, 7], [1, 4, 5]], sizes, axis=0)),
                            var=pd.DataFrame(index=["m1", "m2", "other"]))
        source.layers["counts"] = source.X.copy()
        reference = ad.AnnData(X=sparse.csr_matrix([[1, 9]] * len(groups)),
                               var=pd.DataFrame(index=["h1", "other"]))
        reference.layers["counts"] = reference.X.copy()
        kwargs = dict(source_groups=groups, reference_groups=groups)
        scores = expression_similarity_scores(source, reference, table, **kwargs)
        self.assertEqual(len(scores), 2)
        self.assertTrue(scores.expression_similarity.isna().all())
        with self.assertRaisesRegex(ValueError, "Missing comparison scores"):
            convert_anndata(source, table, strategy="best_expression", scores=scores, min_score=.95)

        reference.layers["counts"] = sparse.csr_matrix(np.repeat([[1, 9], [2, 8], [4, 6]], sizes, axis=0))
        scores = expression_similarity_scores(source, reference, table, **kwargs).set_index("source_id")
        self.assertTrue(np.isnan(scores.loc["m1", "expression_similarity"]))
        self.assertAlmostEqual(scores.loc["m2", "expression_similarity"], 1.)

    def test_groups_and_score_provenance(self):
        data, table = fixture()
        with self.assertRaises(ValueError):
            expression_similarity_scores(data, data, table, source_groups=["g", "g"], reference_groups=["g", "g"])
        with self.assertRaises(ValueError):
            convert_anndata(data, table, strategy="best_expression", source_ambiguity="drop")


if __name__ == "__main__":
    unittest.main()
