"""Sparse, no-duplication count projections; raw inputs are never modified."""
from copy import deepcopy
from dataclasses import dataclass
import hashlib
from numbers import Number
import re

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from .mapping import MappingTable, _canonical, _graph_sha256

STRATEGIES = ("one2one", "sum", "best_sequence", "best_expression",
              "highest_total_expression", "best_nucleotide")
PAIR = ["source_id", "target_id"]
NUCLEOTIDE_COLUMNS = ["nucleotide_identity_pct", "source_aligned_fraction", "target_aligned_fraction"]


@dataclass
class ConversionResult:
    adata: ad.AnnData
    decisions: pd.DataFrame
    report: dict


def require_rna_features(adata):
    """Validate declared feature modalities without subsetting the native RNA axis."""
    for key in ("feature_types", "feature_type", "modality"):
        if key not in adata.var:
            continue
        labels = adata.var[key].astype("string").str.strip().str.casefold()
        if not labels.isin(["gene expression", "gex", "rna"]).all():
            raise ValueError(f"RNA-only input required: .var[{key!r}] contains non-RNA or unknown "
                             "feature types. Supply the full native Gene Expression axis without peaks.")


def raw_counts(matrix):
    if sparse.issparse(matrix):
        if not getattr(matrix, "has_canonical_format", True):
            raise ValueError("Canonical sparse counts required; resolve duplicate sparse entries first")
        values = matrix.data
    else:
        matrix = np.asarray(matrix)
        if matrix.ndim != 2:
            raise ValueError("Expected a cells-by-genes matrix")
        values = matrix.ravel()
    if (not np.issubdtype(values.dtype, np.number) or np.iscomplexobj(values)
            or not np.isfinite(values).all() or (values < 0).any()
            or (values != np.floor(values)).any() or (values >= 2**53).any()):
        raise ValueError("Nonnegative finite raw integer counts below 2**53 required, not normalized/log values")
    largest = int(values.max()) if len(values) else 0
    if largest * matrix.shape[1] > np.iinfo(np.int64).max:
        raise ValueError("Potential int64 count overflow; no unsafe projection")
    return sparse.csr_matrix(matrix, dtype=np.int64, copy=True)


def _feature_axis(adata, feature_key, strip_versions):
    ids = pd.Index(adata.var_names if feature_key is None else adata.var[feature_key])
    if ids.hasnans or not all(isinstance(x, str) and x for x in ids):
        raise ValueError("Feature IDs must be nonempty strings")
    if strip_versions:
        ids = pd.Index([re.sub(r"^(ENS[A-Z]*G\d+)\.\d+$", r"\1", x) for x in ids])
    if not ids.is_unique:
        raise ValueError("Duplicate input features are not silently merged, including version-stripped collisions")
    return ids


def _nucleotide_scores(scores, edges):
    columns = PAIR + NUCLEOTIDE_COLUMNS
    if not set(columns).issubset(scores.columns):
        raise ValueError("Missing nucleotide score columns: " + ", ".join(columns))
    scores = scores[columns].copy()
    if scores.empty or scores[PAIR].isna().any().any() or scores.duplicated(PAIR).any():
        raise ValueError("Nucleotide scores need nonempty unique source_id/target_id pairs")
    if not pd.MultiIndex.from_frame(scores[PAIR]).isin(pd.MultiIndex.from_frame(edges[PAIR])).all():
        raise ValueError("Nucleotide scores contain stable-ID pairs outside the selected mapping")
    for name, limit in zip(NUCLEOTIDE_COLUMNS, (100, 1, 1)):
        if any(not isinstance(v, (str, Number)) or isinstance(v, (bool, np.bool_, np.timedelta64))
               for v in scores[name]):
            raise ValueError(f"{name} must contain real numbers or numeric strings")
        values = pd.to_numeric(scores[name], errors="raise")
        if np.iscomplexobj(values):
            raise ValueError(f"{name} must contain real numbers, not complex numbers")
        values = values.astype(float)
        if not np.isfinite(values).all() or not values.between(0, limit).all():
            raise ValueError(f"{name} must be finite in [0,{limit}]")
        scores[name] = values
    scores["nucleotide_score"] = scores.nucleotide_identity_pct * scores[NUCLEOTIDE_COLUMNS[1:]].min(axis=1)
    return scores


def convert_anndata(adata, mapping: MappingTable, *, strategy="one2one", counts_layer="counts",
                    feature_key=None, feature_type="ensembl", output_ids="ensembl",
                    source_ambiguity="error", tie_policy="error", scores=None,
                    nucleotide_scores=None, nucleotide_provenance=None, expression_context=None,
                    min_score=None, strip_ensembl_versions=False, additional_count_layers=()):
    """Map mouse/fish raw counts to human, returning a new AnnData and full decisions.

    one2one: final reciprocal pairs only. sum: sum eligible source paralogs.
    Representative strategies select one present source feature per human target.
    expression_context: (obs column, exact value) used to rank by raw abundance.
    The resulting projection is applied to all cells, not just the ranking cells.
    Sources linked to multiple humans are rejected or explicitly dropped in ALL
    modes; this version never copies one source count to several human genes.
    """
    if strategy not in STRATEGIES:
        raise ValueError("Unknown mapping strategy")
    if strategy == "best_nucleotide":
        if nucleotide_scores is None or not isinstance(nucleotide_provenance, str) or not nucleotide_provenance.strip():
            raise ValueError("best_nucleotide requires explicit nucleotide scores and alignment provenance")
    elif nucleotide_scores is not None or nucleotide_provenance is not None:
        raise ValueError("Nucleotide scores and provenance apply only to best_nucleotide")
    if expression_context is not None and strategy != "highest_total_expression":
        raise ValueError("Expression context applies only to highest_total_expression")
    if source_ambiguity not in {"error", "drop"} or tie_policy not in {"error", "drop"}:
        raise ValueError("Ambiguity/tie policies must be error or drop")
    if feature_type not in {"ensembl", "symbol"} or output_ids not in {"ensembl", "symbol"}:
        raise ValueError("Feature/output IDs must be ensembl or symbol")
    if not adata.obs_names.is_unique:
        raise ValueError("Cell barcodes must be unique; no automatic renaming")
    require_rna_features(adata)
    if counts_layer is not None and counts_layer not in adata.layers:
        raise ValueError("Count layer missing; pass counts_layer=None explicitly for raw X")
    matrix = raw_counts(adata.X if counts_layer is None else adata.layers[counts_layer])
    axis = _feature_axis(adata, feature_key, strip_ensembl_versions)
    edges = _canonical(mapping.edges)
    graph_sha = _graph_sha256(edges)
    nucleotide = _nucleotide_scores(nucleotide_scores, edges) if nucleotide_scores is not None else None
    lookup = "source_id" if feature_type == "ensembl" else "source_symbol"
    decisions = edges.loc[edges[lookup].isin(axis)].copy().reset_index(drop=True)
    if feature_type == "symbol" and decisions.groupby("source_symbol").source_id.nunique().gt(1).any():
        raise ValueError("Source symbols are not unique stable IDs; use Ensembl features")
    decisions["input_feature"] = decisions[lookup]
    decisions["input_column"] = axis.get_indexer(decisions[lookup])
    decisions["selected"] = False
    decisions["decision"] = "candidate"
    context_report = None
    if strategy == "highest_total_expression":
        ranking_counts = matrix
        context_report = {"scope": "all_input_cells", "cells": adata.n_obs}
        if expression_context is not None:
            if not isinstance(expression_context, (tuple, list)) or len(expression_context) != 2:
                raise ValueError("Expression context must be (obs column, exact value)")
            key, value = expression_context
            if not isinstance(key, str) or key not in adata.obs or not isinstance(value, str) or not value:
                raise ValueError("Expression context needs an existing obs column and nonempty string value")
            mask = adata.obs[key].map(lambda label: isinstance(label, str) and label == value).fillna(False)
            mask = mask.to_numpy(dtype=bool)
            if not mask.any():
                raise ValueError("No cells in the requested expression context")
            ranking_counts = matrix[mask]
            context_report = {"scope": "obs_subset", "obs_column": key, "value": value,
                              "cells": int(mask.sum())}
        largest = int(ranking_counts.data.max()) if ranking_counts.nnz else 0
        if largest * ranking_counts.shape[0] > np.iinfo(np.int64).max:
            raise ValueError("Potential int64 overflow in context expression totals")
        totals = np.asarray(ranking_counts.sum(axis=0)).ravel()
        if (totals >= 2**53).any():
            raise ValueError("Expression totals exceed exact float score representation")
        decisions["total_expression"] = totals[decisions.input_column]
    if strategy == "one2one":
        removed = decisions.human_perspective_type.ne("One2One")
        decisions.loc[removed, "decision"] = "not_final_reciprocal_One2One"
    active = decisions.decision.eq("candidate")
    ambiguous = active & decisions.source_degree.gt(1)
    if ambiguous.any() and source_ambiguity == "error":
        ids = decisions.loc[ambiguous, "source_id"].unique()[:5]
        raise ValueError("Source genes link to multiple human targets; use source_ambiguity='drop' "
                         "or a reviewed revised mapping. Examples: " + ", ".join(ids))
    decisions.loc[ambiguous, "decision"] = "ambiguous_source_dropped_no_count_duplication"
    if nucleotide is not None:
        decisions = decisions.drop(columns=NUCLEOTIDE_COLUMNS + ["nucleotide_score"], errors="ignore").merge(
            nucleotide, on=PAIR, how="left", validate="one_to_one", sort=False)
    if scores is not None:
        scores = scores.copy(deep=True)
        if strategy != "best_expression":
            raise ValueError("External scores are supported only for best_expression")
        needed = {"source_id", "target_id", "expression_similarity"}
        if not needed.issubset(scores.columns) or scores.duplicated(["source_id", "target_id"]).any():
            raise ValueError("Expression scores need unique source_id/target_id pairs")
        score_values = pd.to_numeric(scores.expression_similarity, errors="raise")
        if np.isinf(score_values).any() or ((score_values.dropna() < -1) | (score_values.dropna() > 1)).any():
            raise ValueError("Expression scores must be correlations in [-1,1], or NaN")
        scores["expression_similarity"] = score_values
        decisions = decisions.drop(columns=["expression_similarity"], errors="ignore").merge(
            scores[list(needed)], on=["source_id", "target_id"], how="left", validate="one_to_one", sort=False)
    score_key = {"best_expression": "expression_similarity", "highest_total_expression": "total_expression",
                 "best_nucleotide": "nucleotide_score"}.get(strategy, "sequence_score")
    if strategy == "best_expression" and score_key not in decisions:
        raise ValueError("best_expression requires explicit matched-group expression-similarity scores")
    if min_score is not None and not np.isfinite(min_score):
        raise ValueError("min_score must be finite")
    active = decisions.decision.eq("candidate")
    for target, group in decisions.loc[active].groupby("target_id", sort=True):
        positions = group.index
        if strategy in {"one2one", "sum"} or len(group) == 1:
            winners = positions
        else:
            if score_key not in group or group[score_key].isna().any():
                if tie_policy == "error":
                    raise ValueError("Missing comparison scores for human target " + target)
                decisions.loc[positions, "decision"] = "missing_comparison_score_target_dropped"
                continue
            values = group[score_key].to_numpy(dtype=float)
            winners = positions[np.isclose(values, values.max(), rtol=0, atol=1e-12)]
            if len(winners) != 1:
                if tie_policy == "error":
                    raise ValueError("Tied best scores for human target " + target)
                decisions.loc[positions, "decision"] = "tied_score_target_dropped"
                continue
            decisions.loc[positions.difference(winners), "decision"] = "lower_representative_score"
        if min_score is not None:
            if strategy in {"one2one", "sum"}:
                raise ValueError("min_score applies only to representative-selection strategies")
            values = decisions.loc[winners, score_key] if score_key in decisions else pd.Series(np.nan, index=winners)
            if values.isna().any() or (values < min_score).any():
                decisions.loc[positions, "decision"] = "below_min_score_target_dropped"
                continue
        decisions.loc[winners, "selected"] = True
        decisions.loc[winners, "decision"] = "selected"
    selected = decisions.loc[decisions.selected].copy()
    if selected.empty:
        raise ValueError("No genes survive the explicit mapping/ambiguity policies")
    if selected.input_column.duplicated().any():
        raise ValueError("A source feature would be counted more than once")
    targets = pd.Index(sorted(selected.target_id.unique()))
    projection = sparse.csr_matrix((np.ones(len(selected), dtype=np.int64),
        (selected.input_column, targets.get_indexer(selected.target_id))), shape=(len(axis), len(targets)))
    mapped = matrix @ projection
    selected_input_counts = np.asarray(matrix[:, selected.input_column].sum(axis=1)).ravel()
    if not np.array_equal(np.asarray(mapped.sum(axis=1)).ravel(), selected_input_counts):
        raise ValueError("Count accounting failed; mapped mass must equal selected input mass")
    metadata = selected.groupby("target_id", sort=True).agg(target_symbol=("target_symbol", "first"),
        source_ids=("source_id", lambda s: ";".join(sorted(s))),
        source_features=("input_feature", lambda s: ";".join(sorted(s))), n_source_features=("source_id", "size"))
    metadata = metadata.loc[targets]
    metadata.index.name = "human_ensembl_id"
    metadata["human_ensembl_id"] = metadata.index
    if output_ids == "symbol":
        symbols = pd.Index(metadata.target_symbol)
        if (symbols == "").any() or not symbols.is_unique:
            raise ValueError("Human symbols are empty/nonunique; keep stable-ID output")
        metadata.index = symbols
    result = ad.AnnData(X=mapped, obs=adata.obs.copy(deep=True), var=metadata,
        obsm={k: deepcopy(v) for k, v in adata.obsm.items()},
        obsp={k: deepcopy(v) for k, v in adata.obsp.items()})
    result.layers["counts"] = mapped.copy()
    for layer in additional_count_layers:
        if layer == "counts" or layer == counts_layer:
            continue
        if layer not in adata.layers:
            raise ValueError("Additional raw count layer is missing: " + layer)
        result.layers[layer] = raw_counts(adata.layers[layer]) @ projection
    library = np.asarray(matrix.sum(axis=1)).ravel()
    reserved = "heart_orthomap_input_library_size"
    if reserved in adata.obs and not np.array_equal(adata.obs[reserved].to_numpy(), library):
        raise ValueError("Reserved input-library column already exists with different values")
    result.obs[reserved] = library
    mapped_sources = set(selected.input_feature)
    report = {"strategy": strategy, "source_species": mapping.source_species, "target_species": "human",
        "counts_layer": "X" if counts_layer is None else counts_layer,
        "feature_type": feature_type, "feature_key": feature_key or "var_names", "output_ids": output_ids,
        "ensembl_version_stripping": strip_ensembl_versions,
        "min_score": "not_requested" if min_score is None else float(min_score),
        "source_ambiguity": source_ambiguity, "tie_policy": tie_policy,
        "input_cells": adata.n_obs, "input_features": adata.n_vars,
        "selected_source_features": len(mapped_sources), "output_human_features": len(targets),
        "aggregated_human_features": int(metadata.n_source_features.gt(1).sum()),
        "unmapped_or_excluded_input_features": len(axis) - len(mapped_sources),
        "cell_barcodes_and_obs_preserved": True, "source_counts_modified": False,
        "source_count_duplication": False, "selected_count_mass_preserved_per_cell": True,
        "mapping": deepcopy(mapping.provenance),
        "candidate_graph_sha256": graph_sha,
        "mapping_rows_quarantined_for_identifier_review": len(mapping.issues),
        "dropped_feature_axis_objects": [k for k, yes in (("raw", adata.raw is not None),
            ("varm", bool(adata.varm)), ("varp", bool(adata.varp))) if yes],
        # AnnData 0.13 includes X as the None key in the layer iterator.
        "dropped_layers": sorted(key for key in adata.layers if key is not None
            and key not in set(additional_count_layers) | {counts_layer, "counts"}),
        "original_uns_not_copied": sorted(adata.uns.keys()),
        "normalization": "No normalization performed. Use original full-native library sizes for comparisons.",
        "obsm_obsp": "Preserved on identical cell axes; native embeddings/graphs are not recomputed",
        "unmapped_input_features": [x for x in axis if x not in mapped_sources]}
    if scores is not None:
        normalized_scores = scores[["source_id", "target_id", "expression_similarity"]].sort_values(
            ["source_id", "target_id"]).to_csv(index=False, sep="\t", lineterminator="\n")
        report["expression_scores_sha256"] = hashlib.sha256(normalized_scores.encode()).hexdigest()
        report["expression_score_provenance"] = deepcopy(scores.attrs.get("heart_orthomap_scoring", {
            "method": "Externally supplied pairwise correlations; caller must retain training/reference provenance"}))
    if nucleotide is not None:
        serialized = nucleotide[PAIR + NUCLEOTIDE_COLUMNS].sort_values(PAIR).to_csv(
            index=False, sep="\t", lineterminator="\n")
        report["nucleotide_scores_sha256"] = hashlib.sha256(serialized.encode()).hexdigest()
        report["nucleotide_score_provenance"] = {
            "alignment": nucleotide_provenance.strip(),
            "ranking": "nucleotide_identity_pct * min(source_aligned_fraction, target_aligned_fraction)",
            "scored_pairs": len(nucleotide),
        }
    if context_report is not None:
        report["expression_context"] = context_report
    result.uns["heart_orthomap"] = deepcopy(report)
    return ConversionResult(result, decisions, report)
