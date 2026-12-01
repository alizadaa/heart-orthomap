"""Count genes, rather than edges, from either side of a mapping graph."""

import pandas as pd

from .mapping import _canonical, _graph_sha256

CLASSES = ("One2One", "One2Many", "Many2One", "Many2Many")


def _classify(edges, focal, partner):
    degrees = edges.groupby(f"{focal}_id")[[f"{focal}_degree", f"{partner}_degree"]].max()
    return pd.Series([
        ("One" if opposite == 1 else "Many") + "2" + ("One" if own == 1 else "Many")
        for own, opposite in degrees.itertuples(index=False, name=None)
    ], index=degrees.index, dtype=str)


def mapping_coverage(mapping, conversion=None):
    """Count distinct stable IDs by perspective and mapping stage.

    The second term is the number of partners of the focal gene. The first is
    the largest reciprocal degree among those partners. Each gene counts once
    per perspective and scope. Figures should compare like scopes only.
    """
    candidate = _canonical(mapping.edges)
    if conversion is not None and (conversion.report["source_species"] != mapping.source_species
            or conversion.report.get("candidate_graph_sha256") != _graph_sha256(candidate)):
        raise ValueError("Conversion does not belong to this candidate mapping graph")
    used = None if conversion is None else conversion.decisions.loc[conversion.decisions.selected].copy()
    records = []
    for species, focal, partner in (("human", "target", "source"), (mapping.source_species, "source", "target")):
        classes = _classify(candidate, focal, partner)
        scopes = {"candidate_graph": classes}
        if used is not None:
            scopes["selected_genes_original_class"] = classes.loc[used[f"{focal}_id"].unique()]
            realized = used.assign(source_degree=used.groupby("source_id").target_id.transform("nunique"),
                                   target_degree=used.groupby("target_id").source_id.transform("nunique"))
            scopes["realized_projection"] = _classify(realized, focal, partner)
        for scope, labels in scopes.items():
            for label, count in labels.value_counts().reindex(CLASSES, fill_value=0).items():
                records.append({"source_species": mapping.source_species, "target_species": "human",
                                "perspective": species,
                                "strategy": "not_applied" if conversion is None else conversion.report["strategy"],
                                "scope": scope, "mapping_class": label, "genes": int(count),
                                "denominator_genes": len(labels), "fraction": int(count) / len(labels) if len(labels) else 0.0})
    return pd.DataFrame(records)
