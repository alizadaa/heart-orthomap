#!/usr/bin/env python3
"""Compare CDS and bundled Ensembl winners over identical competitive pairs."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from heart_orthomap import load_bundled_mapping, load_mapping
from heart_orthomap.mapping import file_sha256

COMPARISON_COLUMNS = ("human_id", "human_symbol", "candidates", "cds_status", "ensembl_status",
                      "cds_source_id", "ensembl_source_id", "cds_source_symbol",
                      "ensembl_source_symbol", "comparison")


def winner(values):
    valid = values.dropna()
    if len(valid) < len(values):
        return "incomplete", ""
    top = valid.index[np.isclose(valid, valid.max(), rtol=0, atol=1e-12)]
    return ("unique", top[0]) if len(top) == 1 else ("tied", "")


def compare(edges, audit):
    candidates = edges.loc[edges.source_degree.eq(1)]
    candidates = candidates.loc[candidates.groupby("target_id").source_id.transform("size").gt(1)]
    expected = pd.MultiIndex.from_frame(candidates[["source_id", "target_id"]])
    actual = pd.MultiIndex.from_frame(audit[["source_id", "target_id"]])
    if not actual.is_unique or not expected.isin(actual).all():
        raise ValueError("Audit does not cover each competitive pair exactly once")
    frame = candidates.merge(audit[["source_id", "target_id", "status", "nucleotide_score"]],
                             on=["source_id", "target_id"], how="left", validate="one_to_one")
    if "sequence_score" not in frame:
        frame["sequence_score"] = np.nan
    frame.loc[frame.status.ne("scored"), "nucleotide_score"] = np.nan
    records = []
    for target, available in frame.groupby("target_id", sort=True):
        group = available.set_index("source_id")
        cds_status, cds_id = winner(group.nucleotide_score)
        ensembl_status, ensembl_id = winner(group.sequence_score)
        records.append(dict(human_id=target, human_symbol=group.target_symbol.iloc[0], candidates=len(group),
                            cds_status=cds_status, ensembl_status=ensembl_status,
                            cds_source_id=cds_id, ensembl_source_id=ensembl_id,
                            cds_source_symbol=group.source_symbol[cds_id] if cds_id else "",
                            ensembl_source_symbol=group.source_symbol[ensembl_id] if ensembl_id else "",
                            comparison=("same" if cds_id == ensembl_id else "different")
                            if cds_id and ensembl_id else "not_comparable"))
    return pd.DataFrame.from_records(records, columns=COMPARISON_COLUMNS)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", choices=("mouse", "zebrafish"), required=True)
    parser.add_argument("--mapping", type=Path)
    parser.add_argument("--audit-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    mapping = load_mapping(args.mapping, args.species) if args.mapping else load_bundled_mapping(args.species)
    audit_path = args.audit_dir / "cds_pair_audit.tsv.gz"
    receipt = json.loads((args.audit_dir / "receipt.json").read_text())
    if (receipt["source_species"] != args.species or receipt["mapping"] != mapping.provenance
            or receipt["output_sha256"][audit_path.name] != file_sha256(audit_path)):
        raise ValueError("CDS audit source or mapping does not match the pinned receipt")
    rows = compare(mapping.edges, pd.read_csv(audit_path, sep="\t"))
    args.out.mkdir(parents=True, exist_ok=False)
    rows.to_csv(args.out / "winner_comparison.tsv", sep="\t", index=False)
    stats = {col: {str(k): int(v) for k, v in rows[col].value_counts().items()}
             for col in ("cds_status", "ensembl_status", "comparison")}
    summary = {"species": args.species, "competitive_human_targets": len(rows), **stats,
               "note": "Graph-only comparison; no RNA counts, cells or expression-context ranking used."}
    (args.out / "comparison.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
