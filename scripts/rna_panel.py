"""Prepare a strict multi-species RNA panel without fitting an integration."""
import argparse
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
from urllib.parse import quote

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from heart_orthomap import load_bundled_mapping
from heart_orthomap.convert import raw_counts, require_rna_features
from heart_orthomap.mapping import file_sha256


def read_tsv(path, required):
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if frame.empty or not set(required).issubset(frame):
        raise ValueError(f"{path}: expected rows with columns {', '.join(required)}")
    for key in required:
        if (frame[key].str.strip() == "").any() or not frame[key].eq(frame[key].str.strip()).all():
            raise ValueError(f"{path}: empty or whitespace-padded {key}")
    return frame


def gene_map(row, root, genes):
    """Return measured-source to reference IDs and the hash of the original map."""
    if row.species == row.reference_species:
        if row.mapping != "identity":
            raise ValueError("Reference species requires identity mapping")
        return pd.Series(genes, index=genes), None
    if row.mapping == "identity":
        raise ValueError("Only the reference species can use identity mapping")
    if row.mapping == "bundled":
        if row.reference_species != "human" or row.species not in {"mouse", "zebrafish"}:
            raise ValueError("Bundled mappings require mouse or zebrafish to human")
        table = load_bundled_mapping(row.species)
        digest = table.provenance["mapping_sha256"]
        edges = table.edges
        pairs = edges.loc[(edges.source_degree == 1) & (edges.target_degree == 1)]
        mapping = pairs.set_index("source_id").target_id
    else:
        digest = file_sha256(root / row.mapping)
        pairs = read_tsv(root / row.mapping, ["source_gene", "reference_gene"])
        mapping = pairs.set_index("source_gene").reference_gene
    # A missing paralog in this particular assay cannot turn a graph into 1:1.
    if not mapping.index.is_unique or not mapping.is_unique:
        raise ValueError(f"{row.species}: expected strict 1:1 mapping, no repeated IDs")
    return mapping.reindex(genes), digest


def read_crosswalk(path):
    labels = read_tsv(path, ["species", "source_cell_type", "cell_type"])
    keys = ["species", "source_cell_type"]
    if labels.duplicated(keys).any():
        raise ValueError("Crosswalk requires one row per species and source_cell_type")
    return labels.set_index(keys).cell_type.to_dict()


@dataclass
class Native:
    obs: pd.DataFrame
    var: pd.DataFrame
    counts: sparse.csr_matrix
    targets: pd.Series
    sizes: pd.Series
    detected: np.ndarray
    log_sum: np.ndarray
    input_sha256: dict


def read_native(row, root, crosswalk):
    path = root / row.counts_h5ad
    hashes = {"counts_h5ad": file_sha256(path)}
    data = ad.read_h5ad(path)
    require_rna_features(data)
    for axis in (data.obs_names, data.var_names):
        if not len(axis) or not axis.is_unique or not all(x.strip() for x in axis):
            raise ValueError(f"{row.species}: need nonempty, unique barcodes and feature IDs")
    if row.cell_type not in data.obs:
        raise ValueError(f"{row.species}: missing obs column {row.cell_type}")
    types = data.obs[row.cell_type].to_numpy()
    if not all(isinstance(x, str) and x.strip() for x in types):
        raise ValueError(f"{row.species}: supply nonempty string cell types")
    if crosswalk is not None:
        try:
            types = np.array([crosswalk[row.species, label] for label in types])
        except KeyError as exc:
            raise ValueError(f"Missing crosswalk entry: {exc}") from exc
    if row.counts_layer != "X" and row.counts_layer not in data.layers:
        raise ValueError(f"{row.species}: missing counts layer {row.counts_layer}")
    counts = raw_counts(data.X if row.counts_layer == "X" else data.layers[row.counts_layer])
    library = counts.sum(axis=1).A1
    if (library <= 0).any():
        raise ValueError(f"{row.species}: positive native libraries required for CP10K")

    obs = data.obs.copy()
    fields = {"species": np.repeat(row.species, data.n_obs), "cell_type": types,
              "barcode": data.obs_names.to_numpy(), "native_library_size": library}
    for name, values in fields.items():
        if name in obs and not np.array_equal(obs[name].to_numpy(), values):
            backup = "native_" + name
            if backup in obs:
                raise ValueError(f"Cannot preserve conflicting obs columns {name} and {backup}")
            obs.rename(columns={name: backup}, inplace=True)
        obs[name] = values
    obs.index = quote(row.species, safe="") + ":" + data.obs_names
    obs.index.name = None

    # Aggregate over ALL native features before any mapping or column selection.
    codes, labels = pd.factorize(types, sort=True)
    sizes = pd.Series(np.bincount(codes), index=labels)
    groups = sparse.csr_matrix((np.ones(data.n_obs, dtype=np.int64),
                                (codes, np.arange(data.n_obs))), shape=(len(labels), data.n_obs))
    detected = (groups @ counts.sign()).toarray()
    logged = sparse.diags(10000.0 / library) @ counts
    np.log1p(logged.data, out=logged.data)
    log_sum = (groups @ logged).toarray()
    targets, digest = gene_map(row, root, data.var_names)
    if digest is not None:
        hashes["mapping"] = digest
    return Native(obs, data.var, counts, targets, sizes, detected, log_sum, hashes)


def native_profiles(species, native, min_cells):
    total_detected = native.detected.sum(axis=0)
    total_log = native.log_sum.sum(axis=0)
    for i, (label, n) in enumerate(native.sizes.items()):
        rest = len(native.obs) - n
        valid = min(n, rest) >= min_cells
        frame = pd.DataFrame({
            "species": species, "cell_type": label, "source_gene": native.targets.index,
            "reference_gene": native.targets.to_numpy(), "n_cells": n, "n_rest": rest,
            "detection": native.detected[i] / n, "mean_log1p_cp10k": native.log_sum[i] / n,
            "rest_detection": (total_detected - native.detected[i]) / rest if rest else np.nan,
            "rest_mean_log1p_cp10k": (total_log - native.log_sum[i]) / rest if rest else np.nan,
            "evaluable": valid,
        })
        frame["delta_detection"] = frame.detection - frame.rest_detection
        frame["delta_mean"] = frame.mean_log1p_cp10k - frame.rest_mean_log1p_cp10k
        frame["enriched"] = ((frame.delta_detection > 0) & (frame.delta_mean > 1e-12)
                             if valid else pd.NA)
        yield label, frame


def write_profiles(out, panel, common, min_cells):
    labels = sorted(set().union(*(item.sizes.index for item in panel.values())))
    support = []
    votes = pd.DataFrame(0, index=common, columns=labels)
    with gzip.open(out / "native_profiles.tsv.gz", "wt", encoding="utf-8", newline="") as stream:
        header = True
        for species, item in panel.items():
            for label in labels:
                n = int(item.sizes.get(label, 0))
                rest = len(item.obs) - n
                support.append((species, label, n, rest, min(n, rest) >= min_cells))
            for label, frame in native_profiles(species, item, min_cells):
                frame.to_csv(stream, sep="\t", index=False, header=header)
                header = False
                if frame.evaluable.iat[0]:
                    by_gene = frame.dropna(subset=["reference_gene"]).set_index("reference_gene").enriched
                    votes[label] += by_gene.loc[common].to_numpy(dtype=int)
    support = pd.DataFrame(support, columns=["species", "cell_type", "n_cells", "n_rest", "evaluable"])
    support.to_csv(out / "support.tsv", sep="\t", index=False)
    n_eval = support.groupby("cell_type").evaluable.sum()
    with gzip.open(out / "shared_signal.tsv.gz", "wt", encoding="utf-8", newline="") as stream:
        for i, label in enumerate(labels):
            valid = n_eval[label] == len(panel)
            pd.DataFrame({
                "cell_type": label, "reference_gene": common, "n_species": len(panel),
                "n_evaluable": n_eval[label], "n_enriched": votes[label].to_numpy(),
                "shared_enriched": votes[label].eq(len(panel)).to_numpy() if valid else pd.NA,
            }).to_csv(stream, sep="\t", index=False, header=i == 0)


def combine(panel, common, reference, min_cells):
    blocks, annotations, qc = [], [], []
    for species, item in panel.items():
        positions = pd.Series(np.arange(len(item.targets)), index=item.targets.to_numpy())
        columns = positions[positions.index.notna()].loc[common].to_numpy()
        block = item.counts[:, columns]
        blocks.append(block)
        retained = block.sum(axis=1).A1
        native = item.obs.native_library_size.to_numpy()
        qc.append({"species": species, "cells": len(native), "native_genes": len(item.var),
                   "mapped_genes": item.targets.notna().sum(), "common_genes": len(common),
                   "median_native_library": np.median(native),
                   "median_retained_fraction": np.median(retained / native),
                   "empty_panel_cells": (retained == 0).sum()})
        var = item.var.iloc[columns].copy()
        var.index = common
        prefix = quote(species, safe="") + ":"
        var = var.add_prefix(prefix + "var:")
        var[prefix + "source_gene"] = item.targets.index[columns]
        annotations.append(var)
    obs = pd.concat([item.obs for item in panel.values()], verify_integrity=True)
    # A species-specific boolean column gains missing values at the outer obs join.
    for key in obs.select_dtypes(include="object"):
        if pd.api.types.infer_dtype(obs[key], skipna=True) == "boolean":
            obs[key] = obs[key].astype("boolean")
    matrix = sparse.vstack(blocks, format="csr")
    matrix.sort_indices()
    combined = ad.AnnData(matrix, obs=obs, var=pd.concat(annotations, axis=1))
    combined.layers["counts"] = matrix
    combined.uns["rna_panel"] = {"reference_species": reference, "min_cells": min_cells,
                                 "species": list(panel)}
    return combined, pd.DataFrame(qc)


def run_panel(manifest, out, min_cells=5, label_crosswalk=None):
    manifest, out = Path(manifest), Path(out)
    if out.exists():
        raise FileExistsError("Choose a new output directory")
    if type(min_cells) is not int or min_cells < 1:
        raise ValueError("min_cells must be a positive integer")
    hashes = {"manifest": file_sha256(manifest)}
    rows = read_tsv(manifest, ["species", "counts_h5ad", "reference_species", "cell_type", "mapping"])
    if len(rows) < 2 or not rows.species.is_unique:
        raise ValueError("Expected at least 2 distinct species, one row each")
    reference = rows.reference_species.iloc[0]
    if not rows.reference_species.eq(reference).all() or reference not in set(rows.species):
        raise ValueError("All rows must name the same included reference species")
    if "counts_layer" not in rows:
        rows["counts_layer"] = "counts"
    crosswalk = None
    if label_crosswalk is not None:
        hashes["label_crosswalk"] = file_sha256(label_crosswalk)
        crosswalk = read_crosswalk(label_crosswalk)
    panel = {row.species: read_native(row, manifest.parent, crosswalk) for row in rows.itertuples(index=False)}
    hashes["species"] = {s: item.input_sha256 for s, item in panel.items()}
    common = pd.Index(panel[reference].targets)
    for item in panel.values():
        common = common.intersection(item.targets.dropna(), sort=False)
    if common.empty:
        raise ValueError("No common measured 1:1 genes across this panel")
    common = common.rename("reference_gene")
    combined, qc = combine(panel, common, reference, min_cells)
    out.mkdir(parents=True)
    qc.to_csv(out / "species_qc.tsv", sep="\t", index=False)
    write_profiles(out, panel, common, min_cells)
    path = out / "combined_counts.h5ad"
    combined.write_h5ad(path)
    receipt = {
        "script_sha256": file_sha256(__file__), "input_sha256": hashes,
        "reference_species": reference, "species": list(panel), "min_cells": min_cells,
        "cells": combined.n_obs, "common_genes": combined.n_vars,
        "output_sha256": {p.name: file_sha256(p) for p in sorted(out.iterdir()) if p.is_file()},
    }
    (out / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--min-cells", type=int, default=5)
    parser.add_argument("--label-crosswalk", type=Path, help="TSV: species, source_cell_type, cell_type")
    args = parser.parse_args()
    print(run_panel(args.manifest, args.out, args.min_cells, args.label_crosswalk).resolve())


if __name__ == "__main__":
    main()
