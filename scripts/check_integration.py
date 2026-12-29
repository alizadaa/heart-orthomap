"""Run both seeded RNA examples end to end and verify the exported H5ADs."""
import argparse
from pathlib import Path
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def verify(root, n, width, graph):
    base = root / f"panel{n}"
    panel = ad.read_h5ad(base / "combined_counts.h5ad")
    fit = ad.read_h5ad(root / f"cca{n}" / "integrated.h5ad")
    if (panel.shape != (n * 300, width) or not panel.var_names.equals(fit.var_names)
            or not panel.obs_names.equals(fit.obs_names) or not fit.obs_names.is_unique
            or not fit.obs.barcode.equals(panel.obs.barcode)
            or (panel.X != fit.X).nnz or (panel.X != fit.layers["counts"]).nnz
            or fit.var.cca2_hvg.sum() != 300):
        raise ValueError("Counts, identities, dimensions or HVGs do not match")
    for species in fit.obs.species.unique():
        native = ad.read_h5ad(root / f"{species}.h5ad")
        x = native.layers.get("counts", native.X)
        rows = (fit.obs.species == species).to_numpy()
        genes = native.var_names.get_indexer(fit.var[species + ":source_gene"])
        if (not np.array_equal(native.obs_names, fit.obs.barcode[rows])
                or not np.array_equal(x.sum(axis=1).A1, fit.obs.native_library_size[rows])
                or (genes < 0).any() or (x[:, genes] != fit.X[rows]).nnz):
            raise ValueError(f"Invalid native projection: {species}")
    for field, dim in [("X_cca2", 30)] + ([("X_umap", 2)] if graph else []):
        coords = fit.obsm[field]
        if coords.shape != (fit.n_obs, dim) or not np.isfinite(coords).all() or not np.ptp(coords, axis=0).all():
            raise ValueError(f"Invalid {field}")
    if graph and ((fit.obsp["connectivities"].sum(axis=1).A1 <= 0).any() or
                  any(fit.obs[f"leiden_{r}"].isna().any() for r in (0.2, 0.4, 0.8, 1.2, 2.0))):
        raise ValueError("Disconnected cells or missing labels")
    signal = pd.read_csv(base / "shared_signal.tsv.gz", sep="\t")
    if (len(signal) != width * 5 or not signal.n_evaluable.eq(n).all()
            or not signal.shared_enriched.eq(signal.n_enriched.eq(n)).all()):
        raise ValueError("Unexpected shared expression axis")
    print(f"Verified {n} species: {fit.n_obs} cells, {width} genes, 300 HVGs, 30D CCA2; graph={graph}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--graph", action="store_true")
    args = parser.parse_args()
    subprocess.run([sys.executable, ROOT / "examples/rna_demo.py", "--out", args.out], check=True)
    for size, width in [(3, 544), (5, 512)]:
        subprocess.run([sys.executable, ROOT / "scripts/integrate_panel.py",
                        args.out / f"panel{size}/combined_counts.h5ad", "--out", args.out / f"cca{size}",
                        "--hvg", "300"] + (["--graph"] if args.graph else []), check=True)
        verify(args.out, size, width, args.graph)
