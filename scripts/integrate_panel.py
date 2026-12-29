"""Fit the native-library Seurat CCA2 workflow on a prepared common-gene RNA panel."""
import argparse
import hashlib
import json
from importlib.metadata import version
from pathlib import Path
import shutil
import subprocess
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse, io


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def select(panel, batch_key, n_hvg):
    """Rank by within-bin standardized log dispersion on linear native CP10K."""
    if not panel.obs_names.is_unique or not panel.var_names.is_unique:
        raise ValueError("Expected unique cell and feature IDs")
    required = {"native_library_size", "species", batch_key}
    if required - set(panel.obs):
        raise ValueError(f"Missing obs columns: {sorted(required - set(panel.obs))}")
    for field in ("species", batch_key):
        if panel.obs[field].isna().any() or panel.obs[field].astype(str).str.strip().eq("").any():
            raise ValueError(f"Missing {field} labels")
    species = panel.obs["species"].astype(str)
    batch = panel.obs[batch_key].astype(str)
    if species.nunique() < 2 or species.groupby(batch).nunique().max() > 1:
        raise ValueError("Use at least two species and species-specific batch IDs")
    if batch.value_counts().min() < 50:
        raise ValueError("Each integration batch needs at least 50 cells")
    native = panel.obs["native_library_size"].to_numpy(dtype=float)
    counts = sparse.csr_matrix(panel.X, dtype=float)
    x = counts.data
    if (not np.isfinite(x).all() or (x < 0).any() or (x != np.floor(x)).any()
            or not np.isfinite(native).all() or (native <= 0).any() or (native >= 2**53).any()
            or (native != np.floor(native)).any() or (counts.sum(axis=1).A1 > native).any()):
        raise ValueError("Expected integer raw X and full native library sizes >= mapped counts")
    total, squares = np.zeros((2, panel.n_vars))
    for i in range(0, panel.n_obs, 1024):
        chunk = counts[i:i + 1024].multiply((1e4 / native[i:i + 1024])[:, None]).tocsr()
        total += chunk.sum(axis=0).A1
        squares += chunk.power(2).sum(axis=0).A1
    mean = total / panel.n_obs
    var = (squares - total * mean) / (panel.n_obs - 1)
    ok = (mean > 0) & (var > np.finfo(float).eps * np.maximum(1, mean**2))
    dispersion = np.full(panel.n_vars, np.nan)
    dispersion[ok] = np.log(var[ok] / mean[ok])
    bins = pd.cut(np.log1p(mean), bins=20, labels=False)
    score = np.full(panel.n_vars, np.nan)
    for label in np.unique(bins):
        idx = (bins == label) & ok
        if idx.sum() == 1:
            score[idx] = 1
        elif idx.any():
            values = dispersion[idx]
            sd = values.std(ddof=1)
            score[idx] = (values - values.mean()) / sd if sd > 0 else 0
    ranked = sorted(np.flatnonzero(np.isfinite(score)), key=lambda j: (-score[j], panel.var_names[j]))
    if not 100 <= n_hvg <= len(ranked):
        raise ValueError(f"Specify --hvg between 100 and {len(ranked)} variable features")
    selected = np.sort(ranked[:n_hvg])
    data = counts[:, selected]
    if (data.sum(axis=1).A1 == 0).any():
        raise ValueError("Cells with no selected counts: review panel and QC before fitting")
    meta = pd.DataFrame({"native": native, "batch": ["B" + str(i) for i in pd.factorize(batch)[0]]},
                        index=["c" + str(i) for i in range(panel.n_obs)])
    return data, selected, meta


def run(args):
    if not shutil.which("Rscript"):
        raise ValueError("Rscript missing. Install R and Seurat 5; see docs/REPRODUCE.md")
    if args.graph:
        import scanpy as sc
        import igraph  # noqa: F401
    if not 0 <= args.seed < 2**31:
        raise ValueError("Expected seed in [0, 2^31)")
    panel = ad.read_h5ad(args.panel)
    selected, axes, meta = select(panel, args.batch_key, args.hvg)
    packages = ["numpy", "pandas", "scipy", "anndata"] + (["scanpy", "igraph"] if args.graph else [])
    recipe = Path(__file__).with_name("run_cca2.R").resolve()
    receipt = dict(input_sha256=digest(args.panel), r_script_sha256=digest(recipe),
                   seed=args.seed, batch_key=args.batch_key, features=args.hvg, cells=panel.n_obs,
                   dimensions=30, graph=args.graph, versions={k: version(k) for k in packages})
    args.out.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory(dir=args.out) as temp:
        path = Path(temp)
        io.mmwrite(path / "selected.mtx", selected.T, field="real", symmetry="general")
        meta.to_csv(path / "cells.tsv", sep="\t", index_label="id")
        subprocess.run(["Rscript", "--vanilla", str(recipe), str(path.resolve()), str(args.seed)], check=True)
        latent = pd.read_csv(path / "latent.tsv", sep="\t", index_col=0)
        if (not latent.index.equals(meta.index) or latent.shape != (panel.n_obs, 30)
                or not np.isfinite(latent.to_numpy()).all()):
            raise ValueError("CCA2 latent axes or values changed")
        shutil.copyfile(path / "R_sessionInfo.txt", args.out / "R_sessionInfo.txt")
    panel.var["cca2_hvg"] = np.isin(np.arange(panel.n_vars), axes)
    panel.obsm["X_cca2"] = latent.to_numpy()
    if args.graph:
        sc.pp.neighbors(panel, n_neighbors=30, use_rep="X_cca2", random_state=args.seed)
        sc.tl.umap(panel, random_state=args.seed)
        for res in (0.2, 0.4, 0.8, 1.2, 2.0):
            sc.tl.leiden(panel, resolution=res, key_added=f"leiden_{res}", random_state=args.seed,
                         flavor="igraph", directed=False, n_iterations=2)
        if not np.isfinite(panel.obsm["X_umap"]).all():
            raise ValueError("Nonfinite UMAP")
    panel.write_h5ad(args.out / "integrated.h5ad", compression="gzip")
    receipt["output_sha256"] = digest(args.out / "integrated.h5ad")
    (args.out / "complete.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("panel", type=Path, help="H5AD from rna_panel.py; raw counts in X")
    p.add_argument("--out", type=Path, required=True, help="New output directory")
    p.add_argument("--batch-key", default="integration_batch", help="Species-specific dataset ID in obs")
    p.add_argument("--hvg", type=int, default=3000)
    p.add_argument("--seed", type=int, default=1234)
    p.add_argument("--graph", action="store_true", help="Also compute Scanpy neighbors, UMAP and Leiden")
    try:
        run(p.parse_args())
    except (ValueError, FileExistsError, ModuleNotFoundError) as exc:
        p.error(str(exc))
