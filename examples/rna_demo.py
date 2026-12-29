"""Generate synthetic RNA inputs and run both panel sizes offline."""
import argparse
from pathlib import Path
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def make_inputs(root):
    root.mkdir(parents=True, exist_ok=False)
    rng = np.random.default_rng(147)
    n = 300
    types = np.arange(n) % 5
    # Common cell programs with continuous variation, depth and species effects.
    genes = [f"G{j:04d}" for j in range(544)] + [f"Private{j}" for j in range(24)]
    base = rng.normal(-0.9, 0.65, len(genes))
    loadings = rng.normal(0, 0.16, (10, len(genes)))
    markers = np.arange(len(genes)) % 5
    rows = []
    for i, species in enumerate(["ref", "second", "third", "fourth", "fifth"]):
        log_rate = (base + rng.normal(0, 0.25, len(genes)) + rng.normal(0, 0.3, (n, 1))
                    + rng.normal(size=(n, 10)) @ loadings + 1.6 * (types[:, None] == markers))
        x = rng.poisson(np.exp(log_rate))
        mapping = "identity"
        source = genes
        if i:
            mapping = f"{species}.tsv"
            source = [f"{species}{g}" for g in genes]
            pd.DataFrame({"source_gene": source[:544], "reference_gene": genes[:544]}).to_csv(
                root / mapping, sep="\t", index=False)
        order = rng.permutation(len(genes))
        if i == 4:  # Mapped but unmeasured in the last species.
            order = order[(order < 512) | (order >= 544)]
        obs = pd.DataFrame({"type": [f"T{t}" for t in types], "integration_batch": species,
                            "sample": [f"{species}-{j % 3}" for j in range(n)]},
                           index=[f"bc{j:03d}" for j in range(n)])
        var = pd.DataFrame({"rank": order}, index=np.array(source)[order])
        data = ad.AnnData(sparse.csr_matrix(x[:, order]), obs=obs, var=var)
        layer = "counts" if i else "X"
        if i:
            data.layers[layer] = data.X.copy()
            data.X = data.X.log1p()
        name = f"{species}.h5ad"
        data.write_h5ad(root / name)
        rows.append((species, name, "ref", "type", mapping, layer))
    for n in (3, 5):
        pd.DataFrame(rows[:n], columns=["species", "counts_h5ad", "reference_species",
                                        "cell_type", "mapping", "counts_layer"]).to_csv(
            root / f"panel{n}.tsv", sep="\t", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    root = parser.parse_args().out
    make_inputs(root)
    script = Path(__file__).resolve().parents[1] / "scripts" / "rna_panel.py"
    for n in (3, 5):
        subprocess.run([sys.executable, str(script), "--manifest", str(root / f"panel{n}.tsv"),
                        "--min-cells", "20", "--out", str(root / f"panel{n}")], check=True)


if __name__ == "__main__":
    main()
