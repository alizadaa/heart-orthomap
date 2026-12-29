"""Generate or check chicken and rat reciprocal 1:1 ID maps for rna_panel.py."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
from pathlib import Path

# Ensembl Compara 116: BioMart hsapiens_gene_ensembl exports.
SOURCES = {
    "chicken": ("ggallus", "9812bc492d22ae8732612d34d81021ea4e7b61f53f22fc89b96d549967e55356", 17509, 12867),
    "rat": ("rnorvegicus", "35ad0ac6a0b7b6b7479e7af5cab36e2b4d7dbe5767f8312189351e1ce017988e", 24001, 16449),
}


OUTPUTS = {
    "chicken": "e6585b7fc399e8896b96f1cd432a8ec07412bb942a677baf81f9a01782866585",
    "rat": "76f1e5f2f0a953d08aafad43a7717073c2092d46716ce26cbe366a71e78101cc",
}


def extract(path, code, sha, n_edges, n_pairs):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != sha:
        raise ValueError(f"{path}: expected the frozen BioMart export")
    rows = csv.DictReader(io.StringIO(data.decode()), delimiter="\t")
    col = code + "_homolog_ensembl_gene"
    edges = {(r[col], r["ensembl_gene_id"]) for r in rows if r[col] and r["ensembl_gene_id"]}
    source, reference = (Counter(side) for side in zip(*edges))
    pairs = sorted((s, h) for s, h in edges if source[s] == reference[h] == 1)
    if len(edges) != n_edges or len(pairs) != n_pairs:
        raise ValueError("Unexpected graph size")
    return ("source_gene\treference_gene\n" + "".join(f"{s}\t{h}\n" for s, h in pairs)).encode()


def check(folder):
    from heart_orthomap import load_bundled_mapping
    common = None
    for name in ("mouse", "zebrafish", "chicken", "rat"):
        if name in SOURCES:
            data = gzip.decompress((folder / f"{name}.tsv.gz").read_bytes())
            if hashlib.sha256(data).hexdigest() != OUTPUTS[name]:
                raise ValueError(f"Incorrect {name} map checksum")
            rows = list(csv.DictReader(io.StringIO(data.decode()), delimiter="\t"))
            ids = {r["reference_gene"] for r in rows}
            if len(ids) != len(rows) or len({r["source_gene"] for r in rows}) != len(rows) or len(ids) != SOURCES[name][3]:
                raise ValueError("Missing or ambiguous pairs")
        else:
            graph = load_bundled_mapping(name).edges
            ids = set(graph.loc[(graph.source_degree == 1) & (graph.target_degree == 1), "target_id"])
        common = ids if common is None else common & ids
        print(name, len(ids), "pairs;", len(common), "cumulative shared human IDs")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--biomart", type=Path, help="Rebuild from original frozen human_{chicken,rat}.tsv")
    p.add_argument("--maps", type=Path, default=Path(__file__).resolve().parents[1] / "examples" / "maps")
    args = p.parse_args()
    if args.biomart:
        args.maps.mkdir(parents=True, exist_ok=False)
        for species, spec in SOURCES.items():
            raw = extract(args.biomart / f"human_{species}.tsv", *spec)
            with gzip.GzipFile(str(args.maps / f"{species}.tsv.gz"), "xb", mtime=0) as f:
                f.write(raw)
    check(args.maps)
