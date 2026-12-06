#!/usr/bin/env python3
"""Score curated mouse/fish-to-human pairs with an explicit Ensembl CDS policy."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import io
import json
from pathlib import Path
import re

import Bio
from Bio.Align import PairwiseAligner
from Bio.SeqIO.FastaIO import SimpleFastaParser

from heart_orthomap import load_bundled_mapping, load_mapping
from heart_orthomap.mapping import file_sha256

REFERENCES = {
    "human": ("GRCh38", "ENSG", "ENST"),
    "mouse": ("GRCm39", "ENSMUSG", "ENSMUST"),
    "zebrafish": ("GRCz11", "ENSDARG", "ENSDART"),
}
SCORER_VERSION = "1.86"
SCORE_KEYS = ("source_id", "target_id", "nucleotide_identity_pct",
              "source_aligned_fraction", "target_aligned_fraction")
AUDIT_KEYS = (*SCORE_KEYS, "source_symbol", "target_symbol", "source_transcript", "target_transcript",
              "source_cds_bases", "target_cds_bases", "aligned_bases", "identical_bases",
              "nucleotide_score", "tied_after_alignment_tiebreaks", "status")


def select_cds(path, species, wanted):
    assembly, gene_prefix, tx_prefix = REFERENCES[species]
    gene_pattern = re.compile(rf"{gene_prefix}\d+(?:\.\d+)?")
    tx_pattern = re.compile(rf"{tx_prefix}\d+(?:\.\d+)?")
    selected, rejected, seen = {}, set(), {}
    open_text = gzip.open if str(path).endswith(".gz") else open
    with open_text(path, "rt", encoding="utf-8") as stream:
        for title, seq in SimpleFastaParser(stream):
            fields = title.split()
            if len(fields) < 4:
                raise ValueError(f"Incomplete CDS FASTA header: {title[:160]}")
            tx, kind, locus, gene_field = fields[:4]
            coords = locus.split(":")
            if (kind != "cds" or len(coords) != 6 or coords[1] != assembly
                    or not gene_field.startswith("gene:") or not gene_pattern.fullmatch(gene_field[5:])
                    or not tx_pattern.fullmatch(tx)):
                raise ValueError(f"Expected {species} {assembly} Ensembl CDS, got: {title[:160]}")
            gene = gene_field[5:].split(".", 1)[0]
            if gene not in wanted:
                continue
            seq = seq.upper()
            if tx in seen and seen[tx] != (gene, seq):
                raise ValueError(f"Conflicting duplicate transcript {tx}")
            seen[tx] = gene, seq
            if len(seq) < 3 or len(seq) % 3 or not set(seq) <= set("ACGT"):
                rejected.add(gene)
                continue
            old = selected.get(gene)
            if old is None or (-len(seq), tx) < (-len(old[1]), old[0]):
                selected[gene] = tx, seq
    return selected, rejected - selected.keys()


def align_pair(task):
    source, target, fields, limit = task
    s_tx, s_seq = source
    t_tx, t_seq = target
    out = dict(fields, source_transcript=s_tx, target_transcript=t_tx,
               source_cds_bases=len(s_seq), target_cds_bases=len(t_seq))
    if (len(s_seq) + 1) * (len(t_seq) + 1) > limit:
        return dict(out, status="alignment_size_limit")
    # One primary-score unit outweighs every possible secondary gain.
    # Within the same primary score, maximize identities, then paired bases.
    scale = min(len(s_seq), len(t_seq)) + 1
    weight = scale ** 2
    if 6 * weight * (len(s_seq) + len(t_seq)) >= 2**51:
        return dict(out, status="alignment_precision_limit")
    aligner = PairwiseAligner(mode="global", match_score=2 * weight + scale + 1,
                              mismatch_score=-3 * weight + 1,
                              open_gap_score=-5 * weight, extend_gap_score=-weight)
    aligner.epsilon = 0.5
    alignments = iter(aligner.align(s_seq, t_seq))
    counts = next(alignments).counts()
    if not counts.aligned:
        return dict(out, status="no_aligned_bases")
    return dict(out, status="scored", nucleotide_identity_pct=100 * counts.identities / counts.aligned,
                source_aligned_fraction=counts.aligned / len(s_seq), target_aligned_fraction=counts.aligned / len(t_seq),
                aligned_bases=counts.aligned, identical_bases=counts.identities,
                nucleotide_score=100 * counts.identities / max(len(s_seq), len(t_seq)),
                tied_after_alignment_tiebreaks=next(alignments, None) is not None)


def scope(mapping, extras):
    for column, species in (("source_id", mapping.source_species), ("target_id", "human")):
        pattern = REFERENCES[species][1] + r"\d+"
        if not mapping.edges[column].str.fullmatch(pattern).all():
            raise ValueError(f"{column} must contain unversioned native Ensembl gene IDs ({species})")
    edges = mapping.edges.loc[mapping.edges.source_degree.eq(1)].copy()
    if not set(extras) <= set(edges.target_id):
        raise ValueError("Included target IDs must have exclusive ortholog candidates in this mapping")
    competitive = edges.groupby("target_id").source_id.transform("size").gt(1)
    return edges.loc[competitive | edges.target_id.isin(extras)], int(competitive.sum())


def score_pairs(pairs, source, target, source_rejected, target_rejected, workers, limit):
    work, results = [], []
    for row in pairs.itertuples(index=False):
        fields = dict(source_id=row.source_id, target_id=row.target_id,
                      source_symbol=row.source_symbol, target_symbol=row.target_symbol)
        missing = [label + ("_no_eligible_cds" if gene in rejected else "_absent_from_cds")
                   for label, gene, selected, rejected in (
                       ("source", row.source_id, source, source_rejected),
                       ("human", row.target_id, target, target_rejected))
                   if gene not in selected]
        if missing:
            results.append(dict(fields, status="+".join(missing)))
        else:
            work.append((source[row.source_id], target[row.target_id], fields, limit))
    if workers == 1:
        results.extend(map(align_pair, work))
    else:
        with ProcessPoolExecutor(workers) as pool:
            results.extend(pool.map(align_pair, work, chunksize=12))
    return sorted(results, key=lambda row: (row["target_id"], row["source_id"]))


def write_table(path, fields, rows):
    # Fixed gzip metadata makes byte-level checksums reproducible.
    with path.open("xb") as raw, gzip.GzipFile(fileobj=raw, filename="", mtime=0, mode="wb") as binary:
        with io.TextIOWrapper(binary, encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore", delimiter="\t",
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", choices=("mouse", "zebrafish"), required=True)
    parser.add_argument("--mapping", type=Path)
    parser.add_argument("--human-cds", type=Path, required=True)
    parser.add_argument("--source-cds", type=Path, required=True)
    parser.add_argument("--ensembl-release", type=int, required=True, help="Declared release of both CDS files")
    parser.add_argument("--include-target", action="append", default=[], help="Also audit this human stable gene ID")
    parser.add_argument("--max-dp-cells", type=int, default=100_000_000)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.workers < 1 or args.max_dp_cells < 16 or args.ensembl_release < 1 or args.out.exists():
        parser.error("Use positive workers/release, a DP limit of at least 16, and a new output path")
    if Bio.__version__ != SCORER_VERSION:
        parser.error(f"Install biopython=={SCORER_VERSION} for pinned alignment and tie handling")
    mapping = load_mapping(args.mapping, args.species) if args.mapping else load_bundled_mapping(args.species)
    pairs, competitive_pairs = scope(mapping, args.include_target)
    source, source_rejected = select_cds(args.source_cds, args.species, set(pairs.source_id))
    target, target_rejected = select_cds(args.human_cds, "human", set(pairs.target_id))
    results = score_pairs(pairs, source, target, source_rejected, target_rejected, args.workers, args.max_dp_cells)

    args.out.mkdir(parents=True, exist_ok=False)
    scores, audit = (args.out / name for name in ("cds_scores.tsv.gz", "cds_pair_audit.tsv.gz"))
    write_table(scores, SCORE_KEYS, (r for r in results if r["status"] == "scored"))
    write_table(audit, AUDIT_KEYS, results)
    all_targets = defaultdict(list)
    for row in results:
        all_targets[row["target_id"]].append(row)
    counts = Counter()
    for members in all_targets.values():
        counts["targets_audited"] += 1
        if any(m["status"] != "scored" for m in members):
            counts["partial_or_unscored_targets"] += 1
        else:
            counts["all_supplied_eligible_candidates_scored_targets"] += 1
            scores_for_target = sorted((m["nucleotide_score"] for m in members), reverse=True)
            if len(members) > 1 and abs(scores_for_target[0] - scores_for_target[1]) <= 1e-12:
                counts["complete_targets_with_tied_winner"] += 1
    report = {
        "source_species": args.species, "declared_ensembl_release": args.ensembl_release, "mapping": mapping.provenance,
        "references": {s: {"assembly": REFERENCES[s][0], "file": path.name, "sha256": file_sha256(path)}
                       for s, path in ((args.species, args.source_cds), ("human", args.human_cds))},
        "biopython": Bio.__version__, "scorer_sha256": file_sha256(Path(__file__)),
        "scope": "exclusive source pairs at human targets with multiple exclusive sources, plus included targets",
        "cds_selection": "longest ACGT-only CDS divisible by three, with lexical transcript-ID tie break",
        "alignment": "forward global affine (+2/-3/-5/-1), then maximize identities, then paired bases",
        "ranking": "100 * identical aligned bases / max(source CDS length, human CDS length)",
        "max_dp_cells": args.max_dp_cells, "competitive_pairs": competitive_pairs, "requested_pairs": len(results),
        "pair_status_counts": dict(Counter(r["status"] for r in results)),
        "scored_pairs_with_tied_paths_after_tiebreaks": sum(r.get("tied_after_alignment_tiebreaks", False) for r in results),
        "target_counts": dict(counts), "output_sha256": {p.name: file_sha256(p) for p in (scores, audit)},
    }
    (args.out / "receipt.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"species": args.species, "pairs": report["pair_status_counts"], "targets": dict(counts)}))


if __name__ == "__main__":
    main()
