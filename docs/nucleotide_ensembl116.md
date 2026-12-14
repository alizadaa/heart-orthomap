# Nucleotide comparison for the frozen heart mappings

The frozen mouse-to-human and zebrafish-to-human mappings now have a
reproducible supplementary **coding-sequence nucleotide ranking**. It is
independent of the existing Ensembl Compara identity comparator and is not
the protein homology graph used in SAMap. The curated graph is unchanged.
No cells, expression matrices, or FASTA sequences are redistributed here.

| Pair | Competitive human targets | CDS unique / tied / incomplete | Both unique | Same winner | Different winner |
| --- | ---: | ---: | ---: | ---: | ---: |
| Human–mouse | 512 | 353 / 31 / 128 | 288 | 210 | 78 (27.1%) |
| Human–zebrafish | 3,073 | 2,818 / 20 / 235 | 2,125 | 1,515 | 610 (28.7%) |

These denominators describe the curated **gene graph**, not atlas feature
retention. Both methods had to score every eligible candidate at a target and
choose one winner to enter the agreement comparison. Incomplete groups and
ties were kept separate. The disagreement is not an accuracy estimate.

| Files | Mouse | Zebrafish |
| --- | --- | --- |
| Converter-ready score table | [TSV.GZ](nucleotide_ensembl116/mouse/cds_scores.tsv.gz) | [TSV.GZ](nucleotide_ensembl116/zebrafish/cds_scores.tsv.gz) |
| All audited pairs and missing-score reasons | [TSV.GZ](nucleotide_ensembl116/mouse/cds_pair_audit.tsv.gz) | [TSV.GZ](nucleotide_ensembl116/zebrafish/cds_pair_audit.tsv.gz) |
| Input, scorer and output hashes | [JSON](nucleotide_ensembl116/mouse/receipt.json) | [JSON](nucleotide_ensembl116/zebrafish/receipt.json) |
| Winner agreement summary | [JSON](nucleotide_ensembl116/mouse/comparison.json) | [JSON](nucleotide_ensembl116/zebrafish/comparison.json) |

## Method

- Start from exact unversioned Ensembl stable gene IDs in the bundled
  mapping. Exclude source IDs pointing to more than one human target. Audit
  targets with multiple remaining candidates, plus a separately requested
  MYH6 control. The control is not part of the agreement denominators.
- Choose the longest observed A/C/G/T-only native CDS whose length is
  divisible by three. Break equal lengths by transcript ID; this is not a
  canonical-isoform or tissue-expression claim. Transcript versions are
  preserved in the audit.
- Align both CDSs in their given coding direction, globally, with affine
  scores (+2, −3, gap open −5, extension −1). Among equally scoring
  alignments, prefer more identical bases, then more paired (non-gap) bases.
  Remaining tied paths have identical reported identity and coverage.
- The converter ranks by paired-base percentage identity multiplied by the
  smaller aligned fraction, equivalently 100 × identical bases divided by
  the longer CDS length. Missing and computationally over-limit alignments
  are not zero. No protein-based fallback is used. The policy is a
  nucleotide comparison of selected CDS isoforms, not a codon model or a
  new orthology call.

## Reproduce or use

Run the scripts from a source checkout or unpacked source distribution. The
supplementary tables and scripts are shipped with the source, not installed
as wheel resources. Existing score tables can be used without Biopython.

Use the exact [Ensembl 116](https://jun2026.archive.ensembl.org/downloads.html)
CDS FASTAs for [human GRCh38](https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/cds/Homo_sapiens.GRCh38.cds.all.fa.gz),
[mouse GRCm39](https://ftp.ensembl.org/pub/release-116/fasta/mus_musculus/cds/Mus_musculus.GRCm39.cds.all.fa.gz)
or [zebrafish GRCz11](https://ftp.ensembl.org/pub/release-116/fasta/danio_rerio/cds/Danio_rerio.GRCz11.cds.all.fa.gz).
Check their hashes against the receipts above. The aligner is pinned to
[Biopython 1.86](https://biopython.org/docs/1.86/Tutorial/chapter_pairwise.html).

```bash
pip install '.[cds]'
python scripts/score_cds_pairs.py --species mouse --ensembl-release 116 \
  --human-cds Homo_sapiens.GRCh38.cds.all.fa.gz \
  --source-cds Mus_musculus.GRCm39.cds.all.fa.gz \
  --include-target ENSG00000197616 --workers 2 --out mouse_scores
python scripts/compare_cds_to_ensembl.py --species mouse \
  --audit-dir mouse_scores --out mouse_comparison
heart-orthomap convert --species mouse --input mouse_native.h5ad \
  --strategy best_nucleotide --nucleotide-scores mouse_scores/cds_scores.tsv.gz \
  --nucleotide-provenance 'Ensembl 116 GRCh38/GRCm39 CDS; pinned Orthomap CDS receipt' \
  --source-ambiguity drop --tie-policy drop --out mouse_nucleotide
```

The conversion example drops targets only if the remaining measured candidates
cannot be ranked uniquely. A target with a single measured eligible candidate
can still be retained without scoring it. Changing input gene coverage can
therefore change the realized feature set; use the conversion coverage report
for dataset-specific counts.
