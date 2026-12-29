# Offline EPO peak comparison

Use this branch when you have saved [Ensembl Compara genomic alignments](https://rest.ensembl.org/documentation/info/genomic_alignment_region).
The package does not download genomes or call a live API. This is **not**
the independent reciprocal chain analysis. Return to the [ATAC guide](ATAC.md)
for the peak definitions and output fields.

## Try the offline example

After installation, run these commands in a new working directory using
the files copied from the checkout:

```bash
cp -R examples/atac epo-demo
python -m heart_orthomap.epo --input epo-demo/epo.json --query H 10 50 \
  --source-species toy_human --source-assembly toyH \
  --target-species toy_mouse --target-assembly toyM \
  --out epo-demo/runs.tsv --coverage-out epo-demo/queries.bed
heart-orthomap atac --config epo-demo/epo-plan.json --out epo-results
heart-orthomap plot-atac --summary epo-results/summary.tsv --out epo-figures
```

The [toy JSON](../examples/atac/epo.json) has a single H:10-50 BED0 query.
Only that peak is supported. The five others are unqueried, not source-only.
The [EPO plan](../examples/atac/epo-plan.json) names the two converter outputs.

## Real alignment check

This small example uses the original mammalian EPO display settings and
an Ensembl 116 test window. It is not a heart peak conservation result.
Check the release and assemblies first; stop on changes. In our check they
were GRCh38 and GRCm39. The service may omit assembly labels, so only allow
unlabelled records after verifying those metadata. Archive all four responses.

```bash
curl -fsSL 'https://rest.ensembl.org/info/data?content-type=application/json' -o release.json
curl -fsSL 'https://rest.ensembl.org/info/assembly/homo_sapiens?content-type=application/json' -o human.json
curl -fsSL 'https://rest.ensembl.org/info/assembly/mus_musculus?content-type=application/json' -o mouse.json
python -c 'import json; print(json.load(open("release.json"))["releases"], *[json.load(open(p+".json"))["assembly_name"] for p in ("human","mouse")])'
```

```bash
curl -fsSL 'https://rest.ensembl.org/alignment/region/homo_sapiens/8:55591338..55592366:1?method=EPO;species_set_group=mammals;display_species_set=homo_sapiens;display_species_set=mus_musculus;content-type=application/json' -o check-epo.json
python -m heart_orthomap.epo --input check-epo.json --query 8 55591337 55592366 --source-species homo_sapiens --source-assembly GRCh38 --target-species mus_musculus --target-assembly GRCm39 --allow-unlabelled-assemblies --out check-runs.tsv --coverage-out check-queries.bed
python -c 'import hashlib, pathlib; print(hashlib.sha256(pathlib.Path("check-runs.tsv").read_bytes()).hexdigest())'
```

The human BED interval is 8:55591337-55592366. Expected 19 runs and 474
paired bp to mouse chromosome 1, reverse strand. Check the runs TSV SHA-256
`9a13386ad53138714a26e18421bcacace1b9622c9be1110b5c5807e7f7496865`.
The example response SHA-256 was
`ab9bc18c9df5e21c27fcd8c825c95332ff6d81c8fb8b72cf9307861630a62866`;
JSON serialization can differ. A changed alignment is a new run, not a replay.
The original focused heart query archive, matched GRCm39 target peaks and
its exact result counts are not bundled. Do not substitute mm10 peaks.

## Use real alignments

1. Record the exact Compara release, alignment method and species set,
   reference assemblies, query URL/parameters and response digest. Confirm
   both taxa are represented and use matching native peak definitions. For
   BED0 `[start,end)` request Ensembl **start+1 through end**, inclusive.
2. Save the original JSON array with aligned sequences and gaps. Each block
   must have `alignments`; include `species`, `seq_region`, `start`, `end`,
   `strand`, `seq` and `assembly` or `assembly_name` per relevant sequence.
   If assembly metadata is absent, verify the release independently before
   using `--allow-unlabelled-assemblies`. A conflicting label still fails.
   Chromosome names must match the BEDs and size files exactly.
3. For many responses, use `--manifest queries.tsv` **instead of** `--input`
   and `--query`. Provide the following tab-separated header and one row per
   BED0 request, with paths relative to the manifest. Compute lowercase SHA-256
   on the original JSON bytes, for example with `shasum -a 256 response.json`.

```text
source_chrom	source_start	source_end	path	sha256
```

4. Convert separately for each target. The converter walks both strands,
   advances a coordinate only on a non-gap character, clips to the requested
   interval and emits paired ungapped runs. The run TSV header is:

```text
source_chrom	source_start	source_end	target_chrom	target_start	target_end	strand	map_id
```

5. Keep the paired-run TSV **and** headerless query BED3 together. The latter
   records successful requested windows, not a genome-wide assay mask. Do not
   use a response with an API error, empty array, ambiguous reference, composite
   contig, inconsistent length or no paired bases for the target. The converter
   rejects such inputs. Log failures separately, retry or omit failed requests
   from the successful manifest; leave all native source peaks in the plan.
6. Use `"method":"epo"` and one `{"source":"human","target":"mouse","runs":"runs.tsv","queries":"queries.bed"}`
   map per direction. Set `origins` explicitly if you only collected one
   direction. A single successful query must span the entire source peak.
   Overlapping identical base projections are not counted twice; conflicting
   projections, strands, chromosomes or non-collinear runs are unresolved.
7. After 0.3.1, even overlapping requests without an identical complete run
   must agree on every shared base's placements and gaps. A contradiction
   aborts conversion; inspect the original JSON instead of combining results.
   Reconvert old overlapping requests before reusing them. The original
   query boundaries remain separate. Every run must be contained in a
   successful query, and each query must contain a run. An empty runs file
   or inconsistent coverage fails the comparison, not a no-alignment call.
   These checks cannot detect all partially truncated inputs. Keep the
   original response digests and regenerate both files together.
8. Check `forward_bp` per native partner and the full evidence table.
   A 1 bp overlap is a permissive screen, not sequence identity. Compare
   stricter cutoffs on the same peak universe. For chain vs EPO sensitivity
   compare only matched builds, assay definitions and evaluable loci. The
   historical focused EPO analysis and the pooled chain catalogue used
   different mouse builds; their counts are not interchangeable.
