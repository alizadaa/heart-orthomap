"""Native, source-anchored accessibility catalogues and panel breadth."""
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re

from .peak_alignment import (Index, Placement, candidates, chain_blocks, check, epo_blocks,
                             interval, metrics, op, project)


def _strict(pairs):
    result = dict(pairs)
    check(len(result) == len(pairs), "Repeated configuration key")
    return result


def fields(obj, required, optional=()):
    check(isinstance(obj, dict) and set(required) <= set(obj) <= set(required) | set(optional),
          f"Expected keys {required}; optional {optional}")


def label(text):
    check(isinstance(text, str) and text and text.strip() == text and
          text.isprintable(), f"Invalid label: {text!r}")
    return text


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for data in iter(lambda: f.read(2**20), b""):
            h.update(data)
    return h.hexdigest()


def key(species, peak):
    return f"{species}:{peak[0]}:{peak[1]}-{peak[2]}"


def bed(path, sizes):
    count = 0
    with op(path) as f:
        for n, line in enumerate(f, 1):
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.rstrip("\r\n").split("\t")
            check(len(fields) >= 3, f"Expected tab-separated BED: {path}:{n}")
            count += 1
            yield interval(*fields[:3], sizes), n, fields[3:]
    check(count, f"Empty BED is not evidence of absence: {path}")


class Atlas:
    def __init__(self, species, spec, get, calls):
        fields(spec, ("assembly", "sizes", "samples"))
        self.name = species
        self.assembly = label(spec["assembly"])
        self.sizes = {}
        with op(get(spec["sizes"])) as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                chrom, size = line.split()
                check(chrom not in self.sizes and ":" not in chrom and int(size) > 0,
                      f"Invalid size entry: {chrom}")
                self.sizes[chrom] = int(size)
        self.samples = {}
        self.groups = set()
        self.peaks = {}
        check(isinstance(spec["samples"], list) and spec["samples"], "Expected sample list")
        for sample in spec["samples"]:
            fields(sample, ("id", "cell_type", "stage", "bed"), ("contigs",))
            sid, group, stage = (label(sample[k]) for k in ("id", "cell_type", "stage"))
            check(sid not in self.samples, f"Repeated sample ID: {sid}")
            allowed = sample.get("contigs", list(self.sizes))
            check(isinstance(allowed, list) and allowed and set(allowed) <= self.sizes.keys(),
                  f"Invalid assayed contigs in {sid}")
            observed = set()
            self.groups.add(group)
            for peak, n, extra in bed(get(sample["bed"]), self.sizes):
                observed.add(peak[0])
                calls.writerow([key(species, peak), sid, group, stage, n, json.dumps(extra)])
                self.peaks.setdefault(peak, set()).add(sid)
            check(observed <= set(allowed), f"Peak outside declared assay: {sid}")
            self.samples[sid] = (group, stage, frozenset(sample.get("contigs", observed)))
        self.allowed = {g: {sid for sid, (label_, _, _) in self.samples.items() if label_ == g}
                        for g in self.groups}
        self.assayed = {g: set.union(*(set(self.samples[s][2]) for s in ids))
                        for g, ids in self.allowed.items()}
        self.allowed[None] = set(self.samples)
        self.assayed[None] = set.intersection(*self.assayed.values())

    def types(self, peak):
        return {self.samples[s][0] for s in self.peaks[peak]}


def compare(places, target, group, hits, minimum, method, tag):
    """Return one status per target species; evidence over stages is pooled by union."""
    allowed = target.allowed.get(group)
    if not allowed:
        return "missing_cell_type", []
    if not places:
        return "missing_map", []
    placement, partners = places
    if placement.status not in ("mapped", "no_alignment"):
        return placement.status, []
    matched = []
    observed = False
    ambiguous = False
    for other, (forward, reverse, reciprocal), possible in partners:
        samples = sorted(target.peaks[other] & allowed)
        if not samples:
            continue
        passed = forward >= minimum if method == "epo" else reciprocal >= minimum
        if passed:
            matched.append(key(target.name, other))
        if max(forward, reverse) >= minimum:
            observed = True
        if possible >= minimum:
            ambiguous = True
        hits.writerow(tag + [key(target.name, other),
                       forward, reverse if method == "chain" else "",
                       reciprocal if method == "chain" else "", int(passed), json.dumps(samples),
                       possible if method == "chain" else ""])
    if matched:
        return "supported", matched
    if ambiguous:
        return "ambiguous_reverse", []
    if observed:
        return "nonreciprocal", []
    if placement.status != "mapped":
        return placement.status, []
    if placement.bp < minimum:
        return "short_alignment", []
    if any(b.dst[0] not in target.assayed[group] for b in placement.blocks):
        return "target_not_assayed", []
    return "aligned_no_hit", []


def breadth(statuses):
    if any(s not in {"supported", "aligned_no_hit", "no_alignment"} for s in statuses):
        return "unresolved"
    if "no_alignment" in statuses:
        return "no_alignment"
    return str(1 + statuses.count("supported"))


def align(source, target, spec, get, method):
    if method == "chain":
        forward, reverse = get(spec["forward"]), get(spec["reverse"])
        check(forward.resolve() != reverse.resolve(), "Need independently supplied directional chains")
        left = project(source.peaks, chain_blocks(forward, source.sizes, target.sizes))
        right = project(target.peaks, chain_blocks(reverse, target.sizes, source.sizes))
    else:
        coverage = Index(p for p, _, _ in bed(get(spec["queries"]), source.sizes))
        runs = epo_blocks(get(spec["runs"]), source.sizes, target.sizes, coverage)
        left = project(source.peaks, runs, coverage)
        right = dict.fromkeys(target.peaks, Placement("not_required"))
    observed = candidates(left, right, bidirectional=method == "chain")
    for peak, mapping in left.items():
        pairs = [(other, metrics(peak, other, mapping, right[other]),
                  right[other].possible_reverse_bp(peak))
                 for other in sorted(observed.pop(peak, ()))]
        yield peak, (mapping, pairs)


def _maps(config, atlases, method):
    maps = {}
    for item in config["maps"]:
        fields(item, ("source", "target", "forward", "reverse") if method == "chain"
               else ("source", "target", "runs", "queries"))
        a, b = item["source"], item["target"]
        check(a in atlases and b in atlases and a != b and (a, b) not in maps,
              f"Invalid or duplicate comparison: {a} -> {b}")
        maps[a, b] = item
        if method == "chain":
            maps[b, a] = dict(forward=item["reverse"], reverse=item["forward"])
    check(maps, "No maps supplied")
    return maps


def _export(source, targets, maps, get, method, minimum, tables):
    votes = defaultdict(list)
    for target in targets:
        spec = maps.get((source.name, target.name))
        results = (align(source, target, spec, get, method) if spec else
                   ((peak, None) for peak in source.peaks))
        for peak, places in results:
            origin = key(source.name, peak)
            placement = places[0] if places else Placement("missing_map")
            for block in placement.blocks:
                tables["blocks"].writerow([origin, target.name, *block.src, *block.dst, block.strand])
            for group in sorted(source.types(peak)):
                for scope in ("same", "any"):
                    tag = [origin, group, scope, target.name]
                    state, matched = compare(places, target, group if scope == "same" else None,
                                             tables["pairs"], minimum, method, tag)
                    tables["evidence"].writerow(tag + [state, placement.bp, json.dumps(placement.ids),
                                                     json.dumps(matched)])
                    votes[peak, group, scope].append(state)
    counts = defaultdict(Counter)
    panel = ",".join([source.name] + [t.name for t in targets])
    for (peak, group, scope), states in sorted(votes.items()):
        count = breadth(states)
        matched = [source.name] + [t.name for t, state in zip(targets, states) if state == "supported"]
        tables["breadth"].writerow([key(source.name, peak), group, scope, panel, count,
                                     len(matched), ",".join(matched)])
        counts[group, scope][count] += 1
    for (group, scope), c in sorted(counts.items()):
        for category in [str(i) for i in range(1, len(targets)+2)] + ["no_alignment", "unresolved"]:
            tables["summary"].writerow([source.name, scope, group, panel, category,
                                        c[category], c.total(), c[category]/c.total()])


HEADERS = {
    "master": "peak_id species assembly chrom start end sample_ids cell_types stages",
    "calls": "peak_id sample_id cell_type stage bed_line bed_extra_fields",
    "blocks": "peak_id target source_chrom source_start source_end target_chrom target_start target_end strand",
    "pairs": "peak_id cell_type scope target partner_id forward_bp reverse_bp reciprocal_bp pass target_sample_ids ambiguous_reverse_bp",
    "evidence": "peak_id cell_type scope target status aligned_bp mapping_ids partner_ids",
    "breadth": "peak_id cell_type scope panel breadth minimum_supported supported_species",
    "summary": "source scope cell_type panel breadth count total fraction",
}


def run_atac(config, out):
    """Run a JSON comparison plan. Only a run ending with report.json is complete."""
    from . import __version__

    config, out = Path(config), Path(out)
    plan = json.loads(config.read_text(encoding="utf8"), object_pairs_hook=_strict)
    fields(plan, ("method", "species", "maps"), ("origins", "min_bp"))
    method = plan["method"]
    minimum = plan.get("min_bp", 20 if method == "chain" else 1)
    check(method in ("chain", "epo") and type(minimum) is int and minimum > 0,
          "Expected chain or epo and a positive integer min_bp")
    names = plan["species"]
    check(isinstance(names, dict) and len(names) >= 2
          and all(re.fullmatch("[a-z][a-z0-9_.-]*", s) for s in names), "Invalid species panel")
    origins = plan.get("origins", list(names))
    check(isinstance(origins, list) and origins and set(origins) <= names.keys()
          and len(origins) == len(set(origins)), "Invalid comparison origins")
    inputs = {}

    def get(name):
        path = config.parent / label(name)
        if name not in inputs:
            inputs[name] = digest(path)
        return path

    out.mkdir(parents=True)
    with ExitStack() as stack:
        tables = {}
        for name, header in HEADERS.items():
            file = ((out / "summary.tsv").open("x", encoding="utf8", newline="") if name == "summary"
                    else gzip.open(out / f"{name}.tsv.gz", "xt", encoding="utf8", newline=""))
            tables[name] = csv.writer(stack.enter_context(file), delimiter="\t", lineterminator="\n")
            tables[name].writerow(header.split())
        atlases = {s: Atlas(s, spec, get, tables["calls"]) for s, spec in names.items()}
        maps = _maps(plan, atlases, method)
        for s, atlas in atlases.items():
            for peak, ids in sorted(atlas.peaks.items()):
                stages = {atlas.samples[i][1] for i in ids}
                tables["master"].writerow([key(s, peak), s, atlas.assembly, *peak,
                    json.dumps(sorted(ids)), json.dumps(sorted(atlas.types(peak))), json.dumps(sorted(stages))])
        for s in origins:
            targets = [t for name, t in atlases.items() if name != s]
            _export(atlases[s], targets, maps, get, method, minimum, tables)
    check(all(digest(config.parent / name) == sha for name, sha in inputs.items()),
          "An input changed during analysis")
    report = dict(version=__version__, plan=plan, min_bp=minimum, inputs_sha256=inputs,
                  native_peaks={s: len(a.peaks) for s, a in atlases.items()},
                  outputs_sha256={p.name: digest(p) for p in sorted(out.glob("*.tsv*"))})
    with (out / "report.json").open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
    return report
