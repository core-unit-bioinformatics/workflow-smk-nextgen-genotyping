#!/usr/bin/env python3
"""Prepare the custom feature sets of the workflow's KaryoScope database.

Subcommands:
  cytoband  write the cytoband feature-set BED and hierarchy from the band
            definition of the KaryoScope authors (unpublished, shared on
            request): chm13v2.0_cytoband_categories.tsv (coordinates of every
            band and band group) and their cytoband hierarchy (band -> band
            group -> chromosome -> categorized). Only the leaves of the
            hierarchy go into the BED; band groups and chromosomes are inner
            nodes that k-mers shared between bands resolve to.
  bins      write a feature-set BED of fixed-size bins (labels chr1_0_1000000, ...)
            plus its hierarchy (bin -> chromosome -> categorized) from a .fai
  region-info
            write per band and per bin: coordinates, arm, GC content and whether
            the region is excluded from the copy-number totals (variable
            heterochromatin: centromeric and acrocentric-arm bands and gvar
            bands such as 1q12, 9q12, 16q11.2, Yq12; a bin is excluded if more
            than half of it lies in such bands). Used by karyoscope_summarize.py
            for GC correction and exclusion.
"""

import argparse
import csv
import gzip
import logging
import pathlib
import re

ROOT = "categorized"
# a cytoband label below chromosome level: 1p36.33, 1p36, 1q12, Xq28, ...
BAND_RE = re.compile(r"^(\d+|X|Y)([pq])[\d.]+$")
DEFAULT_PRIMARY = r"^chr(\d+|X|Y)$"
CATEGORY_COLUMNS = ("chrom", "start", "end", "band", "level")
# bands left out of the copy-number totals: their size varies a lot between
# people (satellites, rDNA, heterochromatin), so they say little about dosage
EXCLUDED_CATEGORIES = {"centromeric", "acrocentric"}
EXCLUDED_STAINS = {"gvar", "acen", "stalk"}
REGION_INFO_HEADER = [
    "feature_set", "label", "chrom", "start", "end", "arm", "level", "gc",
    "excluded", "reason",
]  # fmt: skip

LOG = logging.getLogger("feature_beds")


def parse_args():
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    cyto = sub.add_parser("cytoband", help="cytoband BED from the authors' band table")
    cyto.add_argument(
        "--categories",
        required=True,
        type=pathlib.Path,
        help="chm13v2.0_cytoband_categories.tsv of the KaryoScope authors",
    )
    cyto.add_argument(
        "--hierarchy-in",
        required=True,
        type=pathlib.Path,
        help="their cytoband hierarchy (child<TAB>parent)",
    )
    cyto.add_argument("--lengths", required=True, type=pathlib.Path, help=".fai")
    cyto.add_argument("--output", required=True, type=pathlib.Path, help="BED")
    cyto.add_argument("--hierarchy", required=True, type=pathlib.Path)

    bins = sub.add_parser("bins", help="fixed-size bins as a feature set")
    bins.add_argument("--fai", required=True, type=pathlib.Path)
    bins.add_argument("--bin-size", required=True, type=int, help="in bp")
    bins.add_argument("--output", required=True, type=pathlib.Path)
    bins.add_argument("--hierarchy", required=True, type=pathlib.Path)
    bins.add_argument(
        "--primary-pattern",
        default=DEFAULT_PRIMARY,
        help="sequences to bin (default: chr1-22, chrX, chrY)",
    )

    info = sub.add_parser("region-info", help="GC, arm and exclusion per band and bin")
    info.add_argument("--fasta", required=True, type=pathlib.Path, help="(gzipped)")
    info.add_argument("--categories", required=True, type=pathlib.Path)
    info.add_argument("--bin-size", required=True, type=int, help="in bp")
    info.add_argument("--bins-set", required=True, help="e.g. bins_1mb")
    info.add_argument("--output", required=True, type=pathlib.Path)
    info.add_argument("--primary-pattern", default=DEFAULT_PRIMARY)
    return parser.parse_args()


def read_edges(path):
    """Read a 2-column child<TAB>parent hierarchy into an ordered list."""
    with open(path, encoding="utf-8") as handle:
        return [
            tuple(line.rstrip("\n").split("\t")[:2])
            for line in handle
            if line.strip() and not line.startswith("#")
        ]


def write_edges(path, edges):
    """Write a 2-column child<TAB>parent hierarchy."""
    with open(path, "w", encoding="utf-8") as handle:
        for child, parent in edges:
            handle.write(f"{child}\t{parent}\n")


def read_lengths(path):
    """Return {sequence: length} from a .fai."""
    with open(path, encoding="utf-8") as handle:
        return {
            fields[0]: int(fields[1])
            for fields in (line.split("\t") for line in handle)
        }


def check_tree(edges):
    """Raise unless every node has one parent and reaches the root without a cycle."""
    parent_of = {}
    for child, parent in edges:
        if child in parent_of and parent_of[child] != parent:
            raise ValueError(
                f"{child!r} has two parents: {parent_of[child]!r}, {parent!r}"
            )
        parent_of[child] = parent
    for node in parent_of:
        seen = {node}
        current = node
        while current != ROOT:
            current = parent_of.get(current)
            if current is None:
                raise ValueError(f"{node!r} does not reach {ROOT!r}")
            if current in seen:
                raise ValueError(f"cycle in the hierarchy at {node!r}")
            seen.add(current)


def read_leaf_bands(path, parents, nodes):
    """Return [(chrom, start, end, band)] of the bands that are leaves of the hierarchy."""  # noqa: E501
    leaves = []
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [c for c in CATEGORY_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"{path}: missing column(s) {missing}")
        for row in reader:
            band = row["band"]
            if band not in nodes:
                raise ValueError(f"{path}: band {band!r} is not in the hierarchy")
            if band in parents:
                continue
            if row["level"] != "fine":
                LOG.warning("leaf band %s has level %r, not 'fine'", band, row["level"])
            leaves.append((row["chrom"], int(row["start"]), int(row["end"]), band))
    return leaves


def check_leaf_bands(leaves, lengths):
    """Raise on bands off their chromosome or overlapping; warn about uncovered bp."""
    by_chrom = {}
    for chrom, start, end, band in leaves:
        match = BAND_RE.match(band)
        if not match or f"chr{match.group(1)}" != chrom:
            raise ValueError(f"band {band!r} is placed on {chrom}")
        if chrom not in lengths:
            raise ValueError(f"band {band!r}: {chrom} is not in the genome")
        if not 0 <= start < end <= lengths[chrom]:
            raise ValueError(f"band {band!r}: {start}-{end} is outside {chrom}")
        by_chrom.setdefault(chrom, []).append((start, end, band))
    for chrom, bands in by_chrom.items():
        bands.sort()
        covered = 0
        previous_end, previous_band = 0, None
        for start, end, band in bands:
            if start < previous_end:
                raise ValueError(f"bands {previous_band!r} and {band!r} overlap")
            covered += end - start
            previous_end, previous_band = end, band
        uncovered = lengths[chrom] - covered
        if uncovered:
            LOG.warning("%s: %d bp not covered by any band", chrom, uncovered)


def make_cytoband(args):
    """Write the cytoband BED (leaf bands) and hierarchy from the authors' files."""
    edges = read_edges(args.hierarchy_in)
    check_tree(edges)
    parents = {parent for _child, parent in edges}
    nodes = {child for child, _parent in edges} | parents
    leaves = read_leaf_bands(args.categories, parents, nodes)
    if not leaves:
        raise ValueError(f"no leaf bands in {args.categories}")
    lengths = read_lengths(args.lengths)
    check_leaf_bands(leaves, lengths)

    in_bed = {band for *_coords, band in leaves}
    unplaced = sorted(n for n in nodes - parents - in_bed)
    if unplaced:
        LOG.warning("leaf node(s) without coordinates: %s", ", ".join(unplaced))

    order = {chrom: rank for rank, chrom in enumerate(lengths)}
    leaves.sort(key=lambda leaf: (order[leaf[0]], leaf[1]))
    with open(args.output, "w", encoding="utf-8") as bed:
        for chrom, start, end, band in leaves:
            bed.write(f"{chrom}\t{start}\t{end}\t{band}\n")
    write_edges(args.hierarchy, edges)
    LOG.info(
        "wrote %d bands to %s, %d hierarchy edges to %s",
        len(leaves), args.output, len(edges), args.hierarchy,
    )  # fmt: skip


def make_bins(args):
    """Write fixed-size bins of the primary sequences and their hierarchy."""
    primary = re.compile(args.primary_pattern)
    n_bins = 0
    edges = []
    with (
        open(args.fai, encoding="utf-8") as fai,
        open(args.output, "w", encoding="utf-8") as bed,
    ):
        for line in fai:
            chrom, length = line.split("\t")[:2]
            if not primary.match(chrom):
                continue
            length = int(length)
            edges.append((chrom, ROOT))
            for start in range(0, length, args.bin_size):
                end = min(start + args.bin_size, length)
                label = f"{chrom}_{start}_{end}"
                bed.write(f"{chrom}\t{start}\t{end}\t{label}\n")
                edges.append((label, chrom))
                n_bins += 1
    if not n_bins:
        raise ValueError(f"no sequence in {args.fai} matches {args.primary_pattern!r}")
    write_edges(args.hierarchy, edges)
    LOG.info("wrote %d bins of %d bp to %s", n_bins, args.bin_size, args.output)


def read_fasta(path):
    """Yield (name, upper-case sequence) per record of a (gzipped) FASTA."""
    opener = gzip.open if path.suffix == ".gz" else open
    name, chunks = None, []
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        yield name, "".join(chunks)


def gc_fraction(seq):
    """GC share of the non-N bases of a sequence, None if there are none."""
    acgt = len(seq) - seq.count("N")
    if not acgt:
        return None
    return (seq.count("G") + seq.count("C")) / acgt


def band_exclusion(row):
    """Return the reason a band is excluded from the totals, or ''."""
    if row["category"] in EXCLUDED_CATEGORIES:
        return row["category"]
    if row.get("gieStain") in EXCLUDED_STAINS:
        return row["gieStain"]
    return ""


def read_band_rows(path):
    """Return {chrom: [band rows with int coordinates and exclusion reason]}."""
    bands = {}
    with open(path, encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            row["start"], row["end"] = int(row["start"]), int(row["end"])
            row["reason"] = band_exclusion(row)
            bands.setdefault(row["chrom"], []).append(row)
    return bands


def excluded_bp(rows, start, end):
    """Bp of [start, end) covered by excluded fine-level bands."""
    covered = 0
    for row in rows:
        if row["level"] == "fine" and row["reason"]:
            covered += max(0, min(end, row["end"]) - max(start, row["start"]))
    return covered


def make_region_info(args):
    """Write GC, arm and exclusion per band and per bin."""
    bands = read_band_rows(args.categories)
    primary = re.compile(args.primary_pattern)
    out_rows = []
    for chrom, seq in read_fasta(args.fasta):
        if not primary.match(chrom):
            continue
        rows = bands.get(chrom, [])
        p_end = max(
            (r["end"] for r in rows if BAND_RE.match(r["band"]) and "p" in r["band"]),
            default=0,
        )
        for row in rows:
            match = BAND_RE.match(row["band"])
            gc = gc_fraction(seq[row["start"] : row["end"]])
            out_rows.append([
                "cytoband", row["band"], chrom, row["start"], row["end"],
                f"{match.group(1)}{match.group(2)}" if match else "",
                row["level"], "NA" if gc is None else f"{gc:.4f}",
                1 if row["reason"] else 0, row["reason"] or ".",
            ])  # fmt: skip
        name = chrom.removeprefix("chr")
        for start in range(0, len(seq), args.bin_size):
            end = min(start + args.bin_size, len(seq))
            gc = gc_fraction(seq[start:end])
            share = excluded_bp(rows, start, end) / (end - start)
            arm = f"{name}{'p' if (start + end) / 2 < p_end else 'q'}" if p_end else ""
            out_rows.append([
                args.bins_set, f"{chrom}_{start}_{end}", chrom, start, end, arm,
                "bin", "NA" if gc is None else f"{gc:.4f}",
                1 if share > 0.5 else 0,
                f"variable_regions:{share:.2f}" if share > 0.5 else ".",
            ])  # fmt: skip
        LOG.info("%s done", chrom)
    with open(args.output, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(REGION_INFO_HEADER)
        writer.writerows(out_rows)
    LOG.info("wrote %d regions to %s", len(out_rows), args.output)


def main():
    """Dispatch to the chosen subcommand."""
    logging.basicConfig(
        level=logging.INFO, format="[feature_beds] %(levelname)s: %(message)s"
    )
    args = parse_args()
    if args.command == "cytoband":
        make_cytoband(args)
    elif args.command == "region-info":
        make_region_info(args)
    else:
        make_bins(args)


if __name__ == "__main__":
    main()
