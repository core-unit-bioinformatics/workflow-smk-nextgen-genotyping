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
"""

import argparse
import csv
import logging
import pathlib
import re

ROOT = "categorized"
# a cytoband label below chromosome level: 1p36.33, 1p36, 1q12, Xq28, ...
BAND_RE = re.compile(r"^(\d+|X|Y)([pq])[\d.]+$")
DEFAULT_PRIMARY = r"^chr(\d+|X|Y)$"
CATEGORY_COLUMNS = ("chrom", "start", "end", "band", "level")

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


def main():
    """Dispatch to the chosen subcommand."""
    logging.basicConfig(
        level=logging.INFO, format="[feature_beds] %(levelname)s: %(message)s"
    )
    args = parse_args()
    if args.command == "cytoband":
        make_cytoband(args)
    else:
        make_bins(args)


if __name__ == "__main__":
    main()
