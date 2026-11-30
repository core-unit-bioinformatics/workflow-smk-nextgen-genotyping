#!/usr/bin/env python3
"""Cut a genome FASTA into error-free single-end reads at a fixed step.

Used to derive KaryoScope reference values from the reference genome itself:
every position is covered exactly read_length / step times, so the share of
each label in the annotated reads is its expected share in an ideal sample.
Reads containing N, and sequences matching --exclude, are skipped.
"""

import argparse
import gzip
import pathlib
import re
import sys


def parse_args():
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fasta", required=True, type=pathlib.Path, help="(gzipped) FASTA"
    )
    parser.add_argument("--read-length", type=int, default=150)
    parser.add_argument("--step", type=int, default=75)
    parser.add_argument(
        "--exclude", default=r"^chrM$", help="regex of sequence names to skip"
    )
    parser.add_argument("--output", required=True, type=pathlib.Path, help="FASTQ.gz")
    return parser.parse_args()


def open_text(path):
    """Open a plain or gzipped text file for reading."""
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def read_fasta(path):
    """Yield (name, sequence) for every record of a FASTA file."""
    name, chunks = None, []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        yield name, "".join(chunks)


def main():
    """Write the tiled reads of every included sequence."""
    args = parse_args()
    exclude = re.compile(args.exclude)
    quality = "I" * args.read_length
    total = 0
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.output, "wt", encoding="utf-8", compresslevel=1) as out:
        for name, seq in read_fasta(args.fasta):
            if exclude.search(name):
                print(f"[simulate] {name}: skipped", file=sys.stderr)
                continue
            n_reads = 0
            for start in range(0, len(seq) - args.read_length + 1, args.step):
                read = seq[start : start + args.read_length]
                if "N" in read:
                    continue
                out.write(f"@{name}_{start}\n{read}\n+\n{quality}\n")
                n_reads += 1
            total += n_reads
            print(f"[simulate] {name}: {len(seq)} bp, {n_reads} reads", file=sys.stderr)
    print(f"[simulate] {total} reads written to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
