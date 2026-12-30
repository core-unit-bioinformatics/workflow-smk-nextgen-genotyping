#!/usr/bin/env python3
"""Condense KaryoScope per-read annotations into per-sample and cohort tables.

Subcommands:
  sample  sum the annotated k-mer bp per label and feature set for one sample
  cohort  merge the per-sample tables into cohort tables:
            SAMPLES.<set>.composition.tsv   per set, fraction per label
            SAMPLES.reference_values.tsv    expected share per label (the baseline)
            SAMPLES.chromosome_dosage.tsv   needs 'chromosome': copies, sex call
            SAMPLES.arm_dosage.tsv          needs 'cytoband': copies per arm
            SAMPLES.cytoband_dosage.tsv     needs 'cytoband': copies per band
            SAMPLES.<bins>_dosage.tsv       needs a 'bins_*' set: copies per bin
            SAMPLES.label_resolution.tsv    per sample and set: share of annotated
                                            bp per hierarchy level (QC)
          Tables whose feature set was not annotated are skipped with a warning.

Copies = expected copies x (sample share / expected share), where a share is the
label's bp divided by the autosomal bp of the same feature set, and the expected
share comes from normal reference genomes (reference values file, or reference
samples of the run): autosomes 2 copies, chrX 2 (from females), chrY 1 (males).
"""

import argparse
import bisect
import collections
import csv
import math
import pathlib
import re
import statistics
import subprocess
import sys

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
CHR_X = "chrX"
CHR_Y = "chrY"
CHROMOSOMES = [*AUTOSOMES, CHR_X, CHR_Y]
NOVEL = "novel"

CHROMOSOME_SET = "chromosome"
CYTOBAND_SET = "cytoband"
BINS_PREFIX = "bins_"
ARM_TABLE = "arm"

# Sex call. With reference values: X copies rounded to a whole number (at most
# X_COPY_TOLERANCE off), Y present from Y_PRESENT_COPIES, absent up to
# Y_ABSENT_COPIES, in between ambiguous (e.g. mosaic loss of Y). Y copies leave
# out the variable Yq12 heterochromatin; normal males then sit at ~0.95-1.05.
X_COPY_TOLERANCE = 0.25
Y_PRESENT_COPIES = 0.7
Y_ABSENT_COPIES = 0.1
# Rough values (ppm of autosomal bp, chromosome set of HKS_CHM13v2_karyo_v2) for a
# first sex call before reference values exist: only used to sort reference
# samples into females (chrX values) and males (chrY values), and as fallback
# when the reference has no female or no male.
BOOTSTRAP_X_DIPLOID_PPM = 53000.0
BOOTSTRAP_Y_PRESENT_PPM = 1000.0
BOOTSTRAP_Y_ABSENT_PPM = 500.0
ARMS = [f"{c.removeprefix('chr')}{arm}" for c in CHROMOSOMES for arm in "pq"]

# cytoband labels (KaryoScope authors' hierarchy): chromosome node "1", band
# group "1p36", band "1p36.33" (chromosome without the "chr" prefix). An arm's
# bp are the sum of its band and band-group labels; k-mers resolved only to the
# chromosome node count for the chromosome's autosomal bp, but for no arm.
CYTOBAND_RE = re.compile(r"^(\d+|X|Y)(?:([pq])([\d.]*))?$")
# bin labels: chr1_0_1000000
BIN_RE = re.compile(r"^(chr(?:\d+|X|Y))_(\d+)_(\d+)$")

# Output order of the labels per feature set (hierarchy of the CHM13 database).
# Labels not listed here follow alphabetically; "none" (chrM) and "novel" last.
LABEL_ORDER = {
    CHROMOSOME_SET: [
        "categorized",
        "autosome", "metacentric", "submetacentric", "acrocentric",
        *AUTOSOMES,
        "sex", CHR_X, CHR_Y,
    ],
    "gene": ["exon", "intron", "intergenic"],
}  # fmt: skip
TAIL_LABELS = ["none", NOVEL]

# Label resolution: hierarchy levels a label can belong to (database hierarchy:
# leaf = most specific label of its set; "top" = directly below the root
# "categorized", e.g. the chromosome node of cytoband/bins or autosome/sex of the
# chromosome set; "intermediate" = in between, e.g. a band group). "other": chrM
# ("none") and labels missing from the hierarchy.
ROOT = "categorized"
RESOLUTION_LEVELS = ["most_specific", "intermediate", "top", ROOT, NOVEL, "other"]

# GC correction: per sample, the running median of copies over the autosomal
# bins sorted by GC (window: a GC_WINDOW_FRACTION-th of the bins, at least
# GC_WINDOW_MIN) is the trend that every bin and band is divided by
GC_WINDOW_FRACTION = 20
GC_WINDOW_MIN = 51
GC_MIN_BINS = 200


def parse_args():
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    smp = sub.add_parser("sample", help="summarize one sample")
    smp.add_argument("--sample", required=True, help="sample name")
    smp.add_argument("--annot-dir", required=True, type=pathlib.Path)
    smp.add_argument("--database", required=True, help="KaryoScope database id")
    smp.add_argument("--feature-sets", required=True, help="comma-separated")
    smp.add_argument("--threads", type=int, default=1)
    smp.add_argument("--output", required=True, type=pathlib.Path)

    coh = sub.add_parser("cohort", help="merge per-sample tables")
    coh.add_argument("--inputs", required=True, nargs="+", type=pathlib.Path)
    coh.add_argument("--feature-sets", required=True, help="comma-separated")
    coh.add_argument("--outdir", required=True, type=pathlib.Path)
    coh.add_argument("--database", required=True, help="KaryoScope database id")
    coh.add_argument(
        "--reference-values",
        type=pathlib.Path,
        help="reference values file (SAMPLES.reference_values.tsv of a reference run)",
    )
    coh.add_argument(
        "--region-info",
        type=pathlib.Path,
        help="<database>.region_info.tsv: GC, arm and exclusion per band and bin",
    )
    coh.add_argument(
        "--min-bin-ppm",
        type=float,
        default=250.0,
        help="bins expected below this share (ppm of autosomal bp) do not count "
        "for chromosome and arm copies (too few unique k-mers)",
    )
    coh.add_argument(
        "--max-bin-mad",
        type=float,
        default=0.06,
        help="flag a sample as noisy if its bins scatter more than this (median "
        "absolute deviation of the GC-corrected bin copies from 2)",
    )
    coh.add_argument(
        "--hierarchy",
        type=pathlib.Path,
        help="the database's hierarchy.tsv (feature_set, child, parent), for the "
        "label resolution table",
    )
    coh.add_argument(
        "--reference-samples",
        default="",
        help="comma-separated normal samples of this run to use as reference "
        "(overrides --reference-values)",
    )
    ref = sub.add_parser(
        "reference", help="reference values from the reads simulated from the genome"
    )
    ref.add_argument("--composition", required=True, type=pathlib.Path)
    ref.add_argument("--database", required=True, help="KaryoScope database id")
    ref.add_argument("--output", required=True, type=pathlib.Path)
    ref.add_argument("--source", default="simulated reads from the reference genome")

    coh.add_argument(
        "--max-deviation",
        type=float,
        default=0.2,
        help="flag copies that deviate from the expected copies by more than this "
        "fraction",
    )
    return parser.parse_args()


def warn(message):
    """Print a warning to stderr (ends up in the rule's log)."""
    print(f"[summarize] WARNING: {message}", file=sys.stderr)


def split_sets(text):
    """Split a comma-separated feature-set list."""
    return [fs for fs in text.split(",") if fs]


def is_bins_set(feature_set):
    """Return True for a fixed-size bin feature set (bins_1mb, ...)."""
    return feature_set.startswith(BINS_PREFIX)


def has_long_dosage(feature_set):
    """Return True for sets reported as long dosage tables instead of compositions."""
    return feature_set == CYTOBAND_SET or is_bins_set(feature_set)


def chrom_rank(chrom):
    """Sort key for a chromosome name with or without the 'chr' prefix."""
    name = chrom.removeprefix("chr")
    if name.isdigit():
        return int(name)
    return {"X": 23, "Y": 24}.get(name, 99)


def parse_cytoband(label):
    """Return (chrom, arm, band) of a cytoband label, or None for other labels."""
    match = CYTOBAND_RE.match(label)
    if not match:
        return None
    chrom, arm, band = match.groups()
    return f"chr{chrom}", arm or "", band or ""


def parse_bin(label):
    """Return (chrom, start, end) of a bin label, or None for other labels."""
    match = BIN_RE.match(label)
    if not match:
        return None
    return match.group(1), int(match.group(2)), int(match.group(3))


def bins_chrom(label):
    """Chromosome of a bin label or of a chromosome node (chr1) in a bins set."""
    parsed = parse_bin(label)
    return parsed[0] if parsed else label


def cytoband_key(label):
    """Genomic sort key: p arm from telomere to centromere, then q arm outwards."""
    chrom, arm, band = parse_cytoband(label)
    number = float(band.rstrip(".")) if band else 0.0
    if arm == "p":
        return (chrom_rank(chrom), 1, -number)
    if arm == "q":
        return (chrom_rank(chrom), 2, number)
    return (chrom_rank(chrom), 0, 0.0)


def bin_key(label):
    """Genomic sort key of a bin label."""
    chrom, start, _end = parse_bin(label)
    return (chrom_rank(chrom), start)


def order_labels(feature_set, labels):
    """Sort labels hierarchically or genomically per feature set."""
    labels = set(labels)
    tail = [lb for lb in TAIL_LABELS if lb in labels]
    if feature_set == CYTOBAND_SET:
        known = sorted((lb for lb in labels if parse_cytoband(lb)), key=cytoband_key)
    elif is_bins_set(feature_set):
        known = sorted((lb for lb in labels if parse_bin(lb)), key=bin_key)
    else:
        known = [lb for lb in LABEL_ORDER.get(feature_set, []) if lb in labels]
    rest = sorted(labels - set(known) - set(tail))
    return known + rest + tail


def count_labels(bed_path, threads):
    """Sum interval lengths (end - start) per label of one bgzipped BED."""
    counts = collections.Counter()
    cmd = ["bgzip", "-dc", "-@", str(threads), str(bed_path)]
    with subprocess.Popen(
        cmd, stdout=subprocess.PIPE, text=True, encoding="utf-8"
    ) as proc:
        for line in proc.stdout:
            if line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t", 4)
            counts[fields[3]] += int(fields[2]) - int(fields[1])
    if proc.returncode != 0:
        raise RuntimeError(f"bgzip failed on {bed_path} (exit {proc.returncode})")
    return counts


def summarize_sample(args):
    """Write one long table (sample, feature_set, label, bp, fraction)."""
    rows = []
    for feature_set in split_sets(args.feature_sets):
        pattern = f"*.{args.database}.{feature_set}.smoothed.bed.gz"
        bed_files = sorted(args.annot_dir.glob(pattern))
        if not bed_files:
            raise FileNotFoundError(f"no {pattern} in {args.annot_dir}")
        counts = collections.Counter()
        for bed_file in bed_files:
            print(f"[summarize] {bed_file.name}", file=sys.stderr)
            counts.update(count_labels(bed_file, args.threads))
        total = sum(counts.values())
        for label in order_labels(feature_set, counts):
            bp = counts[label]
            fraction = bp / total if total else 0.0
            rows.append([args.sample, feature_set, label, bp, f"{fraction:.8f}"])

    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output, ["sample", "feature_set", "label", "bp", "fraction"], rows)


def read_sample_tables(paths):
    """Return {sample: {feature_set: {label: bp}}} from per-sample tables."""
    data = {}
    for path in paths:
        with open(path, encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                per_set = data.setdefault(row["sample"], {})
                labels = per_set.setdefault(row["feature_set"], {})
                labels[row["label"]] = int(row["bp"])
    return data


def write_tsv(path, header, rows):
    """Write a tab-separated table."""
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


# reference values: the expected share of every label for a normal genome


def fmt(value, digits=4):
    """Format a float for the output tables, NA for None."""
    return "NA" if value is None else f"{value:.{digits}f}"


def label_chrom(table, label):
    """Chromosome (chr1 ... chrY) of a label in one of the dosage tables, or None."""
    if table == CHROMOSOME_SET:
        return label if label in CHROMOSOMES else None
    if table in (ARM_TABLE, CYTOBAND_SET):
        parsed = parse_cytoband(label)
        return parsed[0] if parsed else None
    if is_bins_set(table):
        parsed = parse_bin(label)
        return parsed[0] if parsed else None
    return None


def sample_shares(per_set, feature_sets):
    """Return {table: {label: share of the set's autosomal bp}} for one sample."""
    shares = {}
    if CHROMOSOME_SET in feature_sets:
        counts = per_set.get(CHROMOSOME_SET, {})
        autosomal = sum(counts.get(c, 0) for c in AUTOSOMES)
        if autosomal:
            shares[CHROMOSOME_SET] = {
                c: counts.get(c, 0) / autosomal for c in CHROMOSOMES
            }
    if CYTOBAND_SET in feature_sets:
        counts = per_set.get(CYTOBAND_SET, {})
        bands, arms = {}, collections.Counter()
        autosomal = 0
        for label, bp in counts.items():
            parsed = parse_cytoband(label)
            if parsed is None:
                continue
            chrom, arm, band = parsed
            if chrom in AUTOSOMES:
                autosomal += bp
            if arm:
                arms[f"{chrom.removeprefix('chr')}{arm}"] += bp
            if band:
                bands[label] = bp
        if autosomal:
            shares[ARM_TABLE] = {a: arms.get(a, 0) / autosomal for a in ARMS}
            shares[CYTOBAND_SET] = {b: bp / autosomal for b, bp in bands.items()}
    for feature_set in feature_sets:
        if not is_bins_set(feature_set):
            continue
        counts = per_set.get(feature_set, {})
        # bins plus the chromosome nodes (k-mers shared between bins of one
        # chromosome) of the autosomes
        autosomal = sum(bp for lb, bp in counts.items() if bins_chrom(lb) in AUTOSOMES)
        if autosomal:
            shares[feature_set] = {
                lb: bp / autosomal for lb, bp in counts.items() if parse_bin(lb)
            }
    return shares


def expectations_from_samples(shares, sexes, reference):
    """Compute the expected share per table and label from normal samples.

    Autosomes from all of them (2 copies), chrX from the females (2 copies),
    chrY from the males (1 copy).
    """
    groups = {
        "autosome": reference,
        CHR_X: [s for s in reference if sexes.get(s) == "female"],
        CHR_Y: [s for s in reference if sexes.get(s) == "male"],
    }
    for name, label in ((CHR_X, "female"), (CHR_Y, "male")):
        if not groups[name]:
            warn(f"no {label} reference sample: no expected values for {name}")
    expected = {}
    tables = {table for s in reference for table in shares[s]}
    for table in tables:
        labels = {lb for s in reference for lb in shares[s].get(table, {})}
        for label in labels:
            chrom = label_chrom(table, label)
            if chrom is None:
                continue
            group = chrom if chrom in (CHR_X, CHR_Y) else "autosome"
            if not groups[group]:
                continue
            values = [shares[s].get(table, {}).get(label, 0.0) for s in groups[group]]
            expected.setdefault(table, {})[label] = (
                statistics.median(values),
                1 if chrom == CHR_Y else 2,
                len(values),
            )
    return expected


def read_expectations(path, database):
    """Read a reference values file; None if it belongs to another database."""
    expected = {}
    file_database = None
    with open(path, encoding="utf-8", newline="") as handle:
        lines = []
        for line in handle:
            if line.startswith("# database:"):
                file_database = line.split(":", 1)[1].strip()
            elif not line.startswith("#"):
                lines.append(line)
    if file_database != database:
        warn(
            f"{path} is for database {file_database!r}, not {database!r}: "
            "ignored, using the samples of this run as reference"
        )
        return None
    for row in csv.DictReader(lines, delimiter="\t"):
        expected.setdefault(row["table"], {})[row["label"]] = (
            float(row["expected_ppm"]) / 1e6,
            int(row["expected_copies"]),
            int(row["n_samples"]),
        )
    return expected


def write_expectations(path, expected, database, source):
    """Write the reference values used in this run (reusable as default file)."""
    rows = []
    for table in sorted(expected):
        for label in sorted(expected[table], key=lambda lb: table_sort_key(table, lb)):
            share, copies, n_samples = expected[table][label]
            chrom = label_chrom(table, label)
            rows.append([table, label, chrom, f"{share * 1e6:.3f}", copies, n_samples])
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write(f"# database: {database}\n")
        handle.write(f"# source: {source}\n")
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            ["table", "label", "chrom", "expected_ppm", "expected_copies", "n_samples"]
        )
        writer.writerows(rows)


def table_sort_key(table, label):
    """Genomic sort key for a label of any dosage table."""
    if table == CYTOBAND_SET:
        return cytoband_key(label)
    if is_bins_set(table):
        return bin_key(label)
    if table == ARM_TABLE:
        return (ARMS.index(label), 0)
    return (CHROMOSOMES.index(label), 0)


def copies(share, expected):
    """Copy number from a share and its (expected share, expected copies)."""
    if expected is None or expected[0] == 0:
        return None
    return expected[1] * share / expected[0]


def flag(value, expected_copies, max_deviation):
    """Return 'gain', 'loss' or '.' relative to the expected copy number."""
    if value is None or abs(value / expected_copies - 1) <= max_deviation:
        return "."
    return "gain" if value > expected_copies else "loss"


# sex call (chromosome set)


def call_sex_chromosomes(x_copies, y_status):
    """Return (sex_chromosomes, inferred_sex) from X copies and the Y status."""
    x_count = round(x_copies)
    if x_count < 1 or abs(x_copies - x_count) > X_COPY_TOLERANCE:
        x_count = None
    if x_count is None or y_status == "ambiguous":
        return "ambiguous", "ambiguous"
    sex_chromosomes = "X" * x_count + ("Y" if y_status == "present" else "")
    if sex_chromosomes == "X":
        sex_chromosomes = "X0"
    inferred_sex = {"XX": "female", "XY": "male"}.get(sex_chromosomes, "atypical")
    return sex_chromosomes, inferred_sex


def y_status_from(value, present, absent):
    """Return 'present', 'absent' or 'ambiguous' for a Y value and two thresholds."""
    if value >= present:
        return "present"
    if value <= absent:
        return "absent"
    return "ambiguous"


def bootstrap_sexes(shares):
    """Rough sex per sample from fixed ppm values (to pick X/Y reference samples)."""
    sexes = {}
    for sample, per_table in shares.items():
        share = per_table.get(CHROMOSOME_SET)
        if share is None:
            continue
        x_copies = 2 * share[CHR_X] * 1e6 / BOOTSTRAP_X_DIPLOID_PPM
        y_status = y_status_from(
            share[CHR_Y] * 1e6, BOOTSTRAP_Y_PRESENT_PPM, BOOTSTRAP_Y_ABSENT_PPM
        )
        sexes[sample] = call_sex_chromosomes(x_copies, y_status)[1]
    return sexes


def y_status(y_copies, share):
    """Y status from Y copies, or from the bootstrap ppm values without them."""
    if y_copies is None:
        return y_status_from(
            share[CHR_Y] * 1e6, BOOTSTRAP_Y_PRESENT_PPM, BOOTSTRAP_Y_ABSENT_PPM
        )
    return y_status_from(y_copies, Y_PRESENT_COPIES, Y_ABSENT_COPIES)


# region info, GC correction


def read_region_info(path):
    """Return {feature_set: {label: info}} from <database>.region_info.tsv, {} if none."""  # noqa: E501
    region = {}
    if path is None or not path.is_file():
        warn(
            f"no region info ({path}): no GC correction, variable regions not "
            "excluded, copies from shares as before"
        )
        return region
    with open(path, encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            region.setdefault(row["feature_set"], {})[row["label"]] = {
                "chrom": row["chrom"],
                "arm": row["arm"],
                "level": row["level"],
                "gc": None if row["gc"] == "NA" else float(row["gc"]),
                "excluded": row["excluded"] == "1",
            }
    return region


def rank(values):
    """Average ranks (1-based) of a list of numbers."""
    order = sorted(range(len(values)), key=values.__getitem__)
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            ranks[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return ranks


def spearman(xs, ys):
    """Spearman rank correlation of two equally long lists (0 for fewer than 3)."""
    if len(xs) < 3:
        return 0.0
    rx, ry = rank(xs), rank(ys)
    mx, my = statistics.fmean(rx), statistics.fmean(ry)
    cov = sum((a - mx) * (b - my) for a, b in zip(rx, ry, strict=True))
    var = math.sqrt(sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry))
    return cov / var if var else 0.0


class GcModel:
    """A sample's copies-versus-GC trend (running median over its bins)."""

    def __init__(self, points):
        """Fit the trend to (gc, copies) points of autosomal, kept bins."""
        points = sorted(points)
        self.gcs = [gc for gc, _value in points]
        values = [value for _gc, value in points]
        half = max(GC_WINDOW_MIN, len(points) // GC_WINDOW_FRACTION) // 2
        self.trend = [
            statistics.median(values[max(0, i - half) : i + half + 1])
            for i in range(len(points))
        ]
        self.rho = spearman(self.gcs, values)

    def factor(self, gc):
        """Factor that brings copies at this GC content back to the sample's level."""
        if gc is None or not self.gcs:
            return 1.0
        i = bisect.bisect_left(self.gcs, gc)
        if i <= 0:
            level = self.trend[0]
        elif i >= len(self.gcs):
            level = self.trend[-1]
        else:
            x0, x1 = self.gcs[i - 1], self.gcs[i]
            y0, y1 = self.trend[i - 1], self.trend[i]
            level = y0 if x1 == x0 else y0 + (y1 - y0) * (gc - x0) / (x1 - x0)
        return 2 / level if level > 0 else 1.0


def kept_bin(info, expected, min_ppm):
    """Return True for a bin that counts for the totals (not variable, enough k-mers)."""  # noqa: E501
    return (
        info is not None
        and not info["excluded"]
        and info["gc"] is not None
        and expected is not None
        and expected[0] * 1e6 >= min_ppm
    )


def median_or_none(values):
    """Median of a list, None if it is empty."""
    return statistics.median(values) if values else None


def sample_dosage(sample_shares_, expected, region, bins_set, args):
    """Return one sample's GC-corrected copies per bin, band, arm and chromosome.

    Without region info or a bins set: no GC correction, chromosome and arm
    copies from the shares of the chromosome set and the cytoband labels.
    """
    bins_exp = expected.get(bins_set, {}) if bins_set else {}
    bins_info = region.get(bins_set, {}) if bins_set else {}
    raw_bins = {
        label: copies(share, bins_exp.get(label))
        for label, share in sample_shares_.get(bins_set, {}).items()
    }
    points = [
        (bins_info[label]["gc"], value)
        for label, value in raw_bins.items()
        if value is not None
        and parse_bin(label)[0] in AUTOSOMES
        and kept_bin(bins_info.get(label), bins_exp.get(label), args.min_bin_ppm)
    ]
    use_bins = bool(region) and len(points) >= GC_MIN_BINS
    if region and not use_bins:
        warn(f"only {len(points)} usable autosomal bins: no GC correction")
    model = GcModel(points if use_bins else [])

    bins, kept = {}, {}
    for label, value in raw_bins.items():
        info = bins_info.get(label)
        if value is None:
            bins[label] = None
            continue
        bins[label] = value * model.factor(info["gc"] if info else None)
        kept[label] = kept_bin(info, bins_exp.get(label), args.min_bin_ppm)

    band_info = region.get(CYTOBAND_SET, {})
    band_exp = expected.get(CYTOBAND_SET, {})
    bands = {
        label: (
            None
            if copies(share, band_exp.get(label)) is None
            else copies(share, band_exp.get(label))
            * model.factor(band_info.get(label, {}).get("gc"))
        )
        for label, share in sample_shares_.get(CYTOBAND_SET, {}).items()
    }

    chrom, arm = {}, {}
    if use_bins:
        per_chrom, per_arm = (
            collections.defaultdict(list),
            collections.defaultdict(list),
        )
        for label, value in bins.items():
            if value is not None and kept.get(label):
                per_chrom[parse_bin(label)[0]].append(value)
                per_arm[bins_info[label]["arm"]].append(value)
        chrom = {c: median_or_none(per_chrom.get(c, [])) for c in AUTOSOMES + [CHR_X]}
        arm = {a: median_or_none(per_arm.get(a, [])) for a in ARMS}
        # Y: few unique bins, so from its bands, without the variable ones (Yq12)
        y_labels = [
            lb
            for lb in sample_shares_.get(CYTOBAND_SET, {})
            if parse_cytoband(lb)
            and parse_cytoband(lb)[0] == CHR_Y
            and lb in band_info
            and not band_info[lb]["excluded"]
        ]
        y_exp = sum(band_exp[lb][0] for lb in y_labels if lb in band_exp)
        y_obs = sum(
            sample_shares_[CYTOBAND_SET][lb] * model.factor(band_info[lb]["gc"])
            for lb in y_labels
        )
        chrom[CHR_Y] = y_obs / y_exp if y_exp else None
        residuals = [
            abs(bins[lb] - 2)
            for lb, ok in kept.items()
            if ok and parse_bin(lb)[0] in AUTOSOMES
        ]
        bin_mad = median_or_none(residuals)
    else:
        chrom_share = sample_shares_.get(CHROMOSOME_SET, {})
        chrom_exp = expected.get(CHROMOSOME_SET, {})
        chrom = {
            c: copies(chrom_share.get(c, 0.0), chrom_exp.get(c)) for c in CHROMOSOMES
        }
        arm_share = sample_shares_.get(ARM_TABLE, {})
        arm_exp = expected.get(ARM_TABLE, {})
        arm = {a: copies(arm_share.get(a, 0.0), arm_exp.get(a)) for a in ARMS}
        bin_mad = None
    return {
        "chrom": chrom,
        "arm": arm,
        "bands": bands,
        "bins": bins,
        "kept": kept,
        "gc_rho": model.rho if use_bins else None,
        "bin_mad": bin_mad,
        "gc_corrected": use_bins,
    }


def sex_calls(shares, dosage):
    """Return {sample: X/Y copies and sex call} from the samples' dosage values."""
    calls = {}
    for sample, per_table in shares.items():
        share = per_table.get(CHROMOSOME_SET)
        if share is None:
            continue
        x_copies = dosage[sample]["chrom"].get(CHR_X)
        if x_copies is None:
            x_copies = 2 * share[CHR_X] * 1e6 / BOOTSTRAP_X_DIPLOID_PPM
        y_copies = dosage[sample]["chrom"].get(CHR_Y)
        status = y_status(y_copies, share)
        sex_chromosomes, inferred_sex = call_sex_chromosomes(x_copies, status)
        calls[sample] = {
            "x_copies": x_copies,
            "y_copies": y_copies,
            "y_status": status,
            "sex_chromosomes": sex_chromosomes,
            "inferred_sex": inferred_sex,
        }
    return calls


# dosage tables


def qc_status(values, args):
    """'ok', 'noisy' (bins scatter more than --max-bin-mad) or 'NA'."""
    if values["bin_mad"] is None:
        return "NA"
    return "noisy" if values["bin_mad"] > args.max_bin_mad else "ok"


def write_chromosome_dosage(data, calls, dosage, args, path):
    """Write per-sample copies per chromosome, sex call, QC and flags."""
    header = [
        "sample", "total_bp", "autosomal_bp", "autosomal_fraction", "novel_fraction",
        *(f"{c}_copies" for c in AUTOSOMES), "chrX_copies", "chrY_copies",
        "sex_chromosomes", "inferred_sex", "gc_rho", "bin_mad", "qc", "flags",
    ]  # fmt: skip
    rows = []
    for sample in sorted(calls):
        counts = data[sample].get(CHROMOSOME_SET, {})
        total = sum(counts.values())
        autosomal = sum(counts.get(c, 0) for c in AUTOSOMES)
        values = dosage[sample]
        auto = {c: values["chrom"].get(c) for c in AUTOSOMES}
        m = calls[sample]
        flags = [
            f"{c}:{v:.2f}"
            for c, v in auto.items()
            if flag(v, 2, args.max_deviation) != "."
        ]
        if m["sex_chromosomes"] not in ("XX", "XY"):
            flags.append(
                f"sex:{m['sex_chromosomes']}(chrX_copies={fmt(m['x_copies'], 2)},"
                f"chrY_copies={fmt(m['y_copies'], 2)},y={m['y_status']})"
            )
        qc = qc_status(values, args)
        if qc == "noisy":
            flags.insert(0, f"qc:noisy(bin_mad={values['bin_mad']:.3f})")
        rows.append([
            sample, total, autosomal, fmt(autosomal / total, 6),
            fmt(counts.get(NOVEL, 0) / total, 6),
            *(fmt(auto[c], 2) for c in AUTOSOMES),
            fmt(m["x_copies"], 2), fmt(m["y_copies"], 2),
            m["sex_chromosomes"], m["inferred_sex"],
            fmt(values["gc_rho"], 3), fmt(values["bin_mad"], 3), qc,
            ";".join(flags) if flags else ".",
        ])  # fmt: skip
    write_tsv(path, header, rows)


def write_arm_dosage(dosage, args, path):
    """Write per-sample copies per arm (NA where all of an arm is variable) and flags."""  # noqa: E501
    header = ["sample", *(f"{a}_copies" for a in ARMS), "flags"]
    rows = []
    for sample in sorted(dosage):
        values = dosage[sample]["arm"]
        flags = [
            f"{a}:{values[a]:.2f}"
            for a in ARMS
            if not a.startswith(("X", "Y"))
            and flag(values.get(a), 2, args.max_deviation) != "."
        ]
        rows.append([
            sample,
            *(fmt(values.get(a), 2) for a in ARMS),
            ";".join(flags) if flags else ".",
        ])  # fmt: skip
    write_tsv(path, header, rows)


def write_cytoband_dosage(dosage, expected, region, args, path):
    """Write a long table: one row per sample and band, with copies and flag."""
    exp = expected.get(CYTOBAND_SET, {})
    info = region.get(CYTOBAND_SET, {})
    labels = sorted(
        {lb for d in dosage.values() for lb in d["bands"] if parse_cytoband(lb)}
        | {lb for lb in exp if parse_cytoband(lb)},
        key=cytoband_key,
    )
    rows = []
    for sample in sorted(dosage):
        bands = dosage[sample]["bands"]
        for label in labels:
            chrom, arm, _band = parse_cytoband(label)
            value = bands.get(label, 0.0 if label in exp else None)
            band = info.get(label, {})
            excluded = band.get("excluded", False)
            level = band.get("level", "NA")
            mark = (
                flag(value, 2, args.max_deviation)
                if chrom in AUTOSOMES and not excluded and level != "coarse"
                else "."
            )
            rows.append([
                sample, chrom, f"{chrom.removeprefix('chr')}{arm}", label,
                level, "yes" if excluded else "no", fmt(value, 2), mark,
            ])  # fmt: skip
    header = ["sample", "chrom", "arm", "band", "level", "excluded", "copies", "flag"]
    write_tsv(path, header, rows)


def write_bins_dosage(dosage, expected, region, feature_set, args, path):
    """Write a long table: one row per sample and bin, with copies and flag."""
    exp = expected.get(feature_set, {})
    info = region.get(feature_set, {})
    labels = sorted(
        {lb for d in dosage.values() for lb in d["bins"] if parse_bin(lb)}
        | {lb for lb in exp if parse_bin(lb)},
        key=bin_key,
    )
    rows = []
    for sample in sorted(dosage):
        bins, kept = dosage[sample]["bins"], dosage[sample]["kept"]
        for label in labels:
            chrom, start, end = parse_bin(label)
            value = bins.get(label)
            used = kept.get(label, False)
            mark = (
                flag(value, 2, args.max_deviation)
                if chrom in AUTOSOMES and used
                else "."
            )
            gc = info.get(label, {}).get("gc")
            rows.append([
                sample, chrom, start, end, fmt(gc, 3), "no" if used else "yes",
                fmt(value, 2), mark,
            ])  # fmt: skip
    header = ["sample", "chrom", "start", "end", "gc", "excluded", "copies", "flag"]
    write_tsv(path, header, rows)


def write_composition(data, feature_set, path):
    """Write a wide sample x label table of fractions for one feature set."""
    labels = order_labels(
        feature_set, {label for s in data.values() for label in s.get(feature_set, {})}
    )
    rows = []
    for sample in sorted(data):
        counts = data[sample].get(feature_set, {})
        total = sum(counts.values())
        fractions = [
            f"{counts.get(lb, 0) / total:.8f}" if total else "NA" for lb in labels
        ]
        rows.append([sample, total, *fractions])
    write_tsv(path, ["sample", "total_bp", *labels], rows)


# label resolution


def read_hierarchy(path):
    """Return {feature_set: {child: parent}} from a database hierarchy.tsv."""
    hierarchy = {}
    if path is None or not path.is_file():
        warn(
            f"no database hierarchy ({path}): label resolution only tells "
            "categorized / novel / other apart"
        )
        return hierarchy
    with open(path, encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            hierarchy.setdefault(row["feature_set"], {})[row["child"]] = row["parent"]
    return hierarchy


def resolution_level(label, parent_of, parents):
    """Return the hierarchy level of a label (one of RESOLUTION_LEVELS)."""
    if label in (ROOT, NOVEL):
        return label
    if label not in parent_of:
        return "other"
    if label not in parents:
        return "most_specific"
    if parent_of[label] == ROOT:
        return "top"
    return "intermediate"


def write_label_resolution(data, feature_sets, hierarchy, path):
    """Write per sample and feature set the share of annotated bp per level."""
    header = ["sample"]
    for feature_set in feature_sets:
        header += [f"{feature_set}_total_bp"]
        header += [f"{feature_set}_{level}" for level in RESOLUTION_LEVELS]
    rows = []
    for sample in sorted(data):
        row = [sample]
        for feature_set in feature_sets:
            parent_of = hierarchy.get(feature_set, {})
            parents = set(parent_of.values())
            counts = data[sample].get(feature_set, {})
            total = sum(counts.values())
            per_level = collections.Counter()
            for label, bp in counts.items():
                per_level[resolution_level(label, parent_of, parents)] += bp
            row.append(total)
            row += [
                fmt(per_level[level] / total, 6) if total else "NA"
                for level in RESOLUTION_LEVELS
            ]
        rows.append(row)
    write_tsv(path, header, rows)


# cohort


def select_reference(data, text):
    """Return the requested reference samples that are in this run."""
    requested = [s for s in text.split(",") if s]
    reference = [s for s in requested if s in data]
    missing = sorted(set(requested) - set(reference))
    if missing:
        warn(f"reference samples not in this run, ignored: {', '.join(missing)}")
    if not reference:
        raise ValueError("none of the --reference-samples are in this run")
    return reference


def resolve_expectations(data, shares, sexes, args):
    """Return the reference values and where they come from.

    In order of preference: the run's --reference-samples, the
    --reference-values file, all samples of the run.
    """
    if args.reference_samples:
        reference = select_reference(data, args.reference_samples)
        source = f"reference samples of this run: {','.join(reference)}"
    else:
        if args.reference_values and args.reference_values.is_file():
            expected = read_expectations(args.reference_values, args.database)
            if expected is not None:
                source = f"reference values file {args.reference_values}"
                print(f"[summarize] baseline: {source}", file=sys.stderr)
                return expected, source
        reference = sorted(data)
        source = f"all samples of this run (no reference given): {','.join(reference)}"
        warn(
            "no reference values file and no reference samples: copies are relative "
            "to the median of this run's samples"
        )
    if len(reference) < 5:
        warn(f"only {len(reference)} reference samples: medians are not robust")
    print(f"[summarize] baseline: {source}", file=sys.stderr)
    return expectations_from_samples(shares, sexes, reference), source


def summarize_cohort(args):
    """Write the composition tables, the reference values and the dosage tables."""
    data = read_sample_tables(args.inputs)
    feature_sets = split_sets(args.feature_sets)
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)

    for feature_set in feature_sets:
        if not has_long_dosage(feature_set):
            out = outdir.joinpath(f"SAMPLES.{feature_set}.composition.tsv")
            write_composition(data, feature_set, out)

    shares = {s: sample_shares(per_set, feature_sets) for s, per_set in data.items()}
    sexes = bootstrap_sexes(shares)
    if not sexes:
        warn("'chromosome' not annotated: no sex call, no X/Y reference values")
    expected, source = resolve_expectations(data, shares, sexes, args)
    write_expectations(
        outdir.joinpath("SAMPLES.reference_values.tsv"), expected, args.database, source
    )

    region = read_region_info(args.region_info)
    bins_sets = [fs for fs in feature_sets if is_bins_set(fs)]
    if not bins_sets:
        warn("no 'bins_*' set annotated: no GC correction, no bin dosage")
    dosage = {
        sample: sample_dosage(
            shares[sample], expected, region, bins_sets[0] if bins_sets else None, args
        )
        for sample in shares
    }
    for sample in sorted(dosage):
        values = dosage[sample]
        print(
            f"[summarize] {sample}: GC rho {fmt(values['gc_rho'], 3)}, "
            f"bin MAD {fmt(values['bin_mad'], 3)}, QC {qc_status(values, args)}",
            file=sys.stderr,
        )

    calls = sex_calls(shares, dosage)
    if calls:
        out = outdir.joinpath("SAMPLES.chromosome_dosage.tsv")
        write_chromosome_dosage(data, calls, dosage, args, out)

    if CYTOBAND_SET in feature_sets:
        write_arm_dosage(dosage, args, outdir.joinpath("SAMPLES.arm_dosage.tsv"))
        out = outdir.joinpath("SAMPLES.cytoband_dosage.tsv")
        write_cytoband_dosage(dosage, expected, region, args, out)
    else:
        warn("'cytoband' not annotated: skipping arm and band dosage")

    for feature_set in bins_sets:
        out = outdir.joinpath(f"SAMPLES.{feature_set}_dosage.tsv")
        write_bins_dosage(dosage, expected, region, feature_set, args, out)

    hierarchy = read_hierarchy(args.hierarchy)
    out = outdir.joinpath("SAMPLES.label_resolution.tsv")
    write_label_resolution(data, feature_sets, hierarchy, out)


def reference_from_genome(args):
    """Write reference values from the haploid reference genome's simulated reads.

    The genome has one copy of every chromosome, so its shares (relative to
    the autosomes) equal those of a diploid genome with two autosome and two X
    copies; one Y copy of a diploid male is half its Y share.
    """
    data = read_sample_tables([args.composition])
    if len(data) != 1:
        raise ValueError(f"{args.composition}: expected exactly one sample")
    per_set = next(iter(data.values()))
    shares = sample_shares(per_set, list(per_set))
    expected = {}
    for table, labels in shares.items():
        for label, share in labels.items():
            chrom = label_chrom(table, label)
            if chrom is None:
                continue
            if chrom == CHR_Y:
                expected.setdefault(table, {})[label] = (share / 2, 1, 1)
            else:
                expected.setdefault(table, {})[label] = (share, 2, 1)
    for table in (CHROMOSOME_SET, ARM_TABLE, CYTOBAND_SET):
        if table not in expected:
            warn(f"no '{table}' values: the composition lacks its feature set")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    write_expectations(args.output, expected, args.database, args.source)
    print(f"[summarize] reference values written to {args.output}", file=sys.stderr)


def main():
    """Dispatch to the chosen subcommand."""
    args = parse_args()
    if args.command == "sample":
        summarize_sample(args)
    elif args.command == "reference":
        reference_from_genome(args)
    else:
        summarize_cohort(args)


if __name__ == "__main__":
    main()
