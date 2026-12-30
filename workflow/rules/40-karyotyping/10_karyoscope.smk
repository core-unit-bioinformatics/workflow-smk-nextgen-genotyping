import json
import os
import pathlib
import re

import yaml


_KS_CONFIG = config.get("karyoscope", {}) or {}


def karyoscope_list(value):
    """Turn a comma-separated string or a YAML list from the config into a list."""
    if value is None:
        return []
    items = value if isinstance(value, list) else str(value).split(",")
    return [str(item).strip() for item in items if str(item).strip()]


KARYOSCOPE_CONTAINER = str(_KS_CONFIG.get("container", "") or "")
KARYOSCOPE_DB_ID = str(_KS_CONFIG.get("database", "HKS_CHM13v2_karyo_v2"))
KARYOSCOPE_DB_SHA256 = str(_KS_CONFIG.get("database_sha256", "") or "")
KARYOSCOPE_BIN_SIZE_MB = int(_KS_CONFIG.get("bin_size_mb", 1))
KARYOSCOPE_KEEP_READ_ANNOTATIONS = bool(_KS_CONFIG.get("keep_read_annotations", True))
# normal samples of this run to use as baseline (and to derive reference values
# from): parameter file, or --config karyo-reference-samples=A,B,C
KARYOSCOPE_REFERENCE_SAMPLES = karyoscope_list(
    config.get("karyo-reference-samples") or _KS_CONFIG.get("reference_samples")
)
KARYOSCOPE_MAX_DEVIATION = float(_KS_CONFIG.get("max_deviation", 0.2))
# bins expected below this share (ppm of the autosomal bp) are too poor in unique
# k-mers to count for chromosome and arm copies
KARYOSCOPE_MIN_BIN_PPM = float(_KS_CONFIG.get("min_bin_ppm", 250))
# a sample whose GC-corrected bins scatter more than this (median absolute
# deviation from 2 copies) is flagged as noisy
KARYOSCOPE_MAX_BIN_MAD = float(_KS_CONFIG.get("max_bin_mad", 0.06))

KARYOSCOPE_DB_ROOT = DIR_LOCAL_REF.joinpath("karyoscope")
KARYOSCOPE_SOURCES_DIR = KARYOSCOPE_DB_ROOT.joinpath("sources")
KARYOSCOPE_DB_READY = KARYOSCOPE_DB_ROOT.joinpath(f"{KARYOSCOPE_DB_ID}.ready")
KARYOSCOPE_RESULTS_DIR = DIR_RES.joinpath("karyotyping", "karyoscope")

# Reference values: the expected share of every label (chromosome, arm, band,
# bin) in a normal genome; copies = expected copies x sample share / expected
# share. Default file (in the repo, so it is committed with the workflow):
#   workflow/resources/karyoscope/reference_values.<database>.tsv
# or karyoscope.reference_values: <path>.
#
# The default file is derived from the reference genome itself (T2T-CHM13v2.0,
# local_ref/karyoscope/sources/chm13v2.0.fa.gz, the FASTA the database is
# built from): the genome is cut into error-free reads (150 bp every 75 bp,
# exactly 2x coverage everywhere), annotated like a sample, and the share of
# every label is taken as expected value. CHM13 is haploid (one copy of each
# autosome, X and the HG002 Y), so its shares equal those of a diploid genome
# with 2 autosome and 2 X copies; one Y copy is half its Y share.
# If the file is missing, the workflow creates it (rules
# simulate_karyoscope_reference_reads ... create_karyoscope_reference_values);
# without the FASTA it stops with download instructions. To create it anew
# (other database, other bin size), delete the file and run again.
#
# Alternative baseline: normal samples of the run (karyoscope.reference_samples
# or --config karyo-reference-samples=A,B,C), e.g. matched normals; their
# reference values are written to SAMPLES.reference_values.tsv and can be used
# as file. Details: docs/karyoscope/README.md, "Reference values".
KARYOSCOPE_REFERENCE_VALUES = pathlib.Path(
    _KS_CONFIG.get("reference_values")
    or pathlib.Path(workflow.basedir).joinpath(
        "resources", "karyoscope", f"reference_values.{KARYOSCOPE_DB_ID}.tsv"
    )
)
KARYOSCOPE_REFERENCE_GENOME = KARYOSCOPE_SOURCES_DIR.joinpath("chm13v2.0.fa.gz")
KARYOSCOPE_REFERENCE_PROC = DIR_PROC.joinpath("40-karyotyping", "10_karyoscope", "ks_ref")
# per band and bin of the database: coordinates, arm, GC content, and whether it
# is a variable region (centromeric/acrocentric-arm/gvar bands such as 9q12, Yq12)
# left out of the copy-number totals; computed from the genome and the cytoband
# categories, used for the per-sample GC correction
KARYOSCOPE_CATEGORIES = KARYOSCOPE_SOURCES_DIR.joinpath("chm13v2.0_cytoband_categories.tsv")
KARYOSCOPE_REGION_INFO = KARYOSCOPE_DB_ROOT.joinpath(f"{KARYOSCOPE_DB_ID}.region_info.tsv")

# feature sets the summary needs for its dosage tables
KARYOSCOPE_BINS_SET = f"bins_{KARYOSCOPE_BIN_SIZE_MB}mb"
KARYOSCOPE_FEATURE_SETS_DEFAULT = ["chromosome", "gene", "cytoband", KARYOSCOPE_BINS_SET]
# feature sets of a database built by this workflow (build_karyoscope_database)
KARYOSCOPE_BUILD_SETS = ["chromosome", "region", "gene", "cytoband", KARYOSCOPE_BINS_SET]

# source files for building the database: name -> (url, sha256 or "")
KARYOSCOPE_SOURCES = {
    # T2T-CHM13v2.0 genome (analysis set, ~0.9 GB): the complete, gap-free human
    # reference sequence chr1-22, X, Y (HG002 Y), chrM. All k-mers of the
    # database come from it; chrM is excluded from every feature set.
    "chm13v2.0.fa.gz": (
        "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz",  # noqa: E501
        "",  # the build checks the sequence content instead
    ),
    # Centromeric satellite annotation of CHM13 (CenSat v2.1, BED): positions of
    # alpha-satellite arrays (hor, mon), HSat1-3, beta/gamma satellites, rDNA and
    # the centromere transition zones (ct). Source of the 'region' feature set,
    # which also derives p_arm / q_arm from the centromere position.
    "chm13v2.0.cenSatv2.1.bed": (
        "https://raw.githubusercontent.com/hloucks/CenSatData/refs/heads/main/CHM13/chm13v2.0.cenSatv2.1.bed",  # noqa: E501
        "c6f35d83e4b28f33807c2f65df76b78444f246aa9fb82a3c262bde35e6a6a78c",
    ),
    # NCBI RefSeq gene annotation of CHM13 (GTF): genes, transcripts and exons,
    # with RefSeq sequence names (NC_060925.1 = chr1, ...). Source of the 'gene'
    # feature set (exon / intron / intergenic).
    "CHM13.gtf.gz": (
        "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf.gz",  # noqa: E501
        # NCBI updates this file in place; checksum of the version current in
        # Nov 2026 (MD5 b8d2cf659c44bf3773e9dcaa875ac4a1 as in NCBI's md5checksums.txt)
        "a72e1bc4a219b35cdde0f56c3a1333c4137e72e751390dfe30e2046ef115863e",
    ),
    # Cytogenetic bands of CHM13 as defined by the KaryoScope authors (not
    # public yet, shared on request; do not redistribute): coordinates of every
    # band (1p36.33) and band group (1p36) with a category (subtelomeric,
    # interstitial, pericentromeric, centromeric, acrocentric), and the
    # hierarchy band -> band group -> chromosome. Source of the 'cytoband'
    # feature set. Not downloadable: taken from their HKS_human_CHM13_cytoband
    # database, see KARYOSCOPE_SOURCE_HINTS.
    "chm13v2.0_cytoband_categories.tsv": ("", ""),
    "chm13v2.0_cytoband.hierarchy.txt": ("", ""),
}

# where to get the source files that cannot be downloaded
_KS_AUTHOR_DB = "HKS_human_CHM13_cytoband"
_KS_AUTHOR_HINT = (
    f"It is part of the {_KS_AUTHOR_DB} database of the KaryoScope authors "
    "(unpublished, ask the authors). After unpacking it:\n    cp {} <target below>"
)
KARYOSCOPE_SOURCE_HINTS = {
    "chm13v2.0_cytoband_categories.tsv": _KS_AUTHOR_HINT.format(
        f"{_KS_AUTHOR_DB}/chm13v2.0_cytoband_categories.tsv"
    ),
    "chm13v2.0_cytoband.hierarchy.txt": _KS_AUTHOR_HINT.format(
        f"{_KS_AUTHOR_DB}/index/features.cytoband.hierarchy.txt"
    ),
}


# container: a local .sif, or a registry URI (oras://, docker://, library://)
# that Snakemake pulls itself on a server with internet
if not KARYOSCOPE_CONTAINER:
    err_msg = "Error: KaryoScope selected, but no 'karyoscope: container:' is configured."
    logerr(err_msg)
    raise ValueError(err_msg)

if "://" not in KARYOSCOPE_CONTAINER and not pathlib.Path(KARYOSCOPE_CONTAINER).is_file():
    err_msg = f"Configured karyoscope container is not accessible: {KARYOSCOPE_CONTAINER}"
    logerr(err_msg)
    raise FileNotFoundError(err_msg)


# database state at startup: decides whether the database is built or only
# registered
def karyoscope_db_state():
    """Return 'registered', 'present', 'tarball' or 'build' for the configured database."""  # noqa: E501
    installed = KARYOSCOPE_DB_ROOT.joinpath("installed.json")
    if installed.is_file():
        databases = json.loads(installed.read_text(encoding="utf-8")).get("databases", {})
        if KARYOSCOPE_DB_ID in databases:
            return "registered"
    if KARYOSCOPE_DB_ROOT.joinpath(KARYOSCOPE_DB_ID, "manifest.yaml").is_file():
        return "present"
    if KARYOSCOPE_DB_ROOT.joinpath(f"{KARYOSCOPE_DB_ID}.tar.gz").is_file():
        return "tarball"
    return "build"


def karyoscope_available_sets(state):
    """Feature sets the database has (or will have), None if unknown before extraction."""  # noqa: E501
    if state == "build":
        return KARYOSCOPE_BUILD_SETS
    manifest = KARYOSCOPE_DB_ROOT.joinpath(KARYOSCOPE_DB_ID, "manifest.yaml")
    if manifest.is_file():
        return yaml.safe_load(manifest.read_text(encoding="utf-8")).get("feature_sets", [])
    return None


KARYOSCOPE_DB_STATE = karyoscope_db_state()
logout(f"KaryoScope database {KARYOSCOPE_DB_ID}: {KARYOSCOPE_DB_STATE}")


# feature sets: defaults (karyoscope.default_features, or the built-in list)
# plus whatever 'karyo-features' adds (parameter file or
# --config karyo-features=region)
_KS_DEFAULT_FEATURES = (
    karyoscope_list(_KS_CONFIG["default_features"])
    if "default_features" in _KS_CONFIG
    else KARYOSCOPE_FEATURE_SETS_DEFAULT
)
_KS_EXTRA_FEATURES = karyoscope_list(config.get("karyo-features"))
KARYOSCOPE_FEATURE_SETS = list(dict.fromkeys(_KS_DEFAULT_FEATURES + _KS_EXTRA_FEATURES))
if not KARYOSCOPE_FEATURE_SETS:
    err_msg = "Error: no KaryoScope feature sets selected."
    logerr(err_msg)
    raise ValueError(err_msg)

_KS_AVAILABLE_SETS = karyoscope_available_sets(KARYOSCOPE_DB_STATE)
if _KS_AVAILABLE_SETS is not None:
    _KS_MISSING_SETS = [fs for fs in KARYOSCOPE_FEATURE_SETS if fs not in _KS_AVAILABLE_SETS]
    if _KS_MISSING_SETS:
        err_msg = (
            f"Error: feature set(s) {_KS_MISSING_SETS} are not in the KaryoScope database "
            f"{KARYOSCOPE_DB_ID}. Available: {', '.join(_KS_AVAILABLE_SETS)}"
        )
        logerr(err_msg)
        raise ValueError(err_msg)
logout(f"KaryoScope feature sets: {','.join(KARYOSCOPE_FEATURE_SETS)}")

# warn about summary tables that cannot be produced with these feature sets
if "chromosome" not in KARYOSCOPE_FEATURE_SETS:
    logout("WARNING: KaryoScope 'chromosome' not annotated: no chromosome dosage / sex call")
if "cytoband" not in KARYOSCOPE_FEATURE_SETS:
    logout("WARNING: KaryoScope 'cytoband' not annotated: no arm and band dosage")
KARYOSCOPE_BINS_SETS = [fs for fs in KARYOSCOPE_FEATURE_SETS if fs.startswith("bins_")]
if not KARYOSCOPE_BINS_SETS:
    logout("WARNING: no KaryoScope 'bins_*' set annotated: no bin dosage")


# where the copy numbers' baseline comes from
KARYOSCOPE_MAKE_REFERENCE = False
if KARYOSCOPE_REFERENCE_SAMPLES:
    KARYOSCOPE_REFERENCE_VALUES_INPUT = []
    logout(
        "KaryoScope baseline: reference samples of this run "
        f"({','.join(KARYOSCOPE_REFERENCE_SAMPLES)}); their reference values are "
        "written to SAMPLES.reference_values.tsv"
    )
elif KARYOSCOPE_REFERENCE_VALUES.is_file():
    KARYOSCOPE_REFERENCE_VALUES_INPUT = [KARYOSCOPE_REFERENCE_VALUES]
    logout(f"KaryoScope baseline: reference values {KARYOSCOPE_REFERENCE_VALUES}")
elif KARYOSCOPE_REFERENCE_GENOME.is_file() or KARYOSCOPE_DB_STATE == "build":
    # created from the reference genome (downloaded with the database build)
    KARYOSCOPE_REFERENCE_VALUES_INPUT = [KARYOSCOPE_REFERENCE_VALUES]
    KARYOSCOPE_MAKE_REFERENCE = True
    logout(
        f"KaryoScope baseline: reference values {KARYOSCOPE_REFERENCE_VALUES} are "
        f"missing and will be created from {KARYOSCOPE_REFERENCE_GENOME}"
    )
else:
    err_msg = (
        f"Error: no KaryoScope reference values ({KARYOSCOPE_REFERENCE_VALUES}) and no "
        f"reference genome to create them from ({KARYOSCOPE_REFERENCE_GENOME}).\n"
        "Download the genome on a machine with internet access:\n"
        f"    curl -L -o chm13v2.0.fa.gz \"{KARYOSCOPE_SOURCES['chm13v2.0.fa.gz'][0]}\"\n"
        f"copy it to {KARYOSCOPE_REFERENCE_GENOME} and start the workflow again "
        "(or set karyoscope.reference_samples to normal samples of this run)."
    )
    logerr(err_msg)
    raise FileNotFoundError(err_msg)

# feature sets with dosage tables, as far as the database has them: the
# reference values always cover all of them, whatever this run annotates
KARYOSCOPE_REFERENCE_SETS = [
    fs for fs in (_KS_AVAILABLE_SETS if _KS_AVAILABLE_SETS is not None else KARYOSCOPE_FEATURE_SETS)
    if fs in ("chromosome", "cytoband") or fs.startswith("bins_")
]


# cohort tables the summary writes for these feature sets
KARYOSCOPE_COHORT_TABLES = [
    KARYOSCOPE_RESULTS_DIR.joinpath("SAMPLES.reference_values.tsv"),
    KARYOSCOPE_RESULTS_DIR.joinpath("SAMPLES.label_resolution.tsv"),
] + [
    KARYOSCOPE_RESULTS_DIR.joinpath(f"SAMPLES.{fs}.composition.tsv")
    for fs in KARYOSCOPE_FEATURE_SETS
    if fs != "cytoband" and not fs.startswith("bins_")
]
if "chromosome" in KARYOSCOPE_FEATURE_SETS:
    KARYOSCOPE_COHORT_TABLES.append(KARYOSCOPE_RESULTS_DIR.joinpath("SAMPLES.chromosome_dosage.tsv"))
if "cytoband" in KARYOSCOPE_FEATURE_SETS:
    KARYOSCOPE_COHORT_TABLES.append(KARYOSCOPE_RESULTS_DIR.joinpath("SAMPLES.arm_dosage.tsv"))
    KARYOSCOPE_COHORT_TABLES.append(KARYOSCOPE_RESULTS_DIR.joinpath("SAMPLES.cytoband_dosage.tsv"))
for _ks_bins_set in KARYOSCOPE_BINS_SETS:
    KARYOSCOPE_COHORT_TABLES.append(
        KARYOSCOPE_RESULTS_DIR.joinpath(f"SAMPLES.{_ks_bins_set}_dosage.tsv")
    )


# samples: FASTQ input only (CRAM would need --reference, not supported yet)
SAMPLES_KARYOSCOPE = [
    sample for sample in SAMPLES
    if classify_sample_input_type(sample, SAMPLE_INPUT_FILES[sample]) not in (None, "cram")
]

if not SAMPLES_KARYOSCOPE:
    err_msg = "Error: no samples are compatible with KaryoScope annotation (need FASTQ input)."
    logerr(err_msg)
    raise ValueError(err_msg)


# 'karyoscope annotate' names its outputs after each input's file name: inputs
# with the same name (the same FASTQ listed twice, or e.g. two sequencing runs
# with equally named files in different folders) would write the same files and
# break each other's annotation
KARYOSCOPE_INPUT_LINKS_DIR = DIR_PROC.joinpath("40-karyotyping", "10_karyoscope", "ks_inputs")


def karyoscope_annotate_inputs(sample):
    """
    Return the FASTQs to annotate for a sample: each file once, and files that
    share a name linked under unique names (in<N>_<name>). Samples without such
    files get their sample-sheet entries unchanged.
    """
    entries = [str(f) for f in SAMPLE_INPUT_FILES[sample]]
    unique = {}
    for entry in entries:
        unique.setdefault(pathlib.Path(entry).absolute(), entry)
    if len(unique) < len(entries):
        logout(
            f"WARNING: KaryoScope {sample}: the sample sheet lists the same FASTQ "
            "more than once; each file is annotated once"
        )
    names = [path.name for path in unique]
    if len(set(names)) == len(names):
        return list(unique.values())
    link_dir = KARYOSCOPE_INPUT_LINKS_DIR.joinpath(sample)
    link_dir.mkdir(parents=True, exist_ok=True)
    links = []
    for number, path in enumerate(unique, start=1):
        link = link_dir.joinpath(f"in{number}_{path.name}")
        if not (link.is_symlink() and os.readlink(link) == str(path)):
            link.unlink(missing_ok=True)
            link.symlink_to(path)
        links.append(str(link))
    logout(
        f"WARNING: KaryoScope {sample}: FASTQs with the same file name in different "
        f"folders; annotated via unique links in {link_dir}"
    )
    return links


def karyoscope_maybe_temp(path):
    """Mark the per-read annotations temp() unless they should be kept."""
    return path if KARYOSCOPE_KEEP_READ_ANNOTATIONS else temp(path)


def karyoscope_annot_disk_mb(wildcards):
    """Return the disk reserved for one sample's annotations: 2x its FASTQ size (MB)."""
    paths = {
        pathlib.Path(str(f)).absolute() for f in SAMPLE_INPUT_FILES[wildcards.sample]
    }
    size_mb = sum(path.stat().st_size for path in paths if path.exists()) / 1024**2
    return max(int(2 * size_mb), 1000)


def karyoscope_summary_disk_mb(wildcards):
    """
    Return the disk reserved by the summary job: while it runs, the temp
    annotations still exist, so it keeps the annotation's reservation; with
    kept annotations the reservation would not end anyway, so only 1 GB.
    """
    if KARYOSCOPE_KEEP_READ_ANNOTATIONS:
        return 1000
    return karyoscope_annot_disk_mb(wildcards)


# database

if KARYOSCOPE_DB_STATE == "build":

    localrules: fetch_karyoscope_source


    rule fetch_karyoscope_source:
        """
        Download one source file for the database build into
        local_ref/karyoscope/sources. Local rule (runs where Snakemake runs);
        without internet it stops with instructions for a manual download,
        for a file that cannot be downloaded (the authors' cytoband files) with
        instructions where to get it. A file that is already there is not
        downloaded again.
        """
        output:
            source = KARYOSCOPE_SOURCES_DIR.joinpath("{source}")
        wildcard_constraints:
            source = "|".join(re.escape(name) for name in KARYOSCOPE_SOURCES)
        log:
            DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_db", "fetch.{source}.log")
        params:
            script = get_script("karyoscope_fetch_source.sh", extension="sh"),
            url = lambda wildcards: KARYOSCOPE_SOURCES[wildcards.source][0],
            sha256 = lambda wildcards: KARYOSCOPE_SOURCES[wildcards.source][1],
            hint = lambda wildcards: KARYOSCOPE_SOURCE_HINTS.get(wildcards.source, "")
        shell:
            "bash {params.script} '{output.source}' '{params.url}' '{params.sha256}'"
                " '{params.hint}' 2>&1 | tee {log}"


    rule build_karyoscope_database:
        """
        Build and register the workflow's KaryoScope database (chromosome,
        region, gene, the KaryoScope authors' cytoband set, fixed-size bins)
        from the T2T-CHM13v2.0 sources. Memory-hungry (~80 GB peak at k=31).
        """
        input:
            sources = expand(KARYOSCOPE_SOURCES_DIR.joinpath("{source}"), source=KARYOSCOPE_SOURCES)
        output:
            ready = KARYOSCOPE_DB_READY
        log:
            DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_db", f"{KARYOSCOPE_DB_ID}.build.log")
        benchmark:
            DIR_RSRC.joinpath("40-karyotyping", "10_karyoscope", "ks_db", f"{KARYOSCOPE_DB_ID}.build.rsrc")
        container:
            KARYOSCOPE_CONTAINER
        threads: CPU_HIGH
        resources:
            # ~80 GB peak at k=31 (KaryoScope's own CHM13 measurement)
            mem_mb=lambda wildcards, attempt: (128 * 1024) * attempt,
            time_hrs=lambda wildcards, attempt: 4 * attempt
        params:
            script = get_script("karyoscope_build_db.sh", extension="sh"),
            feature_beds = get_script("karyoscope_feature_beds.py"),
            sources_dir = KARYOSCOPE_SOURCES_DIR,
            db_root = KARYOSCOPE_DB_ROOT,
            db_id = KARYOSCOPE_DB_ID,
            bin_size_mb = KARYOSCOPE_BIN_SIZE_MB,
            # HKS memory budget (GB) during the build
            mem_gigas = 32
        shell:
            "bash {params.script} '{params.sources_dir}' '{params.db_root}' '{params.db_id}'"
                " {params.bin_size_mb} {threads} {params.mem_gigas} '{params.feature_beds}'"
                " '{output.ready}' &> {log}"

elif KARYOSCOPE_DB_STATE == "registered" and KARYOSCOPE_DB_READY.is_file():

    # registered and marked ready: the feature sets were checked above against
    # its manifest, so no rule is needed. Defining one here would make
    # Snakemake re-run it whenever the marker came from another rule (e.g.
    # build_karyoscope_database), and hold back everything downstream.
    pass

else:

    localrules: prepare_karyoscope_database


    rule prepare_karyoscope_database:
        """
        Register a KaryoScope database that is already in local_ref/karyoscope
        (folder or tarball) and check that it has the selected feature sets.
        """
        output:
            ready = KARYOSCOPE_DB_READY
        log:
            DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_db", f"{KARYOSCOPE_DB_ID}.db.log")
        container:
            KARYOSCOPE_CONTAINER
        params:
            script = get_script("karyoscope_db.sh", extension="sh"),
            db_root = KARYOSCOPE_DB_ROOT,
            db_id = KARYOSCOPE_DB_ID,
            sha256 = KARYOSCOPE_DB_SHA256,
            feature_sets = ",".join(KARYOSCOPE_FEATURE_SETS)
        shell:
            "bash {params.script} '{params.db_root}' '{params.db_id}' '{params.sha256}'"
                " '{params.feature_sets}' '{output.ready}' 2>&1 | tee {log}"


# reference values from the reference genome (only if the file is missing)

if KARYOSCOPE_MAKE_REFERENCE:

    rule simulate_karyoscope_reference_reads:
        """
        Cut the reference genome into error-free reads (150 bp every 75 bp,
        2x coverage, chrM and reads with N skipped) as an ideal normal sample.
        """
        input:
            genome = KARYOSCOPE_REFERENCE_GENOME
        output:
            reads = temp(KARYOSCOPE_REFERENCE_PROC.joinpath("CHM13_simulated.fq.gz"))
        log:
            DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_ref", "simulate.log")
        benchmark:
            DIR_RSRC.joinpath("40-karyotyping", "10_karyoscope", "ks_ref", "simulate.rsrc")
        container:
            KARYOSCOPE_CONTAINER
        threads: CPU_LOW
        resources:
            mem_mb=lambda wildcards, attempt: 4096 * attempt,
            time_hrs=lambda wildcards, attempt: 4 * attempt
        params:
            script = get_script("karyoscope_simulate_reads.py")
        shell:
            "python3 {params.script} --fasta {input.genome} --read-length 150 --step 75"
                " --output {output.reads} &> {log}"


    rule annotate_karyoscope_reference:
        """Annotate the simulated reads with the dosage feature sets."""
        input:
            reads = rules.simulate_karyoscope_reference_reads.output.reads,
            db_ready = ancient(KARYOSCOPE_DB_READY)
        output:
            annot_dir = temp(directory(KARYOSCOPE_REFERENCE_PROC.joinpath("annot")))
        log:
            DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_ref", "annotate.log")
        benchmark:
            DIR_RSRC.joinpath("40-karyotyping", "10_karyoscope", "ks_ref", "annotate.rsrc")
        container:
            KARYOSCOPE_CONTAINER
        threads: CPU_MEDIUM
        resources:
            mem_mb=lambda wildcards, attempt: (24 * 1024) * attempt,
            time_hrs=lambda wildcards, attempt: 24 * attempt
        params:
            feature_sets = " ".join(f"--feature-set {fs}" for fs in KARYOSCOPE_REFERENCE_SETS),
            db_root = KARYOSCOPE_DB_ROOT,
            db_id = KARYOSCOPE_DB_ID
        shell:
            "mkdir -p {output.annot_dir} && "
            "karyoscope annotate -i {input.reads} -o {output.annot_dir}"
                " --db {params.db_id} --db-root {params.db_root} {params.feature_sets}"
                " --no-keep-presmoothed --no-preserve-order"
                " --threads {threads} &> {log}"


    rule summarize_karyoscope_reference:
        """Sum the annotated bp per label of the simulated reads."""
        input:
            annot_dir = rules.annotate_karyoscope_reference.output.annot_dir
        output:
            table = KARYOSCOPE_REFERENCE_PROC.joinpath("CHM13_simulated.composition.tsv")
        log:
            DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_ref", "summarize.log")
        container:
            KARYOSCOPE_CONTAINER
        threads: CPU_LOW
        resources:
            mem_mb=lambda wildcards, attempt: 2048 * attempt,
            time_hrs=lambda wildcards, attempt: 12 * attempt
        params:
            script = get_script("karyoscope_summarize.py"),
            db_id = KARYOSCOPE_DB_ID,
            feature_sets = ",".join(KARYOSCOPE_REFERENCE_SETS)
        shell:
            "python3 {params.script} sample --sample CHM13_simulated"
                " --annot-dir {input.annot_dir} --database {params.db_id}"
                " --feature-sets {params.feature_sets} --threads {threads}"
                " --output {output.table} &> {log}"


    localrules: create_karyoscope_reference_values


    rule create_karyoscope_reference_values:
        """
        Turn the simulated reads' composition into the reference values file
        (in the repo: commit it, so later runs and other servers reuse it).
        """
        input:
            table = rules.summarize_karyoscope_reference.output.table
        output:
            reference_values = KARYOSCOPE_REFERENCE_VALUES
        log:
            DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_ref", "reference_values.log")
        container:
            KARYOSCOPE_CONTAINER
        params:
            script = get_script("karyoscope_summarize.py"),
            db_id = KARYOSCOPE_DB_ID
        shell:
            "python3 {params.script} reference --composition {input.table}"
                " --database {params.db_id} --output {output.reference_values}"
                " --source 'simulated reads from T2T-CHM13v2.0 (150 bp every 75 bp)'"
                " &> {log}"


# GC content, arm and variable regions per band and bin (for the cohort step)

rule karyoscope_region_info:
    """
    GC content, arm and exclusion (variable heterochromatin) of every band and
    bin, from the reference genome and the authors' cytoband categories.
    """
    input:
        genome = KARYOSCOPE_REFERENCE_GENOME,
        categories = KARYOSCOPE_CATEGORIES
    output:
        region_info = KARYOSCOPE_REGION_INFO
    log:
        DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_db", f"{KARYOSCOPE_DB_ID}.region_info.log")
    container:
        KARYOSCOPE_CONTAINER
    threads: CPU_LOW
    resources:
        mem_mb=lambda wildcards, attempt: 4096 * attempt,
        time_hrs=lambda wildcards, attempt: 2 * attempt
    params:
        script = get_script("karyoscope_feature_beds.py"),
        bin_size_bp = KARYOSCOPE_BIN_SIZE_MB * 1000000,
        bins_set = KARYOSCOPE_BINS_SET
    shell:
        "python3 {params.script} region-info --fasta {input.genome}"
            " --categories {input.categories} --bin-size {params.bin_size_bp}"
            " --bins-set {params.bins_set} --output {output.region_info} &> {log}"


# per-sample annotation and summary

rule run_karyoscope_annotate:
    """
    'karyoscope annotate' on all FASTQ files of a sample in one call (the
    database index is loaded once per feature set). Writes one smoothed BED
    per input file and feature set: read rank, k-mer offsets within the read,
    label.
    """
    input:
        reads = lambda wildcards: SAMPLE_INPUT_FILES[wildcards.sample],
        # ancient(): re-touching the marker (e.g. after moving the project)
        # must not make finished annotations look outdated
        db_ready = ancient(KARYOSCOPE_DB_READY)
    output:
        annot_dir = karyoscope_maybe_temp(directory(
            DIR_PROC.joinpath("40-karyotyping", "10_karyoscope", "ks_annot", "{sample}")
        ))
    log:
        DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_annot", "{sample}.annotate.log")
    benchmark:
        DIR_RSRC.joinpath("40-karyotyping", "10_karyoscope", "ks_annot", "{sample}.annotate.rsrc")
    container:
        KARYOSCOPE_CONTAINER
    threads: CPU_MEDIUM
    resources:
        mem_mb=lambda wildcards, attempt: (24 * 1024) * attempt,
        time_hrs=lambda wildcards, attempt: 24 * attempt,
        # counts against the run's max_temp_disk_mb
        disk_mb=karyoscope_annot_disk_mb
    params:
        inputs = lambda wildcards: " ".join(
            f"-i {f}" for f in karyoscope_annotate_inputs(wildcards.sample)
        ),
        feature_sets = " ".join(f"--feature-set {fs}" for fs in KARYOSCOPE_FEATURE_SETS),
        db_root = KARYOSCOPE_DB_ROOT,
        db_id = KARYOSCOPE_DB_ID
    shell:
        "mkdir -p {output.annot_dir} && "
        "karyoscope annotate {params.inputs} -o {output.annot_dir}"
            " --db {params.db_id} --db-root {params.db_root} {params.feature_sets}"
            " --no-keep-presmoothed --no-preserve-order"
            " --threads {threads} &> {log}"


rule summarize_karyoscope_sample:
    """Sum the annotated k-mer bp per label and feature set for one sample."""
    input:
        annot_dir = rules.run_karyoscope_annotate.output.annot_dir
    output:
        table = DIR_PROC.joinpath(
            "40-karyotyping", "10_karyoscope", "ks_sum", "{sample}.composition.tsv"
        )
    log:
        DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_sum", "{sample}.summarize.log")
    benchmark:
        DIR_RSRC.joinpath("40-karyotyping", "10_karyoscope", "ks_sum", "{sample}.summarize.rsrc")
    # before any further annotation: frees the temp annotations as early as possible
    priority: 10
    container:
        KARYOSCOPE_CONTAINER
    threads: CPU_LOW
    resources:
        mem_mb=lambda wildcards, attempt: 2048 * attempt,
        time_hrs=lambda wildcards, attempt: 12 * attempt,
        # takes over the annotation's reservation until the temp files are gone
        disk_mb=karyoscope_summary_disk_mb
    params:
        script = get_script("karyoscope_summarize.py"),
        db_id = KARYOSCOPE_DB_ID,
        feature_sets = ",".join(KARYOSCOPE_FEATURE_SETS)
    shell:
        "python3 {params.script} sample --sample {wildcards.sample}"
            " --annot-dir {input.annot_dir} --database {params.db_id}"
            " --feature-sets {params.feature_sets} --threads {threads}"
            " --output {output.table} &> {log}"


# cohort tables

rule merge_karyoscope_cohort:
    """
    Merge the per-sample tables into the cohort tables: one composition table
    per feature set (not for cytoband/bins), chromosome dosage and sex call
    (needs 'chromosome'), arm and band dosage (needs 'cytoband'), bin dosage
    (needs a 'bins_*' set), label resolution (share of annotated bp per
    hierarchy level, per sample and set). Copies are GC-corrected per sample;
    chromosome and arm copies are medians of their bins without the variable
    regions; samples with scattered bins get qc=noisy. Copies are relative to the expected share of a
    normal genome: from karyoscope.reference_samples of this run if set, else
    from the reference values file, else the median of all samples.
    """
    input:
        tables = expand(rules.summarize_karyoscope_sample.output.table, sample=SAMPLES_KARYOSCOPE),
        reference_values = KARYOSCOPE_REFERENCE_VALUES_INPUT,
        region_info = KARYOSCOPE_REGION_INFO
    output:
        tables = KARYOSCOPE_COHORT_TABLES
    log:
        DIR_LOG.joinpath("40-karyotyping", "10_karyoscope", "ks_cohort", "SAMPLES.merge.log")
    container:
        KARYOSCOPE_CONTAINER
    threads: CPU_LOW
    resources:
        mem_mb=lambda wildcards, attempt: 8192 * attempt,
        time_hrs=lambda wildcards, attempt: 1 * attempt
    params:
        script = get_script("karyoscope_summarize.py"),
        outdir = KARYOSCOPE_RESULTS_DIR,
        feature_sets = ",".join(KARYOSCOPE_FEATURE_SETS),
        database = KARYOSCOPE_DB_ID,
        # hierarchy levels of the labels, for SAMPLES.label_resolution.tsv
        hierarchy = KARYOSCOPE_DB_ROOT.joinpath(KARYOSCOPE_DB_ID, "hierarchy.tsv"),
        reference_values = lambda wildcards, input: (
            f"--reference-values {input.reference_values}" if input.reference_values else ""
        ),
        reference_samples = ",".join(KARYOSCOPE_REFERENCE_SAMPLES),
        max_deviation = KARYOSCOPE_MAX_DEVIATION,
        min_bin_ppm = KARYOSCOPE_MIN_BIN_PPM,
        max_bin_mad = KARYOSCOPE_MAX_BIN_MAD
    shell:
        "python3 {params.script} cohort --inputs {input.tables}"
            " --feature-sets {params.feature_sets} --outdir {params.outdir}"
            " --database {params.database} --hierarchy {params.hierarchy}"
            " {params.reference_values}"
            " --reference-samples '{params.reference_samples}'"
            " --region-info {input.region_info} --min-bin-ppm {params.min_bin_ppm}"
            " --max-bin-mad {params.max_bin_mad}"
            " --max-deviation {params.max_deviation} &> {log}"


rule run_all_karyoscope_annotation:
    input:
        summary = KARYOSCOPE_COHORT_TABLES
