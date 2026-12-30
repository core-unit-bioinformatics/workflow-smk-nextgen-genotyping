# KaryoScope read annotation (3rd tool next to PanGenie and locityper)

Adds [KaryoScope](https://github.com/barthel-lab/KaryoScope) `annotate` to
workflow-smk-nextgen-genotyping as an optional third tool (`tools: "...,karyoscope"`).
Every k-mer of every read is labelled against a k-mer database built from T2T-CHM13v2.0:
chromosome of origin, gene structure, cytogenetic band, 1 Mb bin. The per-read labels are then
condensed into per-sample and cohort tables: chromosome, arm, band and bin dosage, plus a
sex call. `karyoscope karyotype` only accepts assemblies, not reads, and isn't part of this
module.

Pinned versions: KaryoScope **2.3.0** (`928be8e`), HKS backend **0.4.0** (`04bbc52`).
The database (`HKS_CHM13v2_karyo_v2`) is built by the workflow itself, see [Database](#database).

## Files

| File | In the repo |
|---|---|
| `karyoscope.def` | `workflow/containers/karyoscope.def` (recipe only; the `.sif` is not committed) |
| `10_karyoscope.smk` | `workflow/rules/40-karyotyping/10_karyoscope.smk` |
| `karyoscope_summarize.py` | `workflow/scripts/karyoscope/` |
| `karyoscope_db.sh` | `workflow/scripts/karyoscope/` (register a database that is present) |
| `karyoscope_fetch_source.sh` | `workflow/scripts/karyoscope/` (download one build source) |
| `karyoscope_build_db.sh` | `workflow/scripts/karyoscope/` (build the database) |
| `karyoscope_feature_beds.py` | `workflow/scripts/karyoscope/` (cytoband BED from the authors' band table, bins) |
| `karyoscope_simulate_reads.py` | `workflow/scripts/karyoscope/` (reference genome → error-free reads) |
| `reference_values.HKS_CHM13v2_karyo_v2.tsv` | `workflow/resources/karyoscope/` (created by the workflow on the first run, then committed; see [Reference values](#reference-values)) |
| `README.md` | `docs/karyoscope/README.md` (this file) |

KaryoScope is wired in through `15-init/05_tools.smk` (`RUN_KARYOSCOPE`), `00_modules.smk`
and `99_aggregate.smk`. The PBS profile stays unchanged; the bind path goes on the command line.

## What the run does

```
first run only (database not present):
  fetch_karyoscope_source      local rule, per source file: download, or use the file that is there
  build_karyoscope_database    cluster job (~80 GB RAM): build + register the database
database already present (folder or tarball in local_ref/karyoscope/):
  prepare_karyoscope_database  local rule: register, check the feature sets
                               (no job at all once the database is registered and marked ready)
first run only (no reference values file):
  simulate_karyoscope_reference_reads, annotate_/summarize_karyoscope_reference,
  create_karyoscope_reference_values   reference genome -> reference values file

per sample (FASTQ, downsampled):
  run_karyoscope_annotate      one smoothed BED per FASTQ and feature set
  summarize_karyoscope_sample  annotated bp per label and feature set
once per database:
  karyoscope_region_info       GC, arm and variable regions per band and bin
cohort:
  merge_karyoscope_cohort      GC-corrected composition, dosage and QC tables
```

## Feature sets

| Set | Default | Labels |
|---|---|---|
| `chromosome` | yes | `chr1` … `chrY`; group labels (`acrocentric`, `autosome`, `sex`, …) for k-mers shared between chromosomes |
| `gene` | yes | `exon`, `intron`, `intergenic` |
| `cytoband` | yes | bands (`5q31.2`), band groups (`5q31`), chromosomes (`5`); band definition of the KaryoScope authors |
| `bins_1mb` | yes | fixed 1 Mb bins, `chr5_131000000_132000000` |
| `region` | no | `p_arm`, `q_arm`, centromeric satellites (`hor`, `hsat2`, `hsat3`, `bsat`, `rDNA`, …) |

Every set can also give `novel` (k-mer not in CHM13: errors, private variants,
contamination) and `none` (chrM).

Labels are hierarchical. A k-mer that occurs in only one band gets that band. One shared
between bands of the same band group gets the band group, between band groups (also on the
same arm) the chromosome, between chromosomes `categorized`. The cytoband hierarchy has no
arm level (it follows the KaryoScope authors' feature set). The `chromosome` hierarchy groups
chromosomes by centromere position (metacentric, submetacentric, acrocentric, sex).

**Choosing feature sets:** the defaults are `karyoscope.default_features` in the parameter
file (built-in: `chromosome,gene,cytoband,bins_1mb`). `karyo-features` adds more, in the
parameter file or on the command line:

```bash
snakemake ... --config karyo-features=region
```

Any name works as long as the database has that set. The workflow checks this at startup
and stops with the list of available sets if not. The summary needs:

| Table | Needs |
|---|---|
| chromosome dosage, sex call | `chromosome` |
| arm and band dosage | `cytoband` |
| bin dosage | a `bins_*` set |

If one of these sets is not annotated, the workflow warns at startup and in the merge log,
and skips that table; the rest is produced as usual.

## Outputs

All in `results/karyotyping/karyoscope/`:

| File | Content |
|---|---|
| `SAMPLES.chromosome_dosage.tsv` | per sample: copies per autosome, X and Y, sex call, GC bias, QC, flags |
| `SAMPLES.arm_dosage.tsv` | per sample: copies per arm (incl. X and Y), flags |
| `SAMPLES.cytoband_dosage.tsv` | long format, per sample and band: copies, flag |
| `SAMPLES.bins_1mb_dosage.tsv` | long format, per sample and bin: start, end, copies, flag |
| `SAMPLES.reference_values.tsv` | the expected values used as baseline in this run (see [Reference values](#reference-values)) |
| `SAMPLES.label_resolution.tsv` | per sample and feature set: share of annotated bp per hierarchy level (QC, see below) |
| `SAMPLES.<set>.composition.tsv` | per feature set (not cytoband/bins): sample × label, fraction of annotated bp |

Per sample: `<proc>/40-karyotyping/10_karyoscope/ks_sum/<sample>.composition.tsv` (long
format: set, label, bp, fraction) and the raw per-read BEDs in `.../ks_annot/<sample>/`. The
raw BEDs are large (each feature set adds roughly one BED of the size of the `chromosome`
one). With `keep_read_annotations: false` they're `temp()` and get deleted once the sample is
summarized.

Disk use counts against the run's `max_temp_disk_mb` (`--config max_temp_disk_mb=...`, default
700 GB). Each annotation job reserves twice its FASTQ size. Its summary job runs with priority
over new annotations and keeps the same reservation until the temp annotations are deleted. So
the cap limits annotations that are running plus those waiting to be summarized. For a large
cohort at full depth, set the cap to the space you're willing to use, e.g. `7000000` for about
40 jobs at once.

Labels are sorted by hierarchy (`chromosome`: `categorized`, `autosome`, `metacentric`,
`submetacentric`, `acrocentric`, `chr1` … `chr22`, `sex`, `chrX`, `chrY`; `gene`: `exon`,
`intron`, `intergenic`) or genomically (bands from the p-arm telomere through the centromere
to the q-arm telomere; bins by position). `novel` comes last.

### How the copy numbers work

- **share**: bp of a label divided by the autosomal bp *of the same feature set* (labels
  on chr1–22, group labels within a chromosome included). Independent of sequencing depth.
- **copies** = expected copies × sample share / expected share. The expected share is what a
  normal genome shows for that label: autosomes 2 copies, chrX 2 copies (taken from female
  references), chrY 1 copy (from male references). So a female shows ~2 X copies and ~0 Y,
  a male ~1 X and ~1 Y, a trisomy 21 ~3 copies of chr21.
- **GC correction** (per sample): sequencing over- or under-represents GC-rich DNA,
  differently in every sample. The cohort step fits the sample's bin copies against the
  bins' GC content (running median over the autosomal bins sorted by GC) and divides every
  bin and band by that trend. Without it, GC-rich chromosomes (1, 17, 19, 22) or GC-poor
  ones (4, 5, 13, 18) shift by up to ±0.5 copies in otherwise normal samples.
- **variable regions are left out**: centromeric bands, the short arms of the acrocentric
  chromosomes and `gvar` heterochromatin (1q12, 9q12, 16q11.2, Yq12) vary a lot in size
  between people, so they say little about dosage. Bins more than half inside them, and
  bins with few unique k-mers (expected below `min_bin_ppm`, default 250 ppm), don't count.
- **chromosome and arm copies** are the median of their remaining GC-corrected bins; chrY
  copies come from its bands without Yq12 (few unique bins). Band copies are GC-corrected
  too; excluded bands are still listed, marked `excluded`, and never flagged.
- **flag / flags**: `loss` / `gain` (or `5q:1.02`) where the copies deviate from the expected
  copies by more than `max_deviation` (default 0.2, i.e. below 1.6 or above 2.4 for
  autosomes). Only autosomes are flagged; X/Y are covered by the sex call.
- **qc**: `noisy` if the GC-corrected autosomal bins scatter more than `max_bin_mad` (median
  absolute deviation from 2, default 0.06). Normal samples sit at ~0.01–0.04; `noisy`
  samples (e.g. a library prep with strong fragment-level bias) give false gains and
  losses of whole chromosome groups, so their flags should not be trusted.

The GC content, arm and exclusion of every band and bin come from
`local_ref/karyoscope/<database>.region_info.tsv`, which the rule `karyoscope_region_info`
computes once from the genome FASTA and the cytoband categories (a few minutes).

Where the expected shares come from, in order of preference:

1. `karyoscope.reference_samples` (or `--config karyo-reference-samples=A,B,C`): normal
   samples in the same run, e.g. matched normals.
2. The reference values file (`karyoscope.reference_values`, default
   `workflow/resources/karyoscope/reference_values.<database>.tsv`), derived from the
   reference genome itself, see [Reference values](#reference-values). If it is missing,
   the workflow creates it.

Limits: tumour purity and subclonality dilute the signal (50 % tumour cells and one lost
arm give ~1.5 copies instead of 1); copy-neutral loss of heterozygosity is invisible (counts
only, no alleles); the GC correction works on 1 Mb bins and doesn't remove bias at the
scale of single fragments (such samples end up `qc=noisy`). In 8 normal test samples
(simulated reference), chromosomes stayed within ±0.12 and arms within ±0.15 of 2, about
0.3 % of the 1 Mb bins and 1.5 % of the bands were flagged. Whole chromosomes and arms are
robust; single bands and bins are best read as runs of neighbouring bins.

**`SAMPLES.chromosome_dosage.tsv`**:

| Column | Meaning |
|---|---|
| `total_bp` | annotated k-mer bp in the `chromosome` set, all labels |
| `autosomal_bp`, `autosomal_fraction` | bp labelled `chr1`–`chr22` exactly (no group labels), and their share of `total_bp` |
| `novel_fraction` | share of `novel`; high values point to contamination or poor quality |
| `chr1_copies` … `chr22_copies` | copies per autosome |
| `chrX_copies` | ~2 for XX, ~1 for XY |
| `chrY_copies` | ~0 for XX, ~1 for XY |
| `sex_chromosomes` | X copies rounded (at most 0.25 off a whole number), Y present from 0.7 copies, absent up to 0.1: `XX`, `XY`, `X0`, `XXY`, `XXX`, … or `ambiguous` (e.g. Y between 0.1 and 0.7: mosaic loss of Y; normal males sit at ~0.95–1.05) |
| `inferred_sex` | `female` (XX), `male` (XY), `atypical`, `ambiguous` |
| `gc_rho` | Spearman correlation of the bin copies with GC before correction (the sample's GC bias) |
| `bin_mad` | median absolute deviation of the GC-corrected autosomal bins from 2 |
| `qc` | `ok` or `noisy` (`bin_mad` above `max_bin_mad`) |
| `flags` | `qc:noisy(...)` first if so, autosomes off by more than `max_deviation` (e.g. `chr8:2.91`), plus `sex:<call>(...)` for anything other than XX/XY |

The sex call works on these copies. Without reference values (or with a reference lacking
females or males), it falls back to rough built-in values for chrX and chrY; these also sort
the reference samples into females and males when reference values are derived.

**`SAMPLES.arm_dosage.tsv`**: one `<arm>_copies` column per arm (`1p_copies` …
`Yq_copies`), `flags` (e.g. `5q:1.02;17p:1.24`). An arm's value is the median of its
GC-corrected bins. The short arms of the acrocentric chromosomes (13p, 14p, 15p, 21p, 22p)
are almost entirely variable sequence (rDNA, satellites) and come out `NA`.

**`SAMPLES.cytoband_dosage.tsv`**: `sample`, `chrom`, `arm`, `band`, `level` (`fine`: a band;
`coarse`: a band group such as `5q31`, holding only k-mers that could be placed to the group,
a tiny share and never flagged), `excluded` (variable region, never flagged), `copies`,
`flag`.

**`SAMPLES.bins_1mb_dosage.tsv`**: `sample`, `chrom`, `start`, `end`, `gc`, `excluded`
(variable region or too few unique k-mers; not counted, never flagged), `copies`, `flag`. The
last bin of each chromosome is shorter.

**`SAMPLES.label_resolution.tsv`**: one row per sample; per feature set `<set>_total_bp` and
the share of annotated bp at each level of the database hierarchy:

| Column | Meaning (cytoband / bins_1mb / chromosome) |
|---|---|
| `<set>_most_specific` | a leaf: single band / single bin / single chromosome |
| `<set>_intermediate` | between leaf and top: band group / – / centromere type (metacentric, …) |
| `<set>_top` | directly below the root: chromosome node / chromosome node / autosome, sex |
| `<set>_categorized` | the root: k-mers shared between chromosomes (satellites, segmental duplications, acrocentric short arms) |
| `<set>_novel` | not in CHM13: sequencing errors, private variants, contamination |
| `<set>_other` | chrM (`none`) and labels missing from the hierarchy |

The levels come from the database's `hierarchy.tsv`. Shares are of annotated (smoothed) k-mer
bp, not of reads. Samples with a high `novel` or `categorized` share, or a low
`most_specific` share compared with the rest of the cohort, deserve a closer look.

Arm, band and bin tables answer different questions: the arm table gives the overview, the
band table names the affected region in cytogenetic terms (e.g. 5q31–q33), the bin table
shows where within an arm the change starts and ends.

## Reference values

The expected share of every label (chromosome, arm, band, bin) for a normal genome. It
can't be read from the database (which stores each k-mer once, however often it occurs in
the genome), so the workflow measures it on the reference genome itself:

1. `simulate_karyoscope_reference_reads`: cut T2T-CHM13v2.0
   (`local_ref/karyoscope/sources/chm13v2.0.fa.gz`, the FASTA the database is built from)
   into error-free reads, 150 bp every 75 bp, i.e. exactly 2× coverage everywhere (chrM and
   reads containing N skipped; ~41 M reads)
2. `annotate_karyoscope_reference`, `summarize_karyoscope_reference`: annotate and
   summarize them like a sample, with every dosage feature set the database has
   (`chromosome`, `cytoband`, `bins_*`)
3. `create_karyoscope_reference_values`: write the shares as
   `workflow/resources/karyoscope/reference_values.<database>.tsv`

CHM13 is haploid (one copy of every autosome, X, and the HG002 Y). Only proportions count,
so its shares equal those of a diploid genome with 2 autosome and 2 X copies; the
expectation for one Y copy is half its Y share.

At startup the workflow checks, in this order: `reference_samples` set → use those; the
reference values file exists → use it; the genome FASTA exists (or the database is being
built, which downloads it) → create the file first; otherwise stop with the download command
for the FASTA.

The file sits in the repo (next to `containers/`, `rules/`, `scripts/`), so **commit it**
after the first run: later runs and other servers use it without recreating it. It is tied
to the database (`# database:` line); for another database or bin size, delete it and run
again.

**What the simulation doesn't contain:** sequencing errors, GC bias and individual variation
(e.g. the very variable satellite and rDNA arrays on the acrocentric short arms). Real
samples have all of these, so their copies can deviate slightly from 2 in some places. Whole
chromosomes and arms should be close; to check single bands and bins, run a few known
normal samples and look at how far they deviate.

**Alternative: normal samples as reference.** Set `karyoscope.reference_samples` (or
`--config karyo-reference-samples=A,B,C`) to normal samples of the run, e.g. matched
normals, or public normal genomes. Autosomes then come from all of them, chrX from the
females, chrY from the males; the values used are written to `SAMPLES.reference_values.tsv`,
which can also serve as `karyoscope.reference_values` for later runs. Downsampled normal
genomes (e.g. 1000 Genomes samples already on the cluster) can be added to the sample sheet
for that.

## Database

The workflow uses its own database, `HKS_CHM13v2_karyo_v2` (`karyoscope.database`), with the
feature sets `chromosome`, `region`, `gene` (all three following KaryoScope's CHM13 recipe),
`cytoband` and `bins_1mb`. The official `HKS_human_CHM13_v2` lacks `cytoband` and bins, and
its `repeat`, `acrocentric` and `subtelomeric` sets are not part of this one.

`cytoband` uses the band definition of the KaryoScope authors (`HKS_human_CHM13_cytoband`,
not public yet, shared on request; **do not redistribute it and keep its files out of the
repo**): band coordinates on CHM13 with a category (subtelomeric, interstitial,
pericentromeric, centromeric, acrocentric) and the hierarchy band → band group →
chromosome. The workflow rebuilds this set from their two text files, in the same database
as the other sets, so one annotate pass gives all of them.

At startup, the workflow checks `local_ref/karyoscope/`:

1. database registered in `installed.json` → use it
2. folder `<database>/` or tarball `<database>.tar.gz` present →
   `prepare_karyoscope_database` registers it (checks `database_sha256` if set)
3. nothing present → build it:
   - `fetch_karyoscope_source` downloads each missing source file into
     `local_ref/karyoscope/sources/`. Without internet it stops and prints the `curl` command
     and the target path; for the two cytoband files (not downloadable) it says where they
     come from. Files that are already there are used as they are.
   - `build_karyoscope_database` (cluster job in the container) builds and registers it.

In every case it then checks that the database has all selected feature sets.

### Building on a server without internet

**1. On a machine with internet**, download the three public source files (~1 GB in total):

```bash
mkdir karyoscope_sources && cd karyoscope_sources
curl -L -o chm13v2.0.fa.gz \
  https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz
curl -L -o chm13v2.0.cenSatv2.1.bed \
  https://raw.githubusercontent.com/hloucks/CenSatData/refs/heads/main/CHM13/chm13v2.0.cenSatv2.1.bed
curl -L -o CHM13.gtf.gz \
  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.gtf.gz

sha256sum -c - <<'EOF'
c6f35d83e4b28f33807c2f65df76b78444f246aa9fb82a3c262bde35e6a6a78c  chm13v2.0.cenSatv2.1.bed
a72e1bc4a219b35cdde0f56c3a1333c4137e72e751390dfe30e2046ef115863e  CHM13.gtf.gz
EOF
```

The FASTA's sequence content is checked during the build. The file names must stay exactly
as above.

**2. Copy them to the server**, into the working directory's `local_ref/karyoscope/sources/`:

```bash
rsync -P karyoscope_sources/* <server>:<wd>/local_ref/karyoscope/sources/
```

**3. Add the two cytoband files of the KaryoScope authors.** Unpack their
`HKS_human_CHM13_cytoband.tar.gz` anywhere outside the repo (check it first with their
`.sha256` file), then:

```bash
db=/path/to/unpacked/HKS_human_CHM13_cytoband
src=<wd>/local_ref/karyoscope/sources
cp "$db/chm13v2.0_cytoband_categories.tsv" "$src/"
cp "$db/index/features.cytoband.hierarchy.txt" "$src/chm13v2.0_cytoband.hierarchy.txt"
```

**4. Start the workflow as usual.** The dry run should list `build_karyoscope_database` ×1
and no `fetch_karyoscope_source` (all sources are there). To build only
the database:

```bash
snakemake --profile <profile> --configfile <params>.yaml "$BIND" \
    --until build_karyoscope_database
```

Build job (`build_karyoscope_database`): 16 threads, 128 GB, 4 h, set in the rule like all
other resources. KaryoScope measured ~20 min and ~80 GB peak for a comparable CHM13 build.
On a machine with little RAM, `karyoscope_build_db.sh` takes an optional last argument, a
scratch directory for HKS's external-memory mode (~6× less memory, ~1.4× the time). Disk:
~60 GB free in `local_ref/karyoscope/` during the build, ~25 GB afterwards. The build log is
`log/40-karyotyping/10_karyoscope/ks_db/<database>.build.log`; the small build inputs
(spec, hierarchies) stay in `local_ref/karyoscope/<database>/build_inputs/`.

On a server with internet, steps 3 and 4 are enough: the public sources are downloaded
automatically.

The official `HKS_human_CHM13_v2` can stay in `local_ref/karyoscope/` (it's simply not used)
or be deleted, together with its entry in `installed.json`. To use it anyway, set
`database: HKS_human_CHM13_v2` and `default_features: "chromosome,gene"` (arm, band and bin
tables are then skipped).

## Container

The container can't be built on the server: the build pulls the base image from Docker Hub,
the sources from GitHub, the Rust crates for `hks` from crates.io and a package from PyPI.
Build it on a machine with internet and Apptainer:

```bash
sudo apptainer build karyoscope_2.3.0.sif workflow/containers/karyoscope.def   # or --fakeroot
apptainer test karyoscope_2.3.0.sif
rsync -P karyoscope_2.3.0.sif <server>:/path/to/containers/
```

It contains everything the database build needs as well (`karyoscope build`, `hks`,
`samtools`, `bgzip`, and KaryoScope's recipe files under `/opt/KaryoScope`).

## Parameter file

```yaml
# KaryoScope feature sets to annotate IN ADDITION to the defaults
# (karyoscope.default_features). Comma-separated, empty = none.
# This can also be set via --config karyo-features=... on the CLI instead
karyo-features: ""

# KaryoScope (read-level k-mer annotation)
karyoscope:
  # local .sif, or a registry URI Snakemake pulls itself (oras://..., server with internet)
  container: /path/to/containers/karyoscope_2.3.0.sif
  # database id in local_ref/karyoscope/; built by the workflow if not present
  database: HKS_CHM13v2_karyo_v2
  # optional: checked when a hand-copied tarball <database>.tar.gz is found
  database_sha256: ""
  # always-annotated feature sets; the summary needs chromosome (chromosome
  # dosage, sex), cytoband (arm and band dosage) and bins_1mb (bin dosage)
  default_features: "chromosome,gene,cytoband,bins_1mb"
  # bin size of the bins_<N>mb feature set (database build only)
  bin_size_mb: 1
  # keep the large per-read BEDs after summarizing (false = temp())
  keep_read_annotations: true
  # baseline for the copy numbers: normal samples of this run (e.g. matched
  # normals); also --config karyo-reference-samples=A,B. Empty: use the
  # reference values file below
  reference_samples: ""
  # expected values of normal genomes (see "Reference values"); default:
  # workflow/resources/karyoscope/reference_values.<database>.tsv
  # reference_values: /path/to/reference_values.tsv
  # flag copies that deviate from the expected copies by more than this
  # fraction (0.2: autosomes below 1.6 or above 2.4)
  max_deviation: 0.2
  # bins expected below this share (ppm of the autosomal bp) have too few unique
  # k-mers and don't count for chromosome and arm copies
  min_bin_ppm: 250
  # flag a sample as noisy if its GC-corrected bins scatter more than this
  # (median absolute deviation from 2 copies; normal samples ~0.01-0.04)
  max_bin_mad: 0.06
```

`bin_size_mb: 1` makes the bin set `bins_1mb`; another size gives e.g. `bins_5mb` (then also
change `default_features`, and build a new database or give it a new `database` id).

## Running

KaryoScope uses **downsampled** FASTQs (~1–2× coverage), while PanGenie and locityper need
the full data, so it runs in its own working directory with its own sample sheet and
`--config tools=karyoscope`. File names must end in `.fq.gz`/`.fastq.gz`: KaryoScope decides
by the extension whether an input is reads, and treats anything else as an assembly (all
read names in memory, which runs out of memory on WGS).

KaryoScope names its outputs after each input's file name. If a sample has several FASTQs
with the same name (e.g. a top-up run in another folder), the workflow links them under
unique names (`in1_…`, `in2_…`) in `proc/40-karyotyping/10_karyoscope/ks_inputs/<sample>/`
and annotates the links; the same path listed twice is annotated once. Both are reported as
warnings at startup. Other samples get their sample-sheet paths unchanged.

The container sees the working directory automatically. Everything else (FASTQs, and the
repo with the scripts when Snakemake runs with `-d`) needs a bind path on the command line.
On hilbert, Apptainer comes as a module:

```bash
module load apptainer/1.2.5
BIND='--apptainer-args=--bind /gpfs/project/projects/medbioinf'

snakemake -n --profile <profile> --configfile <params>.yaml --config tools=karyoscope "$BIND"
snakemake    --profile <profile> --configfile <params>.yaml --config tools=karyoscope "$BIND"
```

Resources per sample (`run_karyoscope_annotate`): `CPU_MEDIUM` threads, 24 GB (HKS keeps a
~10 GB index in memory), 24 h; `summarize_karyoscope_sample` 12 h; both scaled per attempt.
These are sized for full-depth test samples; set them from the `.rsrc` benchmarks once the
real (downsampled) data has run.

## Checks after the first cohort

- `inferred_sex` against the sample metadata (also a sample-swap test). `ambiguous` with
  `chrY_copies` between 0.1 and 0.7 is usually mosaic loss of Y (common in older men).
- `qc`: `noisy` samples (high `bin_mad`) give unreliable copies; look at them separately.
- Autosome and arm copies of `ok` samples should sit within ~±0.1 of 2. If single
  chromosomes are shifted the same way in all samples, the lab differs from the reference
  data (use normal samples of the run as `reference_samples`).
- `novel_fraction` outliers: contamination or low quality.

## Moving to another server

The KaryoScope rules use no conda envs and no wrappers, only the container. A new server
needs Snakemake, Apptainer (compute nodes and the node Snakemake runs on), the `.sif` and
`local_ref/karyoscope/` (copy as is, including `sources/` for the region info; `installed.json`
stores the database folder relative to its root). It needs no internet and no conda mirror. Then adjust `karyoscope.container`, the
sample sheet paths, the profile (absolute script paths, account) and the `--bind` paths.
If finished results move along, run once with `--rerun-triggers mtime` so changed paths in
`params` don't trigger reruns.

On a server with internet, the container can also come from a registry. Push it once with
`apptainer push karyoscope_2.3.0.sif oras://ghcr.io/<user>/karyoscope:2.3.0` and set
`container: oras://ghcr.io/<user>/karyoscope:2.3.0`. Snakemake pulls it on the first run.