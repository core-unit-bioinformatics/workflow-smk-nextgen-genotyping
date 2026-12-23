#!/usr/bin/env bash
# Compare the cytoband labels of the rebuilt database with the KaryoScope
# authors' HKS_human_CHM13_cytoband on the same reads (scratch check, not part
# of the workflow). Run inside an interactive job with ~32 GB and 8 cores.
#
# Usage: compare_cytoband.sh FASTQ_GZ [N_READS]
set -euo pipefail

fastq=$1
n_reads=${2:-2000000}

# --- adjust if needed ---------------------------------------------------------
WD=/gpfs/project/projects/medbioinf/projects/cubi/projects/nextgen-genotyping/workdirs/wd
REPO=/path/to/workflow-smk-nextgen-genotyping
SIF=${WD}/input_data/karyoscope_2.3.0.sif
OUR_ROOT=${WD}/local_ref/karyoscope
OUR_DB=HKS_CHM13v2_karyo_v2
AUTHOR_ROOT=${WD}/local_ref/karyoscope/karyoscope_author_share/unpacked
AUTHOR_DB=HKS_human_CHM13_cytoband
OUT=${WD}/scratch/cytoband_compare
THREADS=8
# ------------------------------------------------------------------------------

ks() { apptainer exec --bind /gpfs/project/projects/medbioinf "${SIF}" "$@"; }
log() { echo "[compare] $(date '+%F %T') $*"; }

mkdir -p "${OUT}"/{authors,ours}
reads=${OUT}/test_reads.fq.gz   # must end in .fq.gz (read input, not assembly)
if [[ ! -s "${reads}" ]]; then
    log "taking the first ${n_reads} reads of ${fastq}"
    zcat "${fastq}" | head -n $((4 * n_reads)) | gzip -1 > "${reads}"
fi

if [[ ! -f "${AUTHOR_ROOT}/installed.json" ]] || ! grep -q "${AUTHOR_DB}" "${AUTHOR_ROOT}/installed.json"; then
    log "registering ${AUTHOR_DB} in its own registry ${AUTHOR_ROOT}"
    ks karyoscope register "${AUTHOR_DB}" --db-root "${AUTHOR_ROOT}"
fi

for side in authors ours; do
    if [[ ${side} == authors ]]; then db=${AUTHOR_DB}; root=${AUTHOR_ROOT}; else db=${OUR_DB}; root=${OUR_ROOT}; fi
    if ! ls "${OUT}/${side}"/*."${db}".cytoband.smoothed.bed.gz &> /dev/null; then
        log "annotating with ${db}"
        ks karyoscope annotate -i "${reads}" -o "${OUT}/${side}" --db "${db}" --db-root "${root}" \
            --feature-set cytoband --no-keep-presmoothed --threads "${THREADS}"
    fi
    log "summarizing ${side}"
    ks python3 "${REPO}/workflow/scripts/karyoscope/karyoscope_summarize.py" sample \
        --sample "${side}" --annot-dir "${OUT}/${side}" --database "${db}" \
        --feature-sets cytoband --threads "${THREADS}" --output "${OUT}/${side}.composition.tsv"
done

log "comparing"
a_bed=$(ls "${OUT}"/authors/*."${AUTHOR_DB}".cytoband.smoothed.bed.gz)
o_bed=$(ls "${OUT}"/ours/*."${OUR_DB}".cytoband.smoothed.bed.gz)
n_a=$(zcat "${a_bed}" | grep -vc '^#' || true)
n_diff=$(comm -3 <(zcat "${a_bed}" | grep -v '^#' | LC_ALL=C sort) \
                 <(zcat "${o_bed}" | grep -v '^#' | LC_ALL=C sort) | wc -l)
echo "BED lines (authors): ${n_a}; lines only in one of the two: ${n_diff}"

ks python3 - "${OUT}/authors.composition.tsv" "${OUT}/ours.composition.tsv" <<'EOF'
import csv
import sys


def read(path):
    """Return {label: fraction} of a per-sample composition table."""
    with open(path, encoding="utf-8", newline="") as handle:
        return {r["label"]: float(r["fraction"]) for r in csv.DictReader(handle, delimiter="\t")}  # noqa: E501


authors, ours = read(sys.argv[1]), read(sys.argv[2])
labels = sorted(set(authors) | set(ours))
diffs = sorted(((abs(authors.get(lb, 0) - ours.get(lb, 0)), lb) for lb in labels), reverse=True)  # noqa: E501
moved = sum(d for d, _lb in diffs) / 2
print(f"labels: authors {len(authors)}, ours {len(ours)}, only one side: "
      f"{sorted(set(authors) ^ set(ours)) or 'none'}")
print(f"share of annotated bp with a different label (at least): {moved:.6%}")
print("largest differences (label, authors, ours):")
for diff, label in diffs[:15]:
    print(f"  {label:12s} {authors.get(label, 0):.6f} {ours.get(label, 0):.6f}")
EOF
