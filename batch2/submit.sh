#!/bin/bash
# Batch 2 of the NOVOLoci diagnosis. Run on a Deigo login node, on one line:
#   V2=/path/to/AMA-15_v2 REPO=/path/to/assembly-repository-clone RELEASE=/path/to/released_diploid.fasta bash /path/to/batch2/submit.sh [NAME]
# V2: the folder that holds WP2/. REPO: the clone of the assembly repository that the jobs use
# (scripts/wp1/config.sh). RELEASE: the FASTA file of the released assembly, both haplotypes.
# NAME: results in $V2/diagnosis/NAME/ (default batch2; letters, digits, . _ -), which must not
# exist yet.
# Optional:
#   RELEASE_MD5=/path/to/file   a list of MD5 sums (md5sum format) with a line for the file name
#                               of RELEASE: the request is refused if the sum differs
#   ARTEFACTS=/path/to/table    places in raw contigs (columns id, run, contig, contig_position)
#   REGIONS=/path/to/table      regions of raw contigs (columns region, novoloci_run, raw_contig,
#                               raw_start, raw_end, places, type); for both, the whole lines of
#                               the per-seed logs are kept (batch2.sbatch)
#   PARTS="A B C" (which parts to run), MAX_SELF, MAX_CG, REGION_TOP, ARTEFACT_FLANK,
#   REGION_FLANK, LOG_JOBS, MAX_PLACE_SECONDS, MAX_SELF_SECONDS, MAX_LOG_SECONDS, BUDGET_SECONDS
#   (batch2.sbatch)
# Here, on the login node (seconds): checks that every input is there and reads as expected, and
# one MD5 sum of RELEASE if RELEASE_MD5 is given. Then one Slurm job, batch2.sbatch. Nothing
# existing is changed or deleted.
set -euo pipefail
umask 002
: "${V2:?Set V2 to the AMA-15_v2 folder (usage at the top of this script)}"
: "${REPO:?Set REPO to the clone of the assembly repository}"
: "${RELEASE:?Set RELEASE to the FASTA file of the released assembly}"
NAME=${1:-batch2}
HERE=$(cd "$(dirname "$0")" && pwd)
if [[ ! $NAME =~ ^[A-Za-z0-9._-]+$ ]]; then echo "NAME $NAME: letters, digits, . _ - only" >&2; exit 1; fi
if [ -n "${PARTS:-}" ] && [[ ! $PARTS =~ ^[ABC](\ [ABC])*$ ]]; then
  echo "PARTS $PARTS: letters among A, B and C, separated by one space" >&2
  exit 1
fi
for v in MAX_SELF MAX_CG REGION_TOP ARTEFACT_FLANK REGION_FLANK LOG_JOBS MAX_PLACE_SECONDS MAX_SELF_SECONDS MAX_LOG_SECONDS BUDGET_SECONDS; do
  if [ -n "${!v:-}" ] && [[ ! ${!v} =~ ^[0-9]+$ ]]; then echo "$v ${!v}: a whole number" >&2; exit 1; fi
done
if [ ! -d "$V2/WP2" ]; then echo "Missing directory: $V2/WP2" >&2; exit 1; fi
for f in "$REPO/scripts/wp1/config.sh" "$HERE/batch2.sbatch" "$HERE/paf_table.py" "$HERE/log_steps.py" \
         "$HERE/windows.py" "$HERE/../batch1/fasta_table.py" "$RELEASE"; do
  if [ ! -s "$f" ]; then echo "Missing or empty: $f" >&2; exit 1; fi
done
V2=$(readlink -f "$V2")
REPO=$(readlink -f "$REPO")
RELEASE=$(readlink -f "$RELEASE")
if [ "$(head -c 1 "$RELEASE")" != ">" ]; then
  echo "$RELEASE does not start with \">\": not a FASTA file (a Git LFS pointer, if it starts with \"version\"?)." >&2
  exit 1
fi
needs() { # needs FILE COLUMN...: the first line of FILE has these tab-separated columns
  local file=$1 column header
  shift
  header=$(head -n 1 "$file")
  header=$'\t'${header%$'\r'}$'\t'
  for column in "$@"; do
    case $header in
      *$'\t'"$column"$'\t'*) ;;
      *) echo "$file: no column $column in its first line" >&2; return 1 ;;
    esac
  done
}
if [ -n "${ARTEFACTS:-}" ]; then
  if [ ! -s "$ARTEFACTS" ]; then echo "Missing or empty: $ARTEFACTS" >&2; exit 1; fi
  ARTEFACTS=$(readlink -f "$ARTEFACTS")
  needs "$ARTEFACTS" id run contig contig_position
fi
if [ -n "${REGIONS:-}" ]; then
  if [ ! -s "$REGIONS" ]; then echo "Missing or empty: $REGIONS" >&2; exit 1; fi
  REGIONS=$(readlink -f "$REGIONS")
  needs "$REGIONS" region novoloci_run raw_contig raw_start raw_end places type
fi
snapshots=("$V2"/WP2/raw_snapshots/*/run/assembly_raw_*.fasta)
if [ ! -e "${snapshots[0]}" ]; then echo "No raw contig file in $V2/WP2/raw_snapshots/*/run/" >&2; exit 1; fi
# shellcheck source=/dev/null
source "$REPO/scripts/wp1/config.sh"  # CLUSTER, check_images
if [ "$CLUSTER" != deigo ]; then echo "Submit from a Deigo login node." >&2; exit 1; fi
check_images minimap2
OUT=$V2/diagnosis/$NAME
if [ -e "$OUT" ] || [ -e "$OUT.tar.gz" ]; then
  echo "$OUT or $OUT.tar.gz exists: move it, or give another NAME." >&2
  exit 1
fi
if [ -n "${RELEASE_MD5:-}" ]; then
  if [ ! -s "$RELEASE_MD5" ]; then echo "Missing or empty: $RELEASE_MD5" >&2; exit 1; fi
  expected=$(awk -v name="$(basename "$RELEASE")" '{ file = $2; sub(/^\*/, "", file); sub(/^.*\//, "", file) } file == name { print $1; exit }' "$RELEASE_MD5")
  if [ -z "$expected" ]; then echo "$RELEASE_MD5 has no line for $(basename "$RELEASE")" >&2; exit 1; fi
  found=$(md5sum < "$RELEASE" | cut -d' ' -f1)
  if [ "$found" != "$expected" ]; then
    echo "$RELEASE has the MD5 sum $found, not $expected as in $RELEASE_MD5." >&2
    exit 1
  fi
  echo "MD5 sum of $(basename "$RELEASE") as in $(basename "$RELEASE_MD5")."
fi
echo "${#snapshots[@]} raw contig files; release: $RELEASE"

export V2 REPO RELEASE NAME HERE
for v in ARTEFACTS REGIONS PARTS MAX_SELF MAX_CG REGION_TOP ARTEFACT_FLANK REGION_FLANK LOG_JOBS MAX_PLACE_SECONDS MAX_SELF_SECONDS MAX_LOG_SECONDS BUDGET_SECONDS; do
  if [ -n "${!v:-}" ]; then export "${v?}"; fi
done
cd "$HOME"
id=$(sbatch --parsable --job-name="AMA15_DIAG_$NAME" "$HERE/batch2.sbatch")
echo "Submitted from $HOME: AMA15_DIAG_$NAME ${id%%;*}. Log: $HOME/AMA15_DIAG_${NAME}_${id%%;*}.out"
echo "When the job has ended, the file to upload is: $OUT.tar.gz"
