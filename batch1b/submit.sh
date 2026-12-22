#!/bin/bash
# Batch 1b of the NOVOLoci diagnosis. Run on a Deigo login node, on one line:
#   V2=/path/to/AMA-15_v2 REPO=/path/to/assembly-repository-clone RAW=/path/to/assembly_raw.fasta MERGED=/path/to/merge-only-results bash /path/to/batch1b/submit.sh [NAME]
# V2: the folder that holds WP2/. REPO: the clone of the assembly repository that the jobs use
# (scripts/wp1/config.sh). RAW: the raw assembly of one NOVOLoci run. MERGED: the results directory
# of an earlier --merge-only run on RAW (one *.config and one assembly_final_*.fasta).
# NAME: results in $V2/diagnosis/NAME/ (default batch1b; letters, digits, . _ -), which must not
# exist yet. Optional: BARS="BAR:IDENTITY ..." (default in merge_bars.sbatch), MAX_SECONDS,
# KEEP_FASTA=yes.
# Here, on the login node (seconds): checks that every input is there, and that the script of the
# NOVOLoci fork and the three patches give the script that was tested (SHA-256). Then one Slurm
# job, merge_bars.sbatch. Nothing existing is changed or deleted.
set -euo pipefail
umask 002
: "${V2:?Set V2 to the AMA-15_v2 folder (usage at the top of this script)}"
: "${REPO:?Set REPO to the clone of the assembly repository}"
: "${RAW:?Set RAW to the raw assembly to merge}"
: "${MERGED:?Set MERGED to the results directory of an earlier merge-only run on RAW}"
NAME=${1:-batch1b}
HERE=$(cd "$(dirname "$0")" && pwd)
PATCHES="prepass_reverse_containment windowed_join_cut merge_bars_from_environment"
if [[ ! $NAME =~ ^[A-Za-z0-9._-]+$ ]]; then echo "NAME $NAME: letters, digits, . _ - only" >&2; exit 1; fi
if [ -n "${BARS:-}" ] && [[ ! $BARS =~ ^[0-9]+(\.[0-9]+)?:[0-9]+(\.[0-9]+)?(\ [0-9]+(\.[0-9]+)?:[0-9]+(\.[0-9]+)?)*$ ]]; then
  echo "BARS $BARS: BAR:IDENTITY pairs separated by one space, for example \"0.006:99.9 0.03:99.9\"" >&2
  exit 1
fi
if [ ! -d "$V2/WP2" ]; then echo "Missing directory: $V2/WP2" >&2; exit 1; fi
if [ ! -d "$MERGED" ]; then echo "Missing directory: $MERGED" >&2; exit 1; fi
for f in "$REPO/scripts/wp1/config.sh" "$HERE/merge_bars.sbatch" "$HERE/join_report.sh" "$HERE/join_report.py" \
         "$HERE/../batch1/fasta_table.py" "$HERE/patches/SHA256SUMS" "$RAW"; do
  if [ ! -s "$f" ]; then echo "Missing or empty: $f" >&2; exit 1; fi
done
for p in $PATCHES; do
  if [ ! -s "$HERE/patches/$p.patch" ]; then echo "Missing or empty: $HERE/patches/$p.patch" >&2; exit 1; fi
done
V2=$(readlink -f "$V2")
REPO=$(readlink -f "$REPO")
RAW=$(readlink -f "$RAW")
MERGED=$(readlink -f "$MERGED")
templates=("$MERGED"/*.config)
if [ "${#templates[@]}" -ne 1 ] || [ ! -s "${templates[0]}" ]; then
  echo "Expected one configuration file (*.config) in $MERGED, found: ${templates[*]}" >&2
  exit 1
fi
earlier=("$MERGED"/assembly_final_*.fasta)
if [ "${#earlier[@]}" -ne 1 ] || [ ! -s "${earlier[0]}" ]; then
  echo "Expected one assembly_final_*.fasta in $MERGED, found: ${earlier[*]}" >&2
  exit 1
fi
# shellcheck source=/dev/null
source "$REPO/scripts/wp1/config.sh"  # CLUSTER, NOVOLOCI_SIF, NOVOLOCI_FORK, NOVOLOCI_MERGE_ONLY_COMMIT, check_images
if [ "$CLUSTER" != deigo ]; then echo "Submit from a Deigo login node." >&2; exit 1; fi
if [ ! -s "$NOVOLOCI_SIF" ]; then echo "Missing or empty: $NOVOLOCI_SIF (NOVOLOCI_SIF of config.sh)" >&2; exit 1; fi
check_images minimap2
if ! git -C "$NOVOLOCI_FORK" cat-file -e "$NOVOLOCI_MERGE_ONLY_COMMIT:NOVOLoci1.0.pl" 2> /dev/null; then
  echo "No commit $NOVOLOCI_MERGE_ONLY_COMMIT in $NOVOLOCI_FORK (NOVOLOCI_FORK of config.sh):" \
       "clone https://github.com/charles-plessy/NOVOLoci there, or fetch." >&2
  exit 1
fi
OUT=$V2/diagnosis/$NAME
if [ -e "$OUT" ] || [ -e "$OUT.tar.gz" ]; then
  echo "$OUT or $OUT.tar.gz exists: move it, or give another NAME." >&2
  exit 1
fi

# The script that the job will run: same steps as in merge_bars.sbatch, on a 1.5-MB file.
sum_of() { sha256sum < "$1" | cut -d' ' -f1; }
expected() { awk -v what="$1" '$2 == what { print $1 }' "$HERE/patches/SHA256SUMS"; }
tmp=$(mktemp -d "${TMPDIR:-/tmp}/AMA15_DIAG_$NAME.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp/script"
git -C "$NOVOLOCI_FORK" show "$NOVOLOCI_MERGE_ONLY_COMMIT:NOVOLoci1.0.pl" > "$tmp/script/NOVOLoci1.0.pl"
base_sum=$(sum_of "$tmp/script/NOVOLoci1.0.pl")
if [ "$base_sum" != "$(expected base)" ]; then
  echo "NOVOLoci1.0.pl of commit $NOVOLOCI_MERGE_ONLY_COMMIT has SHA-256 $base_sum; the patches were" \
       "made for $(expected base) (commit 2ea2ebb of the fork, branch merge-only)." >&2
  exit 1
fi
ceiling=$(cd "$tmp" && pwd -P)
for p in $PATCHES; do
  # GIT_CEILING_DIRECTORIES: apply to the file here, whatever repository the directory is in
  if ! (cd "$tmp/script" && GIT_CEILING_DIRECTORIES=$ceiling git apply --whitespace=nowarn "$HERE/patches/$p.patch"); then
    echo "The patch $p does not apply to the script of commit $NOVOLOCI_MERGE_ONLY_COMMIT." >&2
    exit 1
  fi
done
patched_sum=$(sum_of "$tmp/script/NOVOLoci1.0.pl")
if [ "$patched_sum" != "$(expected patched)" ]; then
  echo "The patched script has SHA-256 $patched_sum, not $(expected patched) as tested." >&2
  exit 1
fi
echo "Script of the fork with the three patches: SHA-256 as tested ($patched_sum)."

export V2 REPO RAW MERGED NAME HERE
if [ -n "${BARS:-}" ]; then export BARS; fi
if [ -n "${MAX_SECONDS:-}" ]; then export MAX_SECONDS; fi
if [ -n "${KEEP_FASTA:-}" ]; then export KEEP_FASTA; fi
cd "$HOME"
id=$(sbatch --parsable --job-name="AMA15_DIAG_$NAME" "$HERE/merge_bars.sbatch")
echo "Submitted from $HOME: AMA15_DIAG_$NAME ${id%%;*}. Log: $HOME/AMA15_DIAG_${NAME}_${id%%;*}.out"
echo "When the job has ended, the file to upload is: $OUT.tar.gz"
