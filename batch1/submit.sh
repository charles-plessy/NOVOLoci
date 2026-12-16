#!/bin/bash
# Batch 1 of the NOVOLoci diagnosis. Run on a Deigo login node, on one line:
#   V2=/path/to/AMA-15_v2 REPO=/path/to/assembly-repository-clone JOBS=ID,ID,... bash /path/to/batch1/submit.sh [NAME]
# V2: the folder that holds WP2/ and WP3/. REPO: the clone of the assembly repository that the
# jobs use (scripts/wp1/config.sh). JOBS: the Slurm job IDs of the NOVOLoci runs, for sacct.
# NAME: results in $V2/diagnosis/NAME/ (default batch1; letters, digits, . _ -), which must not
# exist yet.
# Here, on the login node (seconds): listings (ls -l of named directories, at most three levels
# below WP2 and two below WP3; no find, du or ls -R), sacct of JOBS in one call, copies of the job logs
# AMA15_WP2_*.out and AMA15_WP3_*.out of the home directory. Then one Slurm job, collect.sbatch,
# for everything that reads large files. Nothing existing is changed or deleted.
set -euo pipefail
umask 002
: "${V2:?Set V2 to the AMA-15_v2 folder (usage at the top of this script)}"
: "${REPO:?Set REPO to the clone of the assembly repository}"
: "${JOBS:?Set JOBS to the Slurm job IDs of the NOVOLoci runs, separated by commas}"
NAME=${1:-batch1}
HERE=$(cd "$(dirname "$0")" && pwd)
if [[ ! $NAME =~ ^[A-Za-z0-9._-]+$ ]]; then echo "NAME $NAME: letters, digits, . _ - only" >&2; exit 1; fi
if [[ ! $JOBS =~ ^[0-9]+(,[0-9]+)*$ ]]; then echo "JOBS $JOBS: job IDs separated by commas" >&2; exit 1; fi
for d in "$V2/WP2" "$V2/WP3"; do
  if [ ! -d "$d" ]; then echo "Missing directory: $d" >&2; exit 1; fi
done
for f in "$REPO/scripts/wp1/config.sh" "$HERE/collect.sbatch" "$HERE/fasta_table.py" "$HERE/log_summary.py"; do
  if [ ! -s "$f" ]; then echo "Missing or empty: $f" >&2; exit 1; fi
done
# shellcheck source=/dev/null
source "$REPO/scripts/wp1/config.sh"  # CLUSTER
if [ "$CLUSTER" != deigo ]; then echo "Submit from a Deigo login node." >&2; exit 1; fi
V2=$(readlink -f "$V2")
REPO=$(readlink -f "$REPO")
OUT=$V2/diagnosis/$NAME
if [ -e "$OUT" ] || [ -e "$OUT.tar.gz" ]; then
  echo "$OUT or $OUT.tar.gz exists: move it, or give another NAME." >&2
  exit 1
fi
mkdir -p "$OUT/login/slurm_logs"

list() { # list DIR...: ls -l of each directory that exists, a line for each that does not
  local d
  for d in "$@"; do
    if [ -d "$d" ]; then
      echo "== ls -l $d"
      ls -l --time-style='+%F %T' "$d" || true
    else
      echo "== MISSING: $d"
    fi
  done
}
{
  date '+%F %T %z'
  list "$V2" "$V2/WP2" "$V2"/WP2/*/ "$V2"/WP2/merge_only/*/ "$V2"/WP2/raw_snapshots/*/run/
  list "$V2/WP3" "$V2"/WP3/*/ "$V2"/WP3/assemblies/*/ "$V2"/WP3/m2m_classes/*/ \
       "$V2"/WP3/read_test/*/ "$V2"/WP3/place_on_*/*/
} > "$OUT/login/listings.txt" 2>&1

sacct -D -P -j "$JOBS" \
  -o JobID,JobName,Partition,State,ExitCode,Submit,Start,End,Elapsed,Timelimit,AllocCPUS,ReqMem,MaxRSS,MaxVMSize,TotalCPU,NodeList \
  > "$OUT/login/sacct.txt" 2>&1 || echo "sacct failed: see $OUT/login/sacct.txt" >&2

{
  echo "== job logs in $HOME (copied when under 5 MB)"
  for f in "$HOME"/AMA15_WP2_*.out "$HOME"/AMA15_WP3_*.out; do
    if [ ! -f "$f" ]; then echo "none: $f"; continue; fi
    ls -l --time-style='+%F %T' "$f"
    if [ "$(stat -c %s "$f")" -le 5000000 ]; then cp -p "$f" "$OUT/login/slurm_logs/"; fi
  done
} > "$OUT/login/slurm_logs.txt" 2>&1

export V2 REPO NAME HERE
cd "$HOME"
id=$(sbatch --parsable --job-name="AMA15_DIAG_$NAME" "$HERE/collect.sbatch")
echo "Listings and Slurm records: $OUT/login/"
echo "Submitted from $HOME: AMA15_DIAG_$NAME ${id%%;*}. Log: $HOME/AMA15_DIAG_${NAME}_${id%%;*}.out"
echo "When the job has ended, the file to upload is: $OUT.tar.gz"
