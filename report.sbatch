#!/bin/bash -l
#SBATCH --job-name=bench_report
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=0-02:00:00
#SBATCH --output=%x_%j.out
# Tables of the benchmark, printed, and an archive in the home folder: tables, times of the steps, versions, settings. No reads and no contigs.
#   sbatch report.sbatch RESULTS
set -euo pipefail
umask 002
RESULTS=$1
[[ $RESULTS =~ ^/bucket/([^/]+)/.+ ]] || { echo "Not a path in /bucket/UNIT/: $RESULTS" >&2; exit 1; }
UNIT=${BASH_REMATCH[1]}
mkdir -p "/flash/$UNIT/$(whoami)"
WORK=$(mktemp -d "/flash/$UNIT/$(whoami)/bench_report.XXXXXX")
# shellcheck disable=SC1091
source "$RESULTS/settings.sh"
command -v singularity > /dev/null || ml singularity
in_image() { singularity exec --bind /bucket,/flash "$IMAGE" "$@"; }
trap 'cd / && rm -rf "$WORK"' EXIT
NAME=determinism_benchmark_$SLURM_JOB_ID
OUT=$WORK/$NAME
mkdir -p "$OUT"
cp "$RESULTS/settings.sh" "$RESULTS/code/COMMIT" "$OUT/"
for folder in "$RESULTS"/runs/*/; do
  to=$OUT/runs/$(basename "$folder"); mkdir -p "$to"
  cp "$folder"/*.tsv "$folder"/*.steps.tsv.gz "$folder"/*.txt "$to/" 2> /dev/null || true
done
{
  in_image perl "$RESULTS/code/summary.pl" "$RESULTS/runs"
  patched=()
  for logs in "$RESULTS"/runs/genome_patched_*/*.logs.tar.gz; do
    [ -s "$logs" ] || continue
    folder=$WORK/logs_${#patched[@]}; mkdir "$folder"; tar xzf "$logs" -C "$folder"; patched+=("$folder")
  done
  if [ ${#patched[@]} -ge 2 ]; then
    echo; echo "Two runs of the patched version on the whole genome, with the same random seed: comparison of their logs"
    in_image perl "$RESULTS/code/compare_logs.pl" "${patched[0]}" "${patched[1]}"
  fi
} | tee "$OUT/summary.txt"
tar czf "$HOME/$NAME.tar.gz" -C "$WORK" "$NAME"
echo; echo "Archive: $HOME/$NAME.tar.gz, $(stat -c %s "$HOME/$NAME.tar.gz") bytes"
