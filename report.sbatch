#!/bin/bash -l
#SBATCH --job-name=report
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=0-02:00:00
#SBATCH --output=%x_%j.out
# Collects what tells how the index and the runs went, in one small archive in the home directory; runs that go on are only read. From a login node:
#   cd ~ && sbatch RESULTS/code_<commit>/report.sbatch RESULTS [OTHER_RUN_FOLDER...]
# OTHER_RUN_FOLDER: the folder with the logs of another NOVOLoci run (log_extended_*), to compare the times of its steps.
# The archive has the settings, versions, checks, summaries, memory, lists of files, lengths of the contigs, times of the steps and extracts of
# the logs. It holds no sequence: no reads, no contigs.
set -euo pipefail
umask 002
RESULTS=${1%/}
shift
CODE=$(find "$RESULTS" -maxdepth 1 -name 'code_*' -printf '%T@ %p\n' | sort -n | tail -n 1 | cut -d' ' -f2-)  # the newest copy of these scripts
# shellcheck source=functions.sh
source "$CODE/functions.sh"
load_settings "$RESULTS"
load_singularity
WORK=$SCRATCH_DIR/report.$SLURM_JOB_ID
NAME=${SAMPLE}_report_$SLURM_JOB_ID
OUT=$WORK/$NAME
rm -rf "$WORK"
mkdir -p "$OUT"
trap 'cd / && rm -rf "$WORK"' EXIT
without_sequences() { grep -a -v -E '[ACGTN]{60}' || true; }
lengths() { awk 'BEGIN { print "contig\tbases" } /^>/ { if (name != "") print name "\t" n; name = substr($1, 2); n = 0; next } { n += length($0) } END { if (name != "") print name "\t" n }' "$1"; }

cp "$RESULTS/settings.sh" "$OUT/"
ls -ld "$RESULTS"/* > "$OUT/results.txt"
for folder in "$RESULTS"/index_min* "$RESULTS"/nanoplasty/job_* "$RESULTS"/novoloci/*/job_*; do
  if [ ! -d "$folder" ]; then continue; fi
  to=$OUT/${folder#"$RESULTS"/}
  mkdir -p "$to"
  ls -l "$folder" > "$to/files.txt"
  for f in "$folder"/*.txt "$folder"/*.config "$folder"/*.out "$folder"/*.err "$folder"/*.tsv "$folder"/SHA256SUMS "$folder"/BLAST_DB_NP/statistics.txt; do
    if [ -f "$f" ] && [[ $f != *Assembled_read_ids_* ]]; then head -c 20000000 "$f" | without_sequences | gzip > "$to/$(basename "$f").gz"; fi
  done
  for f in "$folder"/*.fasta; do if [ -s "$f" ] && [[ $f != */seed.fasta ]]; then lengths "$f" > "$to/$(basename "$f").lengths.tsv"; fi; done
done

runs() {  # the NOVOLoci runs of these settings on /flash, then the other folders: name, folder of the logs
  for folder in "$SCRATCH_DIR"/novoloci_*; do if [ -d "$folder/run" ]; then echo "$(basename "$folder") $folder/run"; fi; done
  n=0
  for folder in "$@"; do n=$((n + 1)); echo "other_$n $folder"; done
}
report_run() {  # report_run NAME FOLDER: an error, such as a file that the run deletes meanwhile, does not stop it
  local name=$1 folder=$2 to=$OUT/running_$1 f last
  mkdir -p "$to"
  echo "$folder" > "$to/folder.txt"
  if [ ! -d "$folder" ]; then echo "no such folder" | tee -a "$to/folder.txt"; return; fi
  cat "$folder/../state" "$folder/../identity" >> "$to/folder.txt" 2> /dev/null || true
  ls -l --time-style=full-iso "$folder" > "$to/files.txt"
  log "Times of the steps in $folder"
  in_image perl "$CODE/steps.pl" "$folder" > "$to/steps.tsv" < /dev/null
  tail -n 1 "$to/steps.tsv"
  for f in "$folder"/assembly_raw_*.fasta "$folder"/assembly_final_*.fasta; do if [ -s "$f" ]; then lengths "$f" > "$to/$(basename "$f").lengths.tsv"; fi; done
  last=$(find "$folder" -maxdepth 1 -name 'log_extended_*' -printf '%T@ %p\n' | sort -n | tail -n 1 | cut -d' ' -f2-)
  if [ -n "$last" ]; then tail -c 20000000 "$last" | grep -a -E ' [A-Z][A-Za-z0-9_]*$' | without_sequences | tail -n 200000 | gzip > "$to/last_extended_log.txt.gz"; fi
  for f in "$folder"/log_*.txt; do
    if [ -f "$f" ] && [[ $f != */log_extended_* ]]; then { head -n 300 "$f"; echo "[...]"; tail -n 3000 "$f"; } | without_sequences | gzip > "$to/$(basename "$f").gz"; fi
  done
  for f in "$folder"/../job_*/memory.txt "$folder"/../job_*/versions.txt; do if [ -f "$f" ]; then cp "$f" "$to/$(basename "$(dirname "$f")")_$(basename "$f")"; fi; done
}
runs "$@" | while read -r name folder; do report_run "$name" "$folder" < /dev/null || true; done

tar czf "$HOME/$NAME.tar.gz" -C "$WORK" "$NAME"
log "Archive: $HOME/$NAME.tar.gz, $(stat -c %s "$HOME/$NAME.tar.gz") bytes"
