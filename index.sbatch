#!/bin/bash -l
#SBATCH --job-name=index
#SBATCH --partition=compute
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=0-04:00:00
#SBATCH --output=%x_%j.out
# Makes the index of the reads of MIN_LEN bases or more: one BLAST database, made by the patched NOVOLoci with --db-only on /flash, checked,
# then copied to Bucket. Submitted by submit.sh with two arguments, the folder of the code and the folder of the results.
#
# Checks (check_index.pl): the read file is complete; NOVOLoci counted as many reads and bases as it holds; each read of MIN_LEN bases or more,
# as blastdbcmd gives it and as the two programs read it from the database, is the read of the file; the ranges of reads that the programs
# search at the same time cover all reads once; how many read names occur twice.
#
# Output: RESULTS/index_min<MIN_LEN>/, with BLAST_DB_NP/, SHA256SUMS and the records of the job. The folder gets this name when the checksums
# of the copy on Bucket are right: an index with this name is complete. If it exists already, the job only compares its checksums.
set -euo pipefail
umask 002
CODE=$1
# shellcheck source=functions.sh
source "$CODE/functions.sh"
load_settings "$2"
load_singularity
check_image
if [ -e "$INDEX" ]; then
  if index_ok "$INDEX"; then log "$INDEX is complete: nothing to make."; exit 0; fi
  echo "$INDEX exists, but its files are not as they were made. Look at it, then rename or delete it." >&2
  exit 1
fi

WORK=$SCRATCH_DIR/index.$SLURM_JOB_ID
OUT=$WORK/$(basename "$INDEX")  # becomes the folder on Bucket
rm -rf "$WORK"                  # left by an earlier start of this job, when Slurm starts it again on another node
mkdir -p "$WORK/build/TMP" "$WORK/tmp" "$OUT"
export TMPDIR=$WORK/tmp
finish() {
  local status=$?
  trap - EXIT
  if [ "$status" -ne 0 ]; then
    echo "The job stops with status $status." >&2
    tail -n 5 "$OUT/novoloci.err" >&2 2> /dev/null || true
    rm -rf "$OUT/BLAST_DB_NP"
    if to_bucket "$INDEX.failed_$SLURM_JOB_ID" "$OUT"/*; then echo "Records in $INDEX.failed_$SLURM_JOB_ID"; fi
  fi
  cd / && rm -rf "$WORK"
  exit "$status"
}
trap finish EXIT

# The index takes about 0.27 byte per base, and a compressed FASTQ file about one: its size is more than enough.
reads_bytes=$(stat -L -c %s "$READS")
free_bytes=$(df --output=avail -B1 "$WORK" | tail -n 1)
if [ "$free_bytes" -lt "$reads_bytes" ]; then echo "$free_bytes bytes free in $SCRATCH_DIR, $reads_bytes wanted." >&2; exit 1; fi
versions "$CODE/NOVOLoci1.0.pl" | tee "$OUT/versions.txt"
echo "reads: $READS, $reads_bytes bytes, $(date -r "$READS" '+%F %T')" | tee -a "$OUT/versions.txt"
novoloci_config "${SAMPLE}_index" "$WORK/build" "$READS" "" > "$OUT/novoloci.config"

sha256 "$READS" > "$WORK/reads_sha256" &
sha_pid=$!
log "NOVOLoci --db-only, reads of $MIN_LEN bases or more"
start=$SECONDS
status=0
in_image perl "$CODE/NOVOLoci1.0.pl" -c "$OUT/novoloci.config" --db-only > "$OUT/novoloci.out" 2> "$OUT/novoloci.err" < /dev/null || status=$?
build_seconds=$((SECONDS - start))
if [ "$status" -ne 0 ] || ! grep -q '^Database only' "$OUT/novoloci.out"; then echo "NOVOLoci ended with status $status, without an index." >&2; exit 1; fi
job_memory > "$OUT/memory_index.txt"
mv "$WORK/build/BLAST_DB_NP" "$OUT/"
bytes=$(find "$OUT/BLAST_DB_NP" -type f -printf '%s\n' | awk '{ s += $1 } END { printf "%.0f", s }')
files=$(find "$OUT/BLAST_DB_NP" -type f | wc -l)
log "Index made in $build_seconds s: $files files, $bytes bytes"

log "Comparing the index with the reads"
start=$SECONDS
in_image perl "$CODE/check_index.pl" "$CODE/NOVOLoci1.0.pl" "$OUT/BLAST_DB_NP" "$READS" "$MIN_LEN" "$((CORES - 1))" "$WORK/tmp" "$((SLURM_CPUS_PER_TASK - 1))" | tee "$OUT/check.txt"
check_seconds=$((SECONDS - start))
job_memory > "$OUT/memory_check.txt"
in_image perl -c "$CODE/nanoplasty/NANOPlasty0.7.pl" 2>&1 | tail -n 1
wait "$sha_pid"
{
  echo "reads SHA-256: $(cat "$WORK/reads_sha256")"
  echo "index: $files files, $bytes bytes, made in $build_seconds s, compared with the reads in $check_seconds s"
} | tee -a "$OUT/versions.txt"
(cd "$OUT" && find BLAST_DB_NP -type f | LC_ALL=C sort | xargs -d '\n' sha256sum > SHA256SUMS)

log "Copying to $INDEX"
start=$SECONDS
ssh deigo rm -rf "$INDEX.partial"  # left by an earlier job that was stopped while it copied
to_bucket "$INDEX.partial" "$OUT"/*
for attempt in 1 2 3 4 5; do  # the copy may be visible on this node a little later
  if index_ok "$INDEX.partial"; then break; fi
  if [ "$attempt" = 5 ]; then echo "The checksums of the copy in $INDEX.partial are wrong." >&2; exit 1; fi
  sleep "${WAIT_FOR_BUCKET:-30}"
done
ssh deigo mv "$INDEX.partial" "$INDEX"
log "Index complete, copied and compared in $((SECONDS - start)) s: $INDEX"
