#!/bin/bash -l
#SBATCH --job-name=novoloci
#SBATCH --partition=compute
#SBATCH --cpus-per-task=40
#SBATCH --mem=160G
#SBATCH --time=4-00:00:00
#SBATCH --signal=B:USR1@10800
#SBATCH --output=%x_%j.out
# One part of a NOVOLoci run (whole-genome mode) on the index made by index.sbatch, which is only read. Submitted by submit.sh with the folder of
# the code, the folder of the results and the name of the run (may be empty). The run is the folder SCRATCH_DIR/novoloci_min<MIN_LEN>[_<NAME>]/, which
# stays on /flash between the parts; a part continues what the earlier ones left there.
#
# Continuing: NOVOLoci starts from checkpoint_<project>.txt, which it writes at each new seed: the finished contigs and their reads are kept; the
# contig in progress at the stop is assembled again.
# Stopping: 3 h before the time limit, Slurm sends USR1 to this script, which sends USR2 to NOVOLoci (no new seed; the merging step starts after the
# seed in progress); 90 min later a second USR2 (the seed in progress is dropped); 60 min later TERM.
# State of the run, in the file "state": "complete" (NOVOLoci ended by itself), "stopped" (ended after USR2, with its merging step) or "interrupted"
# (anything else: TERM, killed, error). A part does nothing if the run is complete.
#
# The log of the job gets a line on the progress after 10 minutes, then every hour, and a warning when nothing was written for 3 hours.
# Output of each part, in RESULTS/novoloci/min<MIN_LEN>[_<NAME>]/job_<ID>/: contigs (raw, merged and final), list of the assembled reads, logs,
# versions, summary, memory every 10 min, then one archive per kind of per-seed file.
set -euo pipefail
umask 002
CODE=$1
# shellcheck source=functions.sh
source "$CODE/functions.sh"
load_settings "$2"
NAME=${3:-}
LABEL=min$MIN_LEN${NAME:+_$NAME}
PROJECT=${SAMPLE}_$LABEL
BASE=$SCRATCH_DIR/novoloci_$LABEL
RUN_DIR=$BASE/run
SCRIPT=$BASE/NOVOLoci1.0.pl
CONFIG=$BASE/$PROJECT.config
raw=$RUN_DIR/assembly_raw_$PROJECT.fasta
ids=$RUN_DIR/Assembled_read_ids_$PROJECT.txt
final=$RUN_DIR/assembly_final_$PROJECT.fasta

if [ "$(cat "$BASE/state" 2> /dev/null)" = complete ]; then
  log "The run in $BASE is complete: nothing to do."
  exit 0
fi
load_singularity
check_image
use_index

# First part: script, configuration, and what identifies the run. Later parts: the same, or nothing.
identity="NOVOLoci script SHA-256 $(sha256 "$CODE/NOVOLoci1.0.pl"); index, SHA-256 of its list of checksums $(sha256 "$INDEX/SHA256SUMS"); genome size $GENOME_SIZE, ploidy $PLOIDY, R10 $R10"
if [ ! -e "$BASE/identity" ]; then
  mkdir -p "$RUN_DIR"
  cp "$CODE/NOVOLoci1.0.pl" "$SCRIPT"
  echo "$identity" > "$BASE/identity"
elif [ "$(cat "$BASE/identity")" != "$identity" ]; then
  printf 'The run in %s was started with\n  %s\nnot with\n  %s\n' "$BASE" "$(cat "$BASE/identity")" "$identity" >&2
  exit 1
fi
novoloci_config "$PROJECT" "$RUN_DIR" "" "$USED_INDEX/" > "$CONFIG"
# Perl's order of keys, on which the order of the reads can depend, is fixed, so that a run can be repeated: 0, or a number made from the name of the run
hash_seed=0
if [ -n "$NAME" ]; then hash_seed=$(($(cksum <<< "$NAME" | cut -d' ' -f1) % 1000000 + 1)); fi
# What an earlier part left: everything goes if it stopped before its first checkpoint, written when it looks for its first seed; else the files of
# single steps, and its merged and final contigs, which are on Bucket.
if [ ! -s "$RUN_DIR/checkpoint_$PROJECT.txt" ]; then rm -rf "$RUN_DIR"; fi
rm -rf "$RUN_DIR/TMP" "$RUN_DIR/Seed_results" "$RUN_DIR/Merged_contigs_tmp.fasta" "$final"
mkdir -p "$RUN_DIR/TMP"

OUT=$BASE/job_$SLURM_JOB_ID
mkdir -p "$OUT"
{
  versions "$SCRIPT"
  echo "$identity"
  echo "PERL_HASH_SEED=$hash_seed; $CORES threads; index read from $USED_INDEX"
  echo "at start: state $(cat "$BASE/state" 2> /dev/null || echo new); raw contigs: $(contigs "$raw")"
} | tee "$OUT/versions.txt"

stage=""
main_pid() { pgrep -o -f "^perl $SCRIPT -c" || echo "$pid"; }
stop_novoloci() {
  stage=usr2
  log "Three hours left: USR2 to NOVOLoci (no new seed; merging step after the seed in progress)"
  kill -USR2 "$(main_pid)" 2> /dev/null || true
  (
    sleep "${SECOND_USR2_AFTER:-5400}"  # seconds; shorter only in tests
    if kill -0 "$pid" 2> /dev/null; then
      log "Still running: second USR2 (the seed in progress is dropped)"
      kill -USR2 "$(main_pid)" 2> /dev/null || true
    fi
    sleep "${TERM_AFTER:-3600}"
    if kill -0 "$pid" 2> /dev/null; then log "Still running: TERM"; kill -TERM "$pid" 2> /dev/null || true; fi
  ) &
}
trap stop_novoloci USR1
# On TERM, NOVOLoci's MCE library sends INT to its whole process group, which includes this script: ignore it.
trap ':' INT

progress() {  # one line: finished contigs, contig in progress, times of its last 100 steps, age of the newest file that shows progress
  local newest tmp steps now bases=0 times="" age=-1
  now=$(date +%s)
  last_of() { find "$RUN_DIR" -maxdepth 1 -name "$1" -printf '%T@ %p\n' 2> /dev/null | sort -n | tail -n 1 | cut -d' ' -f2-; }
  tmp=$(last_of 'contigs_tmp_*')
  steps=$(last_of 'log_extended_*')
  newest=$(find "$RUN_DIR" -maxdepth 1 \( -name 'contigs_tmp_*' -o -name 'Assembled_read_ids_*' -o -name 'assembly_raw_*' \) -printf '%T@\n' 2> /dev/null | sort -n | tail -n 1)
  if [ -n "$newest" ]; then age=$(((now - ${newest%.*}) / 60)); fi
  if [ -n "$tmp" ]; then bases=$(awk '!/^>/ { n += length($0) } END { print n + 0 }' "$tmp"); fi
  if [ -n "$steps" ]; then
    times=$(tail -c 20000000 "$steps" | grep -a -E ' (TIME1|TIME_ITERATION)$' | tail -n 200 |
      awk '$2 == "TIME1" { s += $1; n++ } $2 == "TIME_ITERATION" { t += $1; m++ } END { if (m && n) printf "; last %d steps: %.1f s each, of which %.2f s for the search in the index", m, t / m, s / n }' || true)
  fi
  log "Progress: finished: $(contigs "$raw"); in progress: $bases bases$times; newest file: $age min old"
  if [ "$age" -ge "${STUCK_AFTER:-180}" ]; then log "WARNING: nothing was written for $age min: a loop? See \"Is the run progressing?\" in README.md"; fi
}
watch_run() {
  local n=0
  while sleep "${MEMORY_EVERY:-600}"; do
    n=$((n + 1))
    { echo "== $(date '+%F %T')"; job_memory; } >> "$OUT/memory.txt"
    if [ $((n % 6)) -eq 1 ]; then progress || true; fi
  done
}

log "NOVOLoci, $PROJECT, in $RUN_DIR"
# Not in_image, a function: the number in $pid must be that of Singularity, for the signals
singularity exec --bind /bucket,/flash "$IMAGE" env PERL_HASH_SEED="$hash_seed" PERL_PERTURB_KEYS=0 perl "$SCRIPT" -c "$CONFIG" >> "$OUT/novoloci.out" 2>> "$OUT/novoloci.err" < /dev/null &
pid=$!
watch_run &
watch_pid=$!
wait_for "$pid"
kill "$watch_pid" 2> /dev/null || true
wait "$watch_pid" 2> /dev/null || true
{ echo "== $(date '+%F %T'), end"; job_memory; } >> "$OUT/memory.txt"
if [ "$status" -eq 0 ] && [ -s "$final" ]; then
  if [ -z "$stage" ]; then state=complete; else state=stopped; fi
else
  state=interrupted
fi
echo "$state" > "$BASE/state"
log "NOVOLoci ended with status $status: run $state"

cd "$RUN_DIR"
{
  echo "$PROJECT, job $SLURM_JOB_ID: NOVOLoci status $status, run $state"
  grep '^Resumed from' "$OUT/novoloci.out" || true
  for f in "$raw" Merged_contigs_tmp.fasta "$final"; do echo "$(basename "$f"): $(contigs "$f")"; done
  if [ "$state" = interrupted ]; then echo "Last lines of novoloci.err:"; tail -n 5 "$OUT/novoloci.err"; fi
} | tee "$OUT/summary.txt"
for f in "$raw" Merged_contigs_tmp.fasta "$final" "log_$PROJECT.txt" "$CONFIG"; do
  if [ -e "$f" ]; then cp -p "$f" "$OUT/"; fi
done
if [ -e "$ids" ]; then gzip -c "$ids" > "$OUT/$(basename "$ids").gz"; fi
copied=yes
to_bucket "$RESULTS/novoloci/$LABEL" "$OUT" || copied=no
log "Archives of the per-seed files"
ARCHIVES=$BASE/archives/job_$SLURM_JOB_ID
mkdir -p "$ARCHIVES"
for kind in quality_scores contigs_tmp log_extended; do
  find . -maxdepth 1 -name "${kind}_*" -print0 | tar --null -T - -czf "$ARCHIVES/$kind.tar.gz"
done
cp -p "$HOME/${SLURM_JOB_NAME}_$SLURM_JOB_ID.out" "$ARCHIVES/" 2> /dev/null || true
to_bucket "$RESULTS/novoloci/$LABEL" "$ARCHIVES" || copied=no
if [ "$copied" = yes ]; then
  rm -rf "$OUT" "$BASE/archives"
  log "Outputs in $RESULTS/novoloci/$LABEL/job_$SLURM_JOB_ID/; the run folder stays in $BASE (state $state)."
else
  echo "A copy to $RESULTS/novoloci/$LABEL failed: the outputs are in $OUT and $BASE/archives." >&2
  exit 1
fi
