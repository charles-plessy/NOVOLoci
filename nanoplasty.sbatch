#!/bin/bash -l
#SBATCH --job-name=nanoplasty
#SBATCH --partition=compute
#SBATCH --cpus-per-task=40
#SBATCH --mem=160G
#SBATCH --time=0-12:00:00
#SBATCH --signal=B:USR1@900
#SBATCH --output=%x_%j.out
# NANOPlasty (type mito) on the index made by index.sbatch, which is only read. Submitted by submit.sh with two arguments, the folder of the code
# and the folder of the results.
#
# With a seed (SEED_FASTA), the reads of the index that match its whole sequence are counted first. If there are none, the job says so and ends:
# many Nanopore libraries hold no read of the mitochondrial genome. 15 minutes before the time limit, NANOPlasty is stopped and its files are kept.
#
# Output: RESULTS/nanoplasty/job_<ID>/, with the contigs, the logs, the seed, the table of the matching reads, versions and memory.
set -euo pipefail
umask 002
CODE=$1
# shellcheck source=functions.sh
source "$CODE/functions.sh"
load_settings "$2"
load_singularity
check_image
use_index

WORK=$SCRATCH_DIR/nanoplasty.$SLURM_JOB_ID
OUT=$WORK/job_$SLURM_JOB_ID
RUN=$WORK/run
rm -rf "$WORK"  # left by an earlier start of this job, when Slurm starts it again on another node
mkdir -p "$OUT" "$RUN" "$WORK/tmp"
export TMPDIR=$WORK/tmp
finish() {
  local status=$?
  trap - EXIT
  if [ "$status" -ne 0 ]; then echo "The job stops with status $status." >&2; fi
  if to_bucket "$RESULTS/nanoplasty" "$OUT"; then log "Results in $RESULTS/nanoplasty/job_$SLURM_JOB_ID"; fi
  cd / && rm -rf "$WORK"
  exit "$status"
}
trap finish EXIT
versions "$CODE/nanoplasty/NANOPlasty0.7.pl" | tee "$OUT/versions.txt"
echo "index: $USED_INDEX, SHA-256 of its list of checksums $(sha256 "$INDEX/SHA256SUMS")" | tee -a "$OUT/versions.txt"

seed=""
if [ -n "$SEED_FASTA" ]; then
  seed=$OUT/seed.fasta
  awk '!/^>/ { gsub(/[^A-Za-z]/, ""); print toupper($0) }' "$SEED_FASTA" | tr -d '\n' > "$WORK/whole.txt"
  length=$(stat -c %s "$WORK/whole.txt")
  from=${SEED_RANGE%-*}; to=${SEED_RANGE#*-}
  if [ "${from:=1}" -gt "${to:=$length}" ] || [ "$to" -gt "$length" ]; then echo "SEED_RANGE=$SEED_RANGE does not fit a sequence of $length bases." >&2; exit 1; fi
  { echo ">whole"; cat "$WORK/whole.txt"; echo; } > "$WORK/whole.fasta"
  { echo ">seed"; cut -c "$from-$to" "$WORK/whole.txt"; } > "$seed"
  log "Seed: bases $from to $to of the $length of $SEED_FASTA"

  # Reads that match the whole sequence: identity of 80 % or more over 500 bases, or over half of a sequence shorter than 1,000 bases. The
  # length leaves out nuclear reads, which match runs of A or T.
  shortest=$((length < 1000 ? length / 2 : 500))
  in_image blastn -task blastn -query "$WORK/whole.fasta" -db "$USED_INDEX/BLAST_DB_NP/1a/1a" -evalue 1e-20 -max_target_seqs 1000000 -num_threads "$CORES" \
    -outfmt "6 sseqid slen length pident qstart qend" 2> "$OUT/matching_reads.err" |
    in_image perl "$CODE/matching_reads.pl" "$length" "$shortest" 80 > "$OUT/matching_reads.tsv" 2> "$OUT/summary.txt"
  cat "$OUT/summary.txt"
  if [ "$(wc -l < "$OUT/matching_reads.tsv")" -eq 1 ]; then
    echo "No read matches: NANOPlasty is not started." | tee -a "$OUT/summary.txt"
    exit 0
  fi
fi

PROJECT=$SAMPLE
nanoplasty_config "$PROJECT" "$RUN" "$seed" "$USED_INDEX/" > "$OUT/nanoplasty.config"
# On TERM, NANOPlasty's MCE library sends INT to its whole process group, which includes this script: ignore it.
trap ':' INT
stopped=no
stop_nanoplasty() {
  stopped=yes
  log "Fifteen minutes left: NANOPlasty is stopped"
  kill -TERM "$pid" 2> /dev/null || true
}
trap stop_nanoplasty USR1
log "NANOPlasty, $CORES threads, Use full dataset = $FULL_DATASET"
start=$SECONDS
cd "$RUN"
# Not in_image, a function: the number in $pid must be that of Singularity, for the signal. The order of Perl's keys is fixed, but the read from which
# NANOPlasty starts can still change from one run to the next
singularity exec --bind /bucket,/flash "$IMAGE" env PERL_HASH_SEED=0 PERL_PERTURB_KEYS=0 perl "$CODE/nanoplasty/NANOPlasty0.7.pl" -c "$OUT/nanoplasty.config" > "$OUT/nanoplasty.out" 2> "$OUT/nanoplasty.err" < /dev/null &
pid=$!
(while sleep "${MEMORY_EVERY:-600}"; do echo "== $(date '+%F %T')"; job_memory; done > "$OUT/memory.txt" 2>&1) &
memory_pid=$!
wait_for "$pid"
kill "$memory_pid" 2> /dev/null || true
wait "$memory_pid" 2> /dev/null || true
{ echo "== $(date '+%F %T'), end"; job_memory; } >> "$OUT/memory.txt"

find . -maxdepth 1 -type f \( -name 'assembly_*' -o -name 'log_*' -o -name 'summary_*' \) -exec cp -p -t "$OUT" {} +
for folder in logs contigs_tmp; do if [ -d "$folder" ]; then tar czf "$OUT/$folder.tar.gz" "$folder"; fi; done
{
  echo "NANOPlasty ended with status $status after $((SECONDS - start)) s$([ "$stopped" = yes ] && echo ", stopped before the time limit")"
  for f in assembly_*.fasta; do if [ -e "$f" ]; then echo "$f: $(contigs "$f"), written $(date -r "$f" '+%F %T')"; fi; done
  cat summary_contigs_*.tsv 2> /dev/null || true
  if [ "$status" -ne 0 ]; then echo "Last lines of nanoplasty.err:"; tail -n 5 "$OUT/nanoplasty.err"; fi
} | tee -a "$OUT/summary.txt"
