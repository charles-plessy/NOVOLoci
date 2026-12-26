#!/bin/bash
# Test of submit.sh and of the jobs with the real programs, on the reads of simulate.py. Stand-ins replace Slurm, Singularity, ssh, scp and the
# modules. As on the compute nodes, the jobs see the folder that stands for Bucket read-only: this uses a private mount namespace and needs root,
# so run it on a virtual machine, not on the cluster. Needs a clone with the commit of the patched NOVOLoci (functions.sh), Perl with MCE, BLAST+,
# kalign and Python 3. KEEP=1 keeps the files.
#   bash test/test.sh [CIRCLE.fasta]       (the circular genome of the simulation, default: a random one)
# OLD_BASH=/path/to/bash runs submit.sh and the jobs with this bash (Deigo has 4.4).
# shellcheck disable=SC1090,SC1091,SC2016,SC2154,SC2163  # job files sourced; checks and stand-ins are quoted code
set -euo pipefail
JOBS=$(cd "$(dirname "$0")/.." && pwd)
CIRCLE=${1:+$(realpath "$1")}
T=$(mktemp -d /tmp/index_jobs_test.XXXXXX)
if [ -z "${KEEP:-}" ]; then trap 'rm -rf "$T"' EXIT; else echo "Files kept in $T"; fi
mkdir -p "$T"/{bin,home,queue,bucket/Unit,flash,direct,reads,mito}
export T HOME=$T/home REAL_PATH=$PATH PATH=$T/bin:$PATH TEST_PID=$$

cat > "$T/bin/singularity" <<'SH'
#!/bin/bash
[ "$1" = exec ] && shift
while [[ $1 == --* ]]; do shift 2; done
[ -s "$1" ] || { echo "stand-in: no image $1" >&2; exit 255; }
shift
PATH=$REAL_PATH exec "$@"
SH
# The login node: where Bucket can be written. As the real ssh, the words are joined and read again by a shell
cat > "$T/bin/ssh" <<'SH'
#!/bin/bash
[ "$1" = deigo ] || exit 255
shift
exec nsenter --target "$TEST_PID" --mount bash -c "$*"
SH
cat > "$T/bin/scp" <<'SH'
#!/bin/bash
[ "$1" = -rpq ] && shift
to=${*: -1}
[[ $to == deigo:* ]] || exit 1
if [ -e "$T/scp_damages" ]; then rm "$T/scp_damages"; nsenter --target "$TEST_PID" --mount cp -rp "${@:1:$#-1}" "${to#deigo:}"; find "${to#deigo:}" -name '*.nhr' | head -n 1 | xargs -I{} nsenter --target "$TEST_PID" --mount truncate -s -1 {}; exit; fi
exec nsenter --target "$TEST_PID" --mount cp -rp "${@:1:$#-1}" "${to#deigo:}"
SH
printf '#!/bin/bash\n' > "$T/bin/ml"
cat > "$T/bin/sbatch" <<'SH'
#!/bin/bash
id=$((1001 + $(ls "$T/queue" | wc -l)))
mkdir "$T/queue/$id"
options=()
while [[ $1 == --* ]]; do options+=("$1"); shift; done
cp "$1" "$T/queue/$id/slurm_script"
shift
{ export -p; printf 'options=(%s)\narguments=(%s)\n' "$(printf '%q ' "${options[@]}")" "$([ $# -gt 0 ] && printf '%q ' "$@")"; } > "$T/queue/$id/job"
echo "$id;cluster"
SH
chmod +x "$T"/bin/*
if [ -n "${OLD_BASH:-}" ]; then ln -s "$OLD_BASH" "$T/bin/bash"; bash --version | head -n 1; fi

start_job() {  # start_job ID [VARIABLE=VALUE...]: the job as Slurm starts it: a copy of its script, session leader, INT not ignored, log in the home directory, Bucket read-only. Sets $job_pid and $log
  local id=$1 name cores
  shift
  name=$(source "$T/queue/$id/job"; printf '%s\n' "${options[@]}" | sed -n 's/^--job-name=//p')
  cores=$(source "$T/queue/$id/job"; printf '%s\n' "${options[@]}" | sed -n 's/^--cpus-per-task=//p')
  log=$HOME/${name}_$id.out
  ( source "$T/queue/$id/job"
    export SLURM_JOB_ID=$id SLURM_JOB_NAME=$name SLURM_CPUS_PER_TASK=$cores "$@"
    cd "$HOME"
    exec perl -MPOSIX -e 'POSIX::setsid(); $SIG{INT} = "DEFAULT"; exec @ARGV' unshare --mount \
      bash -c 'mount --bind "$T/bucket" "$T/bucket" && mount -o remount,bind,ro "$T/bucket" && exec bash "$@"' _ "$T/queue/$id/slurm_script" "${arguments[@]}" > "$log" 2>&1 ) &
  job_pid=$!
}
end_job() { local s=0; wait "$job_pid" || s=$?; pkill -KILL -s "$job_pid" || true; status=$s; }  # Slurm kills what a job leaves
run_job() { start_job "$@"; end_job; cat "$log"; }
failures=0; checks=0
check() {  # check DESCRIPTION COMMAND...
  local what=$1; shift
  checks=$((checks + 1))
  if "$@" > /dev/null 2>&1; then echo "ok      $what"; else echo "FAILED  $what"; failures=$((failures + 1)); fi
}
records() { local n; n=$(grep -c '^>' "$1" 2> /dev/null); echo "${n:-0}"; }
queued() { ls "$T/queue" | wc -l; }
folder_sums() { (cd "$1" && find . -type f | LC_ALL=C sort | xargs sha256sum); }

# Two sets of reads: a genome alone, for NOVOLoci; a genome and a circle, for NANOPlasty. (NOVOLoci would go round the circle several times.)
python3 "$JOBS/test/simulate.py" "$T/reads" 25
python3 "$JOBS/test/simulate.py" "$T/mito" 10 "${CIRCLE:-random}"
reads=$T/reads/reads_r9.4.1@v3.6.fastq.gz
echo image > "$T/NOVOLoci1.0.sif"
R=$T/bucket/Unit/results
settings=(SAMPLE=TEST "READS=$reads" GENOME_SIZE=0.000035 "IMAGE=$T/NOVOLoci1.0.sif" CORES=4 "SCRATCH_DIR=$T/flash/Unit/TEST" "SEED_FASTA=$T/mito/seed.fasta" SEED_RANGE=2001-3200)
S=$T/flash/Unit/TEST
export MEMORY_EVERY=10 WAIT_FOR_BUCKET=0

echo "== Submission"
env "${settings[@]}" bash "$JOBS/submit.sh" "$R" index nanoplasty novoloci=4 | tee "$T/submit.txt"
C=$(find "$R" -maxdepth 1 -name 'code_*')
check "index, NANOPlasty and 4 parts, in the right order" [ "$(grep -o 'after: [a-z:0-9,]*' "$T/submit.txt" | tr '\n' ' ')" = \
  "after: singleton after: afterok:1001,singleton after: afterok:1001,singleton after: afterany:1003,singleton after: afterany:1004,singleton after: afterany:1005,singleton " ]
check "the code is kept beside the results" bash -c 'cd "$1" && sha256sum -c PROGRAMS.sha256' _ "$C"
check "another value of a setting is refused" bash -c '! env GENOME_SIZE=1 bash "$1/submit.sh" "$2" novoloci=1' _ "$JOBS" "$R"
check "an unknown step is refused" bash -c '! bash "$1/submit.sh" "$2" novoloci=0' _ "$JOBS" "$R"
check "a missing file of reads is refused" bash -c '! env "$@" READS="$T/none" bash "$0/submit.sh" "$T/bucket/Unit/other" index' "$JOBS" "${settings[@]}"
check "another image is refused" bash -c '! env "$@" IMAGE_SHA256=0123 bash "$0/submit.sh" "$T/bucket/Unit/other" index' "$JOBS" "${settings[@]}"
check "a seed of less than 500 bases is refused" bash -c '! env "$@" SEED_RANGE=1-350 bash "$0/submit.sh" "$T/bucket/Unit/other" index' "$JOBS" "${settings[@]}"
check "a range beyond the end of the seed is refused" bash -c '! env "$@" SEED_RANGE=2001-99999 bash "$0/submit.sh" "$T/bucket/Unit/other" index' "$JOBS" "${settings[@]}"
check "a run without an index is refused" bash -c '! bash "$1/submit.sh" "$2" novoloci=1' _ "$JOBS" "$R"
check "nothing was submitted or written then" eval '[ "$(queued)" = 6 ] && [ ! -e "$T/bucket/Unit/other" ]'

echo "== Index"
run_job 1001
I=$R/index_min1000
check "the job succeeds and the index is on Bucket" eval '[ "$status" = 0 ] && [ -s "$I/SHA256SUMS" ] && [ ! -e "$I.partial" ]'
check "every check of the index is ok" eval '[ "$(grep -c "^ok" "$I/check.txt")" = 10 ] && ! grep -q "^WRONG\|^LOOK" "$I/check.txt"'
check "nothing is left on /flash" [ -z "$(ls -A "$S")" ]
folder_sums "$I" > "$T/index.before"

echo "== NOVOLoci on this index without the jobs, for comparison"
direct() {  # direct FOLDER PROGRAM CONFIG_FUNCTION ARGUMENT...
  local folder=$1 program=$2; shift 2
  mkdir -p "$folder/TMP"
  (source "$C/functions.sh"; load_settings "$R"; "$@" > "$folder/config.txt")
  (cd "$folder" && trap ':' INT && PATH=$REAL_PATH PERL_HASH_SEED=0 PERL_PERTURB_KEYS=0 exec perl "$program" -c "$folder/config.txt" > out.txt 2> err.txt < /dev/null)
}
start=$SECONDS
direct "$T/direct/novoloci" "$C/NOVOLoci1.0.pl" novoloci_config D "$T/direct/novoloci" "" "$I/"
echo "NOVOLoci: $((SECONDS - start)) s, $(records "$T/direct/novoloci/assembly_raw_D.fasta") raw contigs"

echo "== NANOPlasty on the same index, which has no read of the circle"
run_job 1002
check "the job says so and ends well" eval '[ "$status" = 0 ] && grep -q "No read matches" "$R/nanoplasty/job_1002/summary.txt"'
check "nothing is left on /flash" [ -z "$(ls -A "$S")" ]

echo "== NOVOLoci, part 1: USR1 after the first contig; the second USR2 drops the seed in progress"
raw=$S/novoloci_min1000/run/assembly_raw_TEST_min1000.fasta
state_is() { [ "$(cat "$S/novoloci_min1000/state")" = "$1" ]; }
start_job 1003 SECOND_USR2_AFTER=3
while kill -0 "$job_pid" 2> /dev/null && [ "$(records "$raw")" -lt 1 ]; do sleep 0.5; done
sleep 5; kill -USR1 "$job_pid" || true; end_job; cat "$log"
check "the job succeeds, state stopped" eval '[ "$status" = 0 ] && state_is stopped'
check "the contigs are merged and copied" eval '[ "$(records "$R/novoloci/min1000/job_1003/assembly_final_TEST_min1000.fasta")" -ge 1 ]'

echo "== Part 2: NOVOLoci killed after 40 s"
start_job 1004; sleep 40
kill -KILL "$(pgrep -o -f "^perl $S/novoloci_min1000/NOVOLoci1.0.pl -c")" || true; end_job; cat "$log"
check "the job succeeds, state interrupted" eval '[ "$status" = 0 ] && state_is interrupted'
check "raw contigs copied, no final contigs" bash -c '[ -s "$1"/assembly_raw_TEST_min1000.fasta ] && [ ! -e "$1"/assembly_final_TEST_min1000.fasta ]' _ "$R/novoloci/min1000/job_1004"

echo "== Part 3: a contig cut while it was written; the run completes"
printf '>cut\nACGTACGT' >> "$raw"
run_job 1005
check "the job succeeds, state complete" eval '[ "$status" = 0 ] && state_is complete'
check "the cut contig is dropped" bash -c '! grep -q cut "$1"' _ "$raw"
F=$R/novoloci/min1000/job_1005
check "the raw contigs are those of the direct run" cmp <(sort "$raw") <(sort "$T/direct/novoloci/assembly_raw_D.fasta")
check "the final contigs too" cmp <(sort "$F/assembly_final_TEST_min1000.fasta") <(sort "$T/direct/novoloci/assembly_final_D.fasta")
PATH=$REAL_PATH blastn -query "$F/assembly_final_TEST_min1000.fasta" -subject "$T/reads/genome.fasta" -outfmt '6 qseqid sseqid pident length qlen slen' -max_hsps 1 | sort -k1,1 -k3,3gr | awk '!seen[$1]++' || true
check "progress lines, memory and archives" eval 'grep -q "Progress: finished: " "$log" && grep -q "^== " "$F/memory.txt" && [ -s "$F/contigs_tmp.tar.gz" ]'

echo "== Part 4: nothing to do"
run_job 1006
check "the job ends at once" grep -q 'is complete: nothing to do' "$log"

echo "== The index after these runs, and again"
check "no run changed the index" cmp "$T/index.before" <(folder_sums "$I")
bash "$JOBS/submit.sh" "$R" index > /dev/null
run_job 1007
check "an index that is there is not made again" eval '[ "$status" = 0 ] && grep -q "nothing to make" "$log"'

echo "== Report"
bash "$T/bin/sbatch" --job-name=report --cpus-per-task=2 "$C/report.sbatch" "$R" "$T/none" "$T/direct/novoloci" > /dev/null
run_job 1008
mkdir "$T/report" && tar xzf "$HOME/TEST_report_1008.tar.gz" -C "$T/report"
check "the archive has the times of the steps of both runs; a folder that is missing does no harm" eval '[ "$status" = 0 ] && [ "$(cat "$T"/report/*/running_*/steps.tsv | grep -c "^all")" = 2 ]'
check "and no sequence" bash -c '! { find "$T/report" -name "*.gz" -exec zcat {} +; find "$T/report" -type f ! -name "*.gz" -exec cat {} +; } | grep -q "[ACGT]\{60\}"'
cat "$T"/report/*/running_novoloci_min1000/steps.tsv

other() {  # other NAME STEPS SETTING=VALUE...: jobs with other settings; sets O, their results, and id, the first job
  O=$T/bucket/Unit/$1
  local steps=$2
  shift 2
  id=$(($(queued) + 1001))
  # shellcheck disable=SC2086
  env "${settings[@]}" "$@" bash "$JOBS/submit.sh" "$O" $steps > /dev/null
}
echo "== NANOPlasty with reads of the circle, and 40 threads as on the cluster"
other mito "index nanoplasty" "READS=$T/mito/reads_r9.4.1@v3.6.fastq.gz" CORES=40
M=$O; run_job "$id"; run_job "$((id + 1))"
N=$M/nanoplasty/job_$((id + 1))
check "the job succeeds" [ "$status" = 0 ]
check "the reads that match the seed are counted, and their depth is that of the simulation, 60" eval 'sed -n "s/^Reads of the index that match the sequence of the seed: \([0-9]*\) .* \([0-9.]*\)$/\1 \2/p" "$N/summary.txt" | awk "{ good = \$1 > 100 && \$2 > 45 && \$2 < 75 } END { exit !good }"'
circle_length=$(sed 1d "$T/mito/circle.fasta" | tr -d '\n' | wc -c)
is_circle() {  # one contig, the circle from any base: 99.9 % identical over its whole length, with room for the lengths of the runs of A and T
  [ "$(records "$1")" = 1 ] || return 1
  PATH=$REAL_PATH blastn -query "$1" -subject <(echo ">twice"; sed 1d "$T/mito/circle.fasta" | tr -d '\n' | sed 's/.*/&&/') -outfmt '6 qseqid pident length qlen' -max_hsps 1 |
    awk -v l="$circle_length" '{ print; good = $2 >= 99.9 && $3 >= 0.999 * l && $4 >= 0.999 * l && $4 <= 1.001 * l } END { exit !good }'
}
echo "Circle: $circle_length bases. Contig, identity, aligned bases, length of the contig: $(is_circle "$N/assembly_final_TEST_mito.fasta")"
check "the contig is the whole circle, once" is_circle "$N/assembly_final_TEST_mito.fasta"

echo "== NANOPlasty stopped before the time limit"
id=$(($(queued) + 1001)); bash "$JOBS/submit.sh" "$M" nanoplasty > /dev/null
start_job "$id"
while kill -0 "$job_pid" 2> /dev/null && ! grep -q "NANOPlasty, 40 threads" "$log" 2> /dev/null; do sleep 0.5; done
sleep 20; kill -USR1 "$job_pid"; end_job; cat "$log"
check "the job ends well and says so" eval '[ "$status" = 0 ] && grep -q "stopped before the time limit" "$M/nanoplasty/job_$id/summary.txt"'

echo "== A copy of the index on /flash, and damaged copies"
sed -i 's/^INDEX_ON_FLASH=no/INDEX_ON_FLASH=yes/' "$M/settings.sh" "$R/settings.sh"
id=$(($(queued) + 1001)); bash "$JOBS/submit.sh" "$M" nanoplasty > /dev/null
run_job "$id"
check "NANOPlasty with the index on /flash gives the circle too" eval '[ "$status" = 0 ] && grep -q "Copying the index to" "$log" && is_circle "$M/nanoplasty/job_$id/assembly_final_TEST_mito.fasta"'
# The copy on /flash is now that of the other reads: it is replaced
id=$(($(queued) + 1001)); bash "$JOBS/submit.sh" "$R" novoloci:again=2 > /dev/null
start_job "$id"
while kill -0 "$job_pid" 2> /dev/null && ! grep -q "TEST_min1000_again, in" "$log" 2> /dev/null; do sleep 0.5; done
sleep 10; kill -TERM "$(pgrep -o -f "^perl $S/novoloci_min1000_again/NOVOLoci1.0.pl -c")" || true; end_job; cat "$log"
check "another index on /flash is replaced" eval 'grep -q "Copying the index to" "$log" && diff -r "$S/index_min1000" "$I"'
check "a run that TERM stops is interrupted, and its job ends well" eval '[ "$status" = 0 ] && [ "$(cat "$S/novoloci_min1000_again/state")" = interrupted ]'
printf X | dd of="$S/index_min1000/BLAST_DB_NP/1a/1a.nsq" bs=1 seek=5000 conv=notrunc status=none
printf X | dd of="$I/BLAST_DB_NP/1a/1a.nsq" bs=1 seek=5000 conv=notrunc status=none
run_job "$((id + 1))"; check "NOVOLoci refuses a changed index" [ "$status" = 1 ]
id=$(($(queued) + 1001)); bash "$JOBS/submit.sh" "$R" index nanoplasty > /dev/null
run_job "$id"; check "the index job refuses it" [ "$status" = 1 ]
run_job "$((id + 1))"; check "NANOPlasty refuses it" [ "$status" = 1 ]

echo "== Reads that are cut or repeated, a copy that goes wrong"
head -c 300000 "$reads" > "$T/reads/cut.fastq.gz"
other cut index "READS=$T/reads/cut.fastq.gz"; run_job "$id"
check "an incomplete read file: no index, records on Bucket" eval '[ "$status" = 1 ] && [ ! -e "$O/index_min1000" ] && grep -q "^WRONG *the read file is complete" "$O/index_min1000.failed_$id/check.txt"'
cat "$reads" "$reads" > "$T/reads/twice.fastq.gz"
other twice index "READS=$T/reads/twice.fastq.gz"; run_job "$id"
check "a file of two copies of the reads: no index" eval '[ "$status" = 1 ] && [ ! -e "$O/index_min1000" ]'
touch "$T/scp_damages"
other damaged index; run_job "$id"
check "a copy that differs on Bucket is not accepted" eval '[ "$status" = 1 ] && [ ! -e "$O/index_min1000" ]'
run_job "$id"
check "the same job started again makes the index" eval '[ "$status" = 0 ] && [ -s "$O/index_min1000/SHA256SUMS" ] && [ ! -e "$O/index_min1000.partial" ]'
check "nothing of these jobs is left on /flash" [ -z "$(find "$S" -maxdepth 1 \( -name 'index.*' -o -name 'nanoplasty.*' -o -name 'report.*' \))" ]
echo "$failures of $checks checks failed"
[ "$failures" = 0 ]
