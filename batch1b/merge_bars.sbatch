#!/bin/bash -l
#SBATCH --job-name=AMA15_DIAG_batch1b
#SBATCH --partition=compute
#SBATCH --cpus-per-task=40
#SBATCH --mem=64G
#SBATCH --time=0-04:00:00
#SBATCH --output=%x_%j.out
# Batch 1b of the NOVOLoci diagnosis: NOVOLoci's final merging step alone, with three changes, on one
# raw assembly, once for each bar of BARS; then a report on the contigs that each run joined, and the
# same report for an earlier run of the unchanged merging step. Submit with submit.sh (same
# directory), which sets V2, REPO, RAW, MERGED, NAME and HERE.
#   V2      the folder that holds WP2/ (read only here)
#   REPO    the clone of the assembly repository used by the jobs. Its scripts/wp1/config.sh gives the
#           NOVOLoci image (NOVOLOCI_SIF), the clone of the NOVOLoci fork and the commit of its branch
#           merge-only (NOVOLOCI_FORK, NOVOLOCI_MERGE_ONLY_COMMIT), the minimap2 container (run,
#           check_images) and the scratch handling (start_scratch, finish_scratch).
#   RAW     the raw assembly to merge (read in place, copied to the scratch directory)
#   MERGED  the results directory of an earlier --merge-only run on RAW: its *.config is the template
#           of the configurations here (project name, threads and paths replaced), and its
#           assembly_final_*.fasta gets the report on joined contigs
#   NAME    the results go to $V2/diagnosis/$NAME/ and $V2/diagnosis/$NAME.tar.gz
#   BARS    optional: "BAR:IDENTITY ..." (default below). BAR: the largest share of differences (%)
#           at which two contigs count as one sequence (NOVOLoci 1.0: 0.006). IDENTITY: the identity
#           (%) asked of BLAST in the windowed passes (NOVOLoci 1.0: 99.9). For the two higher bars
#           it is 99.5, a threshold that the first pass already has: BLAST's identity counts gaps
#           too, so with 99.9 a pair with 0.15 % of differences would not reach the test of the bar.
# The script that runs: NOVOLoci1.0.pl of the fork's commit, checked by its SHA-256, with the three
# patches of patches/ (git apply), checked again (patches/SHA256SUMS):
#   prepass_reverse_containment  the first pass also sees a contig contained on the other strand
#   windowed_join_cut            a join of the windowed passes no longer writes 2,500 bases twice
#   merge_bars_from_environment  the bars come from NOVOLOCI_MERGE_BAR and NOVOLOCI_MERGE_PID, and
#                                the script prints them (experiment only)
# Kept for each bar, in bar_<BAR>/: configuration, NOVOLoci's standard output and error, its log,
# summary.txt, the table of the final contigs (fasta_table.py of batch1/), and joins/ (join_report.sh).
# No FASTA, BAM or MAF file is kept, unless KEEP_FASTA=yes, which keeps the final contigs of each
# bar in the results directory (never in the archive). What fails or is absent is written to
# MISSING.txt, and the job goes on; if the script of the fork or a patch is not the tested one, the
# job stops before any run and MISSING.txt says why.
# Time: the bars run one after the other, each with all the cores of the job, and each is stopped
# after MAX_SECONDS (default 2700).
# Tested with stand-ins for Slurm, ssh, scp and singularity (README.md): bash 5.2, git 2.43, GNU tar
# 1.35, Python 3.13, Perl 5.32, BLAST 2.17.0, minimap2 2.31. The Python scripts use the standard
# library only and need Python 3.2 or later.
set -euo pipefail
umask 002
: "${V2:?Set V2 to the AMA-15_v2 folder}"
: "${REPO:?Set REPO to the clone of the assembly repository}"
: "${RAW:?Set RAW to the raw assembly to merge}"
: "${MERGED:?Set MERGED to the results directory of an earlier merge-only run on RAW}"
: "${NAME:?Set NAME, the name of the results directory}"
: "${HERE:?Set HERE to the directory of this script}"
BARS=${BARS:-0.006:99.9 0.03:99.9 0.15:99.5 0.3:99.5}
MAX_SECONDS=${MAX_SECONDS:-2700}
KEEP_FASTA=${KEEP_FASTA:-no}
PATCHES="prepass_reverse_containment windowed_join_cut merge_bars_from_environment"
TABLE=$HERE/../batch1/fasta_table.py
for f in "$REPO/scripts/wp1/config.sh" "$HERE/join_report.py" "$HERE/join_report.sh" "$TABLE" \
         "$HERE/patches/SHA256SUMS" "$RAW"; do
  if [ ! -s "$f" ]; then echo "Missing or empty: $f" >&2; exit 1; fi
done
for p in $PATCHES; do
  if [ ! -s "$HERE/patches/$p.patch" ]; then echo "Missing or empty: $HERE/patches/$p.patch" >&2; exit 1; fi
done
templates=("$MERGED"/*.config)
if [ "${#templates[@]}" -ne 1 ] || [ ! -s "${templates[0]}" ]; then
  echo "Expected one configuration file (*.config) in $MERGED, found: ${templates[*]}" >&2
  exit 1
fi
TEMPLATE=${templates[0]}
# shellcheck source=/dev/null
source "$REPO/scripts/wp1/config.sh"  # log, start_scratch, finish_scratch, run, check_images, NOVOLOCI_*
# shellcheck source=batch1b/join_report.sh
source "$HERE/join_report.sh"
load_singularity
check_images minimap2
if [ ! -s "$NOVOLOCI_SIF" ]; then echo "Missing or empty: $NOVOLOCI_SIF (NOVOLOCI_SIF)" >&2; exit 1; fi
if ! git -C "$NOVOLOCI_FORK" cat-file -e "$NOVOLOCI_MERGE_ONLY_COMMIT:NOVOLoci1.0.pl" 2> /dev/null; then
  echo "No commit $NOVOLOCI_MERGE_ONLY_COMMIT in $NOVOLOCI_FORK (NOVOLOCI_FORK): fetch the fork there." >&2
  exit 1
fi
# shellcheck disable=SC2034  # WORKDIR and COPY_BACK are read by finish_scratch
WORKDIR=$V2/diagnosis  # where finish_scratch copies the results
COPY_BACK=("$NAME")
SCRATCH_PREFIX=AMA15_DIAG start_scratch "$NAME"
OUT=$SCRATCH/$NAME
mkdir -p "$OUT"
MISSING=$OUT/MISSING.txt
: > "$MISSING"
missing() { echo "$*" | tee -a "$MISSING" >&2; }
threads=${SLURM_CPUS_PER_TASK:-2}

log "The script: commit $NOVOLOCI_MERGE_ONLY_COMMIT of $NOVOLOCI_FORK, with the patches of $HERE/patches"
mkdir -p "$SCRATCH/script"
SCRIPT=$SCRATCH/script/NOVOLoci1.0.pl
git -C "$NOVOLOCI_FORK" show "$NOVOLOCI_MERGE_ONLY_COMMIT:NOVOLoci1.0.pl" > "$SCRIPT"
sum_of() { sha256sum < "$1" | cut -d' ' -f1; }
expected() { awk -v what="$1" '$2 == what { print $1 }' "$HERE/patches/SHA256SUMS"; }
base_sum=$(sum_of "$SCRIPT")
if [ "$base_sum" != "$(expected base)" ]; then
  missing "STOPPED: NOVOLoci1.0.pl of commit $NOVOLOCI_MERGE_ONLY_COMMIT has SHA-256 $base_sum; the patches were made for $(expected base) (commit 2ea2ebb of the fork, branch merge-only)."
  exit 1
fi
ceiling=$(cd "$SCRATCH" && pwd -P)
for p in $PATCHES; do
  # GIT_CEILING_DIRECTORIES: apply to the file here, whatever repository the scratch directory is in.
  # --whitespace=nowarn: the lines as they are in the patch, whatever git's configuration says.
  if ! (cd "$SCRATCH/script" && GIT_CEILING_DIRECTORIES=$ceiling git apply --whitespace=nowarn "$HERE/patches/$p.patch"); then
    missing "STOPPED: the patch $p does not apply to the script of commit $NOVOLOCI_MERGE_ONLY_COMMIT."
    exit 1
  fi
done
patched_sum=$(sum_of "$SCRIPT")
if [ "$patched_sum" != "$(expected patched)" ]; then
  missing "STOPPED: the patched script has SHA-256 $patched_sum, not $(expected patched) as tested."
  exit 1
fi

{
  echo "date: $(date '+%F %T %z')"
  echo "host: $(hostname)"
  echo "scripts: $HERE, commit $(git -C "$HERE" rev-parse HEAD 2> /dev/null || echo unknown)"
  echo "repository: $REPO, commit $(git -C "$REPO" rev-parse HEAD 2> /dev/null || echo unknown)"
  echo "NOVOLoci fork: $NOVOLOCI_FORK, commit $NOVOLOCI_MERGE_ONLY_COMMIT"
  echo "script sha256: $base_sum; with the patches ($PATCHES): $patched_sum"
  echo "image: $NOVOLOCI_SIF, $(stat -c '%s bytes, modified %y' "$NOVOLOCI_SIF")"
  singularity exec "$NOVOLOCI_SIF" sh -c 'perl -v | sed -n 2p; blastn -version | head -n 1' 2>&1 || true
  echo "minimap2: $(run minimap2 minimap2 --version 2>&1 | tail -n 1)"
  echo "python3: $(python3 --version 2>&1)"
  echo "git: $(git --version)"
  echo "input: $RAW, $(stat -c '%s bytes, modified %y' "$RAW")"
  echo "template of the configurations: $TEMPLATE"
  echo "earlier merge-only results: $MERGED"
  echo "bars: $BARS; limit for each: $MAX_SECONDS s; threads: $threads"
} > "$OUT/versions.txt"

log "Copy of the raw assembly"
INPUT=$SCRATCH/input_raw.fasta
cp "$RAW" "$INPUT"
chmod a-w "$INPUT"
input_sum=$(sum_of "$INPUT")
echo "input sha256: $input_sum" >> "$OUT/versions.txt"
# The earlier run must have had the same input: its versions.txt, if it has one, gives the checksum.
earlier_sum=$(awk '$1 == "input" && $2 == "sha256" { print $3; exit }' "$MERGED/versions.txt" 2> /dev/null || true)
if [ -z "$earlier_sum" ]; then
  echo "earlier merge-only run: no line 'input sha256' in $MERGED/versions.txt; its input is not compared with RAW" >> "$OUT/versions.txt"
elif [ "$earlier_sum" = "$input_sum" ]; then
  echo "earlier merge-only run: same input as RAW (input sha256 of $MERGED/versions.txt)" >> "$OUT/versions.txt"
else
  missing "DIFFERENT INPUT: the earlier merge-only run of $MERGED had an input with SHA-256 $earlier_sum, RAW has $input_sum; the report on its joined contigs takes their parents from RAW"
fi
python3 "$TABLE" "$OUT/input_files.tsv" "$OUT/input_contigs.tsv" "input=$INPUT" ||
  missing "FAILED: fasta_table.py on the raw assembly"

n50() { # n50 LABEL FASTA: contigs, bases, N50 and longest sequence
  awk '/^>/ { if (n) print n; n = 0; next } { n += length($0) } END { if (n) print n }' "$2" |
    sort -rn | awk -v f="$1" '{ l[NR] = $1; t += $1 }
      END { for (i = 1; i <= NR; i++) { c += l[i]; if (c >= t / 2) { n50 = l[i]; break } }
            printf "%s\tcontigs %d\tbases %d\tN50 %d\tlongest %d\n", f, NR, t, n50, l[1] }'
}

for spec in $BARS; do
  bar=${spec%%:*}
  pid=${spec#*:}
  if [[ ! $spec =~ ^[0-9]+(\.[0-9]+)?:[0-9]+(\.[0-9]+)?$ ]]; then
    missing "LEFT OUT: bar $spec is not BAR:IDENTITY (two numbers)"
    continue
  fi
  label=bar_$bar
  project=diag_bar_${bar//./p}
  run_dir=$SCRATCH/run_$bar
  out=$OUT/$label
  if [ -e "$out" ]; then missing "LEFT OUT: bar $bar is listed twice"; continue; fi
  mkdir -p "$run_dir/TMP" "$out"
  config=$out/$project.config
  sed -E -e "s|^(Project name +=).*|\\1 $project|" -e "s|^(Threads +=).*|\\1 $threads|" \
         -e "s|^(Output path +=).*|\\1 $run_dir/|" -e "s|^(TMP path +=).*|\\1 $run_dir/TMP/|" "$TEMPLATE" > "$config"
  if [ "$(grep -c -E "^(Project name += $project|Threads += $threads|Output path += $run_dir/|TMP path += $run_dir/TMP/)\$" "$config")" -ne 4 ]; then
    missing "LEFT OUT: bar $bar: $TEMPLATE lacks one of the lines Project name, Threads, Output path, TMP path"
    continue
  fi
  log "Bar $bar %, BLAST identity $pid %: NOVOLoci --merge-only"
  cp "$INPUT" "$run_dir/input_raw.fasta"  # its own copy, as in the earlier merge-only job
  chmod u+w "$run_dir/input_raw.fasta"
  start=$(date +%s)
  status=0
  # setsid: when it is stopped, NOVOLoci's MCE library signals its whole process group, which must
  # not include this script. The two variables reach the script inside the container either way.
  NOVOLOCI_MERGE_BAR=$bar NOVOLOCI_MERGE_PID=$pid \
  SINGULARITYENV_NOVOLOCI_MERGE_BAR=$bar SINGULARITYENV_NOVOLOCI_MERGE_PID=$pid \
    setsid --wait timeout --signal=TERM --kill-after=60 "$MAX_SECONDS" \
    singularity exec --bind "/bucket,$SCRATCH_FS" "$NOVOLOCI_SIF" \
    perl "$SCRIPT" -c "$config" --merge-only "$run_dir/input_raw.fasta" \
    > "$out/novoloci.out" 2> "$out/novoloci.err" < /dev/null || status=$?
  duration=$(( $(date +%s) - start ))
  log "  ended with status $status after $duration s"
  if [ "$status" -ne 0 ]; then missing "FAILED: bar $bar: NOVOLoci ended with status $status after $duration s (124 or 137: stopped at the limit of $MAX_SECONDS s)"; fi
  said=$(grep -m 1 -F '[merge bars]' "$out/novoloci.out" || true)
  if [ "$said" != "[merge bars] differences below $bar %, BLAST identity $pid %" ]; then
    missing "FAILED: bar $bar: the script did not report these bars (it printed: ${said:-nothing})"
  fi
  final=$run_dir/assembly_final_$project.fasta
  if [ -e "$run_dir/log_$project.txt" ]; then cp -p "$run_dir/log_$project.txt" "$out/"; else missing "MISSING: log of bar $bar"; fi
  {
    echo "bar $bar %; BLAST identity $pid %; NOVOLoci status $status; merging step $duration s"
    n50 input "$INPUT"
    if [ -s "$final" ]; then n50 final "$final"; fi
  } > "$out/summary.txt"
  if [ -s "$final" ]; then
    python3 "$TABLE" "$out/files.tsv" "$out/contigs.tsv" "$label=$final" || missing "FAILED: fasta_table.py for bar $bar"
    log "  joined contigs"
    join_report "$INPUT" "$final" "$out/joins"
    if [ "$KEEP_FASTA" = yes ]; then cp -p "$final" "$out/"; fi
  else
    missing "MISSING: final contigs of bar $bar"
  fi
  chmod -R u+w "$run_dir"
  rm -rf "$run_dir"
done

log "Joined contigs of the earlier merge-only run"
earlier=("$MERGED"/assembly_final_*.fasta)
if [ "${#earlier[@]}" -eq 1 ] && [ -s "${earlier[0]}" ]; then
  join_report "$INPUT" "${earlier[0]}" "$OUT/earlier_$(basename "$MERGED")/joins"
else
  missing "MISSING: one assembly_final_*.fasta in $MERGED (found: ${earlier[*]})"
fi

log "Archive"
if [ ! -s "$MISSING" ]; then echo "Nothing missing." > "$MISSING"; fi
tar -C "$SCRATCH" --exclude='*.fasta' -czf "$SCRATCH/$NAME.tar.gz" "$NAME"
# shellcheck disable=SC2034
COPY_BACK=("$NAME" "$NAME.tar.gz")
log "Done: $(stat -c %s "$SCRATCH/$NAME.tar.gz") bytes in $NAME.tar.gz. Missing or failed:"
cat "$MISSING"
