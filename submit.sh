#!/bin/bash
# Submits the benchmark, from a Deigo login node:
#   [SETTING=VALUE ...] bash submit.sh RESULTS IMAGE NANOPLASTY_READS NOVOLOCI_READS GENOME_SIZE
# RESULTS: a new folder on Bucket. IMAGE: Singularity image with the programs that NOVOLoci and NANOPlasty need. The reads are Nanopore reads, in files
# whose names end in .fastq or .fastq.gz: a run that holds the mitochondrial genome from which the seed comes, and a run for a whole genome of
# GENOME_SIZE Gb. Settings, with their default values, below.
set -euo pipefail
umask 002
if [ $# -ne 5 ]; then sed -n '2,6s/^# \{0,1\}//p' "$0"; exit 1; fi
RESULTS=${1%/} IMAGE=$(realpath "$2") NANOPLASTY_READS=$3 NOVOLOCI_READS=$4 GENOME_SIZE=$5
: "${SEED:=seed_PP146516_cox1.fasta}"       # seed of NANOPlasty
: "${REPEATS:=3}"                           # runs of each version with each number of threads
: "${DEMO_LENGTH:=400000}"                  # assembly length of the demo of NOVOLoci, as in its repository
: "${DEMO_THREADS=10 40}"                      # an empty list leaves the part out
: "${NANOPLASTY_THREADS=5 40}"
: "${GENOME_THREADS:=40}"
: "${GENOME_SECONDS:=10800}"                # the runs on a whole genome are stopped after 3 hours of assembly
: "${GENOME_RUNS=published:1 patched:1 patched:2}"
: "${MAX_SECONDS:=7200}"                    # the other runs are stopped, and counted as failed, after 2 hours of assembly
: "${MIN_LEN:=1000}" "${R10:=no}"           # minimum length and type of the reads
: "${DISK_GB:=64}"                          # size limit of the disk image of a job
: "${NODES:=xeon}"                          # nodes with 40 processors, so that no other job shares them
fail() { echo "$*" >&2; exit 1; }
cd "$(dirname "$(realpath "$0")")"
[[ $RESULTS =~ ^/bucket/[^/]+/.+ && $RESULTS =~ ^[A-Za-z0-9_./-]+$ ]] || fail "Not a folder on Bucket: $RESULTS"
[ ! -e "$RESULTS" ] || fail "$RESULTS exists already: give another name, or remove it."
for f in "$IMAGE" "$NANOPLASTY_READS" "$NOVOLOCI_READS" "$SEED"; do [ -s "$f" ] || fail "Missing: $f"; done
for f in "$NANOPLASTY_READS" "$NOVOLOCI_READS"; do [[ $f =~ \.fastq(\.gz)?$ ]] || fail "The name does not end in .fastq or .fastq.gz: $f"; done

# The published programs, at fixed commits, and the same with the patches
code=$RESULTS/code
mkdir -p "$code/programs" "$RESULTS/runs"
get() {  # get NAME REPOSITORY COMMIT SCRIPT
  git clone -q "https://github.com/ndierckx/$2.git" "$code/programs/$1_published"
  git -C "$code/programs/$1_published" -c advice.detachedHead=false checkout -q "$3"
  cp -r "$code/programs/$1_published" "$code/programs/$1_patched"
  git -C "$code/programs/$1_patched" apply --whitespace=nowarn "$PWD/patches/$1_random_seed.patch"
  rm -rf "$code/programs/$1_patched/Demo"
  if cmp -s "$code/programs/$1_published/$4" "$code/programs/$1_patched/$4"; then fail "The patch of $1 changed nothing."; fi
  rm -rf "$code/programs/$1_published/.git" "$code/programs/$1_patched/.git"
}
get novoloci NOVOLoci 0ea0c9e08352289debb12b9ac362c1410a58ec10 NOVOLoci1.0.pl
get nanoplasty NANOPlasty 3774d4a06905b1ad81cbe12a8066b48f39e869e0 NANOPlasty0.7.pl
cp bench.sbatch one_run.sh steps.pl plain_logs.pl compare_logs.pl summary.pl report.sbatch "$code/"
cp "$SEED" "$code/seed.fasta"
git rev-parse HEAD > "$code/COMMIT" 2> /dev/null || echo unknown > "$code/COMMIT"
for v in IMAGE NANOPLASTY_READS NOVOLOCI_READS GENOME_SIZE MIN_LEN R10 REPEATS DEMO_LENGTH DEMO_THREADS NANOPLASTY_THREADS GENOME_THREADS GENOME_SECONDS GENOME_RUNS MAX_SECONDS DISK_GB NODES; do
  printf '%s=%q\n' "$v" "${!v}"
done > "$RESULTS/settings.sh"
cat "$RESULTS/settings.sh"

jobs=()
job() {  # job NAME ARGUMENT...
  local name=$1 id; shift
  id=$(sbatch --parsable --job-name="bench_$name" ${NODES:+--constraint="$NODES"} "$code/bench.sbatch" "$RESULTS" "$@")
  jobs+=("${id%%;*}"); echo "$name: job ${id%%;*}"
}
if [ -n "$DEMO_THREADS" ]; then job demo demo; fi
if [ -n "$NANOPLASTY_THREADS" ]; then job nanoplasty nanoplasty; fi
for run in $GENOME_RUNS; do job "genome_${run/:/_}" genome "${run%:*}" "${run#*:}"; done
id=$(sbatch --parsable --dependency="afterany:$(IFS=:; echo "${jobs[*]}")" "$code/report.sbatch" "$RESULTS")
echo "report, after the others: job ${id%%;*}"
