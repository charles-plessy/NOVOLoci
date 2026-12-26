#!/bin/bash
# Submits the jobs, from a Deigo login node.
#
#   [SETTING=VALUE ...] bash submit.sh RESULTS STEP...
#
# RESULTS is a folder on Bucket, made if missing, for the index and the results. The steps, one or more:
#   index               makes the index of the reads; ends at once if the index is there
#   nanoplasty          runs NANOPlasty on the index
#   novoloci=N          N jobs of up to 4 days, one after the other, each of which continues the NOVOLoci run where the previous one stopped, or
#                       ends at once if the run is complete. The same step later adds jobs to a run that is waiting, running, or stopped
#   novoloci:NAME=N     the same for another run on the same index (NAME: letters, digits, "_", "-")
# The other steps wait for the index if the same command submits it.
#
# The settings are given once, before the first command, and kept in RESULTS/settings.sh:
#   SAMPLE              prefix of the names of jobs, files and projects: letters, digits, "_", "-"
#   READS               Nanopore reads, FASTQ, compressed or not; read in place
#   GENOME_SIZE         NOVOLoci's "Genome size", in gigabases
#   IMAGE               Singularity image with Perl, MCE, BLAST+ and kalign: that of NOVOLoci 1.0
#   IMAGE_SHA256        its checksum (default: computed now; the jobs refuse another image)
#   PLOIDY R10 MIN_LEN  NOVOLoci's "Ploidy", "R10" and "Min read length NP" (default: 1, no, 1000)
#   CORES               cores of a NANOPlasty or NOVOLoci job (default: 40), with 4 GB of memory each
#   SEED_FASTA          file with one sequence, the seed of NANOPlasty (default: none, NANOPlasty takes its own panel of cox1 sequences)
#   SEED_RANGE          part of this sequence to use, such as 1001-2300 (default: all); the whole sequence serves to count the reads that match it.
#                       At least 500 bases: NANOPlasty starts from a read that aligns with the seed over 350 bases or more
#   FULL_DATASET        NANOPlasty's "Use full dataset" (default: yes)
#   SCRATCH_DIR         folder on /flash (default: /flash/<unit>/<user>/<SAMPLE>_index_jobs, with the unit of RESULTS)
#   INDEX_ON_FLASH      yes: the jobs read a copy of the index on /flash (default: no, they read it on Bucket)
set -euo pipefail
umask 002
HERE=$(cd "$(dirname "$0")" && pwd)
# shellcheck source=functions.sh
source "$HERE/functions.sh"
fail() { echo "$*" >&2; exit 1; }
usage() { awk 'NR > 1 && !/^#/ { exit } NR > 1 { sub(/^# ?/, ""); print }' "$0" >&2; exit 1; }
safe='^/[A-Za-z0-9_./@+-]+$'  # a full path without spaces or signs that a shell or NOVOLoci's configuration file would change

if [ $# -lt 2 ]; then usage; fi
RESULTS=${1%/}
shift
if ! [[ $RESULTS =~ $safe ]]; then fail "Give the full path of the folder of the results, not \"$RESULTS\"."; fi
index=no; nanoplasty=no; runs=()
for step in "$@"; do
  if [ "$step" = index ]; then index=yes
  elif [ "$step" = nanoplasty ]; then nanoplasty=yes
  elif [[ $step =~ ^novoloci(:[A-Za-z0-9_-]+)?=[1-9][0-9]?$ ]]; then runs+=("${step#novoloci}")
  else echo "Unknown step: $step" >&2; usage; fi
done

names=(SAMPLE READS GENOME_SIZE PLOIDY R10 MIN_LEN CORES IMAGE IMAGE_SHA256 SEED_FASTA SEED_RANGE FULL_DATASET SCRATCH_DIR INDEX_ON_FLASH)
if [ -e "$RESULTS/settings.sh" ]; then
  for name in "${names[@]}"; do  # a setting that is given again must be the same
    # shellcheck disable=SC1091
    saved=$(source "$RESULTS/settings.sh"; echo "${!name}")
    if [ -n "${!name:-}" ] && [ "${!name}" != "$saved" ]; then
      fail "$name is ${!name} in this command, but $saved in $RESULTS/settings.sh. Nothing was submitted."
    fi
  done
else
  [[ ${SAMPLE:-} =~ ^[A-Za-z0-9_-]+$ ]] || fail "SAMPLE: letters, digits, \"_\" and \"-\", not \"${SAMPLE:-}\"."
  [[ ${READS:-} =~ $safe && -s ${READS:-} ]] || fail "READS is not a file with a plain full path: \"${READS:-}\"."
  [[ ${IMAGE:-} =~ $safe && -s ${IMAGE:-} ]] || fail "IMAGE is not a file with a plain full path: \"${IMAGE:-}\"."
  [[ ${GENOME_SIZE:-} =~ ^[0-9]*\.?[0-9]+$ ]] || fail "GENOME_SIZE: a number of gigabases, not \"${GENOME_SIZE:-}\"."
  : "${PLOIDY:=1}" "${R10:=no}" "${MIN_LEN:=1000}" "${CORES:=40}" "${FULL_DATASET:=yes}" "${INDEX_ON_FLASH:=no}" "${SEED_FASTA:=}" "${SEED_RANGE:=}"
  [[ $PLOIDY =~ ^[1-9]$ && $R10 =~ ^(yes|no)$ && $MIN_LEN =~ ^[1-9][0-9]*$ && $CORES =~ ^[1-9][0-9]*$ && $FULL_DATASET =~ ^(yes|no)$ && $INDEX_ON_FLASH =~ ^(yes|no)$ ]] ||
    fail "PLOIDY=$PLOIDY R10=$R10 MIN_LEN=$MIN_LEN CORES=$CORES FULL_DATASET=$FULL_DATASET INDEX_ON_FLASH=$INDEX_ON_FLASH: one of them is not possible."
  if [ -n "$SEED_FASTA" ]; then
    [[ $SEED_FASTA =~ $safe && -s $SEED_FASTA && $SEED_RANGE =~ ^([1-9][0-9]*-[1-9][0-9]*)?$ ]] || fail "SEED_FASTA=$SEED_FASTA SEED_RANGE=$SEED_RANGE: a file and a range such as 1001-2300."
    [ "$(grep -c '^>' "$SEED_FASTA")" = 1 ] || fail "$SEED_FASTA must hold one sequence."
    check_seed || fail "Nothing was submitted."
  elif [ -n "$SEED_RANGE" ]; then fail "SEED_RANGE without SEED_FASTA."; fi
  if [ -z "${SCRATCH_DIR:-}" ]; then
    [[ $RESULTS =~ ^/bucket/([^/]+)/ ]] || fail "Give SCRATCH_DIR, a folder on /flash: RESULTS is not in /bucket/<unit>/."
    SCRATCH_DIR=/flash/${BASH_REMATCH[1]}/$(whoami)/${SAMPLE}_index_jobs
  fi
  [[ $SCRATCH_DIR =~ $safe ]] || fail "SCRATCH_DIR is not a plain full path: \"$SCRATCH_DIR\"."
  found=$(sha256 "$IMAGE")
  if [ "${IMAGE_SHA256:=$found}" != "$found" ]; then fail "The SHA-256 of $IMAGE is $found, not $IMAGE_SHA256."; fi
  mkdir -p "$RESULTS"
  {
    echo "# Settings of the index and of the runs in this folder, written by submit.sh on $(date '+%F %T')"
    for name in "${names[@]}"; do printf '%s=%q\n' "$name" "${!name}"; done
  } > "$RESULTS/settings.sh"
fi
load_settings "$RESULTS"
echo "Settings, in $RESULTS/settings.sh:"
sed 1d "$RESULTS/settings.sh"
if [ "$index" = no ] && [ ! -s "$INDEX/SHA256SUMS" ]; then fail "There is no index in $INDEX: add the step \"index\", or wait for the index job if it was submitted before. Nothing was submitted."; fi

# The scripts of this commit and the program of the other branch are copied beside the results: a later change of this clone does not touch
# jobs that wait, and the code of each result is kept with it.
COMMIT=$(git -C "$HERE" rev-parse HEAD)
CODE=$RESULTS/code_${COMMIT:0:7}
if [ ! -e "$CODE" ]; then
  git -C "$HERE" diff --quiet HEAD -- || fail "The files of $HERE are not those of its commit ${COMMIT:0:7}: git -C $HERE status"
  git -C "$HERE" cat-file -e "$NOVOLOCI_COMMIT:NOVOLoci1.0.pl" 2> /dev/null || git -C "$HERE" fetch -q origin "$NOVOLOCI_COMMIT"
  new=$RESULTS/code_new.$$
  mkdir "$new"
  git -C "$HERE" archive "$COMMIT" | tar -x -C "$new"
  git -C "$HERE" show "$NOVOLOCI_COMMIT:NOVOLoci1.0.pl" > "$new/NOVOLoci1.0.pl"
  echo "$COMMIT" > "$new/COMMIT"
  (cd "$new" && sha256sum --quiet -c PROGRAMS.sha256) || fail "The two programs in $new are not those that were tested."
  mv "$new" "$CODE"
fi
echo "Code: $CODE"

cd "$HOME"  # the logs go there
submit() {  # submit NAME DEPENDENCY CORES MEMORY FILE [ARGUMENT]: sets $id. "singleton": after the jobs of the same name submitted before
  local name=$1 after=$2 cores=$3 memory=$4 file=$5
  shift 5
  id=$(sbatch --parsable --job-name="$name" --dependency="$after" --kill-on-invalid-dep=yes --cpus-per-task="$cores" --mem="$memory" "$CODE/$file" "$CODE" "$RESULTS" "$@")
  id=${id%%;*}
  echo "$name: job $id (after: $after), log $HOME/${name}_$id.out"
}
first=singleton
if [ "$index" = yes ]; then
  submit "${SAMPLE}_index_min$MIN_LEN" singleton 4 16G index.sbatch
  first=afterok:$id,singleton
fi
if [ "$nanoplasty" = yes ]; then submit "${SAMPLE}_nanoplasty_min$MIN_LEN" "$first" "$CORES" "$((4 * CORES))G" nanoplasty.sbatch; fi
for run in "${runs[@]}"; do  # "=N" or ":NAME=N"
  suffix=${run%=*}
  after=$first
  for ((i = 1; i <= ${run#*=}; i++)); do
    submit "${SAMPLE}_novoloci_min$MIN_LEN${suffix:+_${suffix#:}}" "$after" "$CORES" "$((4 * CORES))G" assembly.sbatch "${suffix#:}"
    after=afterany:$id,singleton
  done
done
