#!/bin/bash -l
#SBATCH --job-name=AMA15_DIAG_batch1
#SBATCH --partition=compute
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=0-03:00:00
#SBATCH --output=%x_%j.out
# Batch 1 of the NOVOLoci diagnosis: tables and log extracts of the NOVOLoci runs, read in place.
# Submit with submit.sh (same directory), which sets V2, REPO, NAME and HERE.
#   V2    the folder that holds WP2/ and WP3/ (read only here)
#   REPO  the clone of the assembly repository used by the jobs (its scripts/wp1/config.sh gives
#         the scratch handling: work on /flash, copy back through the login node, delete)
#   NAME  the results go to $V2/diagnosis/$NAME/ and $V2/diagnosis/$NAME.tar.gz
#   HERE  the directory of this script (fasta_table.py, log_summary.py)
# Nothing is written outside the job's scratch directory and $V2/diagnosis/. No FASTA, BAM or MAF
# file is copied. What is expected and absent is listed in MISSING.txt, and the job goes on.
# Tested with stand-ins for Slurm, ssh and scp (README.md): bash 5.2, GNU tar 1.35, Python 3.12;
# the Python scripts use the standard library only and no syntax newer than Python 3.6.
set -euo pipefail
umask 002
: "${V2:?Set V2 to the AMA-15_v2 folder}"
: "${REPO:?Set REPO to the clone of the assembly repository}"
: "${NAME:?Set NAME, the name of the results directory}"
: "${HERE:?Set HERE to the directory of this script}"
MAX_COPY=${MAX_COPY:-20000000}  # bytes: files up to this size are copied whole
for f in "$REPO/scripts/wp1/config.sh" "$HERE/fasta_table.py" "$HERE/log_summary.py"; do
  if [ ! -s "$f" ]; then echo "Missing or empty: $f" >&2; exit 1; fi
done
if [ ! -d "$V2/WP2" ]; then echo "No WP2 directory in $V2" >&2; exit 1; fi
# shellcheck source=/dev/null
source "$REPO/scripts/wp1/config.sh"  # log, start_scratch, finish_scratch, CLUSTER
# shellcheck disable=SC2034  # WORKDIR and COPY_BACK are read by finish_scratch
WORKDIR=$V2/diagnosis  # where finish_scratch copies the results
COPY_BACK=("$NAME")
SCRATCH_PREFIX=AMA15_DIAG start_scratch "$NAME"
OUT=$SCRATCH/$NAME
mkdir -p "$OUT"
MISSING=$OUT/MISSING.txt
: > "$MISSING"
missing() { echo "$*" | tee -a "$MISSING" >&2; }
size_of() { stat -c %s "$1" 2> /dev/null || echo 0; }

{
  echo "date: $(date '+%F %T %z')"
  echo "host: $(hostname)"
  echo "scripts: $HERE, commit $(git -C "$HERE" rev-parse HEAD 2> /dev/null || echo unknown)"
  echo "repository: $REPO, commit $(git -C "$REPO" rev-parse HEAD 2> /dev/null || echo unknown)"
  echo "python3: $(python3 --version 2>&1)"
  echo "V2: $V2"
} > "$OUT/versions.txt"

# What the login node wrote (submit.sh): listings, Slurm records, job logs.
if [ -d "$V2/diagnosis/$NAME/login" ]; then
  cp -Rp "$V2/diagnosis/$NAME/login" "$OUT/login"
else
  missing "MISSING: $V2/diagnosis/$NAME/login (listings of submit.sh)"
fi

copy_text() { # copy_text FILE DIR: a small text file whole, a large one as a summary
  local f=$1 dir=$2 base
  base=$(basename "$f")
  if [ ! -e "$f" ]; then missing "MISSING: $f"; return 0; fi
  if [ "$(size_of "$f")" -le "$MAX_COPY" ]; then
    cp -p "$f" "$dir/$base"
  else
    python3 "$HERE/log_summary.py" file "$dir/$base" "$f" || missing "FAILED: log_summary.py file $f"
  fi
}

copy_small() { # copy_small DIR DEST: the small tables, logs and alignments of DIR, no sequences
  local d=$1 dest=$2 f
  mkdir -p "$dest"
  for f in "$d"/*.tsv "$d"/*.tsv.gz "$d"/*.txt "$d"/*.bed "$d"/*.fai "$d"/*.usa "$d"/*.log \
           "$d"/*.paf "$d"/*.paf.gz; do
    if [ ! -f "$f" ]; then continue; fi
    if [ "$(size_of "$f")" -le "$MAX_COPY" ]; then cp -p "$f" "$dest/"
    else missing "LEFT OUT (over $MAX_COPY bytes): $f"; fi
  done
}

log "Raw contig files of the runs"
fastas=()
for f in "$V2"/WP2/raw_snapshots/*/run/assembly_raw_*.fasta; do
  if [ ! -e "$f" ]; then missing "MISSING: no raw contig file in $V2/WP2/raw_snapshots/*/run/"; break; fi
  fastas+=("snapshot:$(basename "$(dirname "$(dirname "$f")")")=$f")
done

log "Run directories of WP2"
mkdir -p "$OUT/runs"
for d in "$V2"/WP2/*/; do
  if [ ! -d "$d" ]; then missing "MISSING: no directory in $V2/WP2/"; break; fi
  label=$(basename "$d")
  case $label in raw_snapshots|merge_only) continue ;; esac
  log "  $label"
  mkdir -p "$OUT/runs/$label"
  for f in "$d"*.config "$d"versions.txt "$d"summary.txt "$d"reads_statistics.txt \
           "$d"novoloci.out "$d"novoloci.err "$d"log_*.txt; do
    case $f in *'*'*) missing "MISSING: $f"; continue ;; esac
    copy_text "$f" "$OUT/runs/$label"
  done
  for f in "$d"assembly_final_*.fasta "$d"Merged_contigs_tmp.fasta "$d"assembly_raw_*.fasta; do
    if [ -e "$f" ]; then fastas+=("run:$label:$(basename "$f")=$f"); fi
  done
  for kind in contigs_tmp log_extended; do
    if [ -s "$d$kind.tar.gz" ]; then
      python3 "$HERE/log_summary.py" tar "$OUT/runs/$label/$kind" "$d$kind.tar.gz" ||
        missing "FAILED or incomplete: log_summary.py tar $d$kind.tar.gz"
    else
      missing "MISSING or empty: $d$kind.tar.gz"
    fi
  done
done

log "Merge-only directories"
mkdir -p "$OUT/merge_only"
for d in "$V2"/WP2/merge_only/*/; do
  if [ ! -d "$d" ]; then missing "MISSING: no directory in $V2/WP2/merge_only/"; break; fi
  label=$(basename "$d")
  mkdir -p "$OUT/merge_only/$label"
  for f in "$d"*.config "$d"versions.txt "$d"summary.txt "$d"novoloci.out "$d"novoloci.err "$d"log_*.txt; do
    case $f in *'*'*) missing "MISSING: $f"; continue ;; esac
    copy_text "$f" "$OUT/merge_only/$label"
  done
  for f in "$d"*.fasta; do
    if [ -e "$f" ]; then fastas+=("merge_only:$label:$(basename "$f")=$f"); fi
  done
done

log "Tables of the contig files: ${#fastas[@]} files"
mkdir -p "$OUT/contigs"
if [ "${#fastas[@]}" -gt 0 ]; then
  python3 "$HERE/fasta_table.py" "$OUT/contigs/files.tsv" "$OUT/contigs/contigs.tsv" "${fastas[@]}" ||
    missing "FAILED or incomplete: fasta_table.py (see the job log)"
fi

log "Small files of WP3: contig classes, read tests, placements, assemblies of each iteration"
for kind in m2m_classes read_test assemblies; do
  for d in "$V2"/WP3/"$kind"/*/; do
    if [ ! -d "$d" ]; then missing "MISSING: no directory in $V2/WP3/$kind/"; break; fi
    copy_small "${d%/}" "$OUT/wp3/$kind/$(basename "$d")"
  done
done
for d in "$V2"/WP3/place_on_*/*/; do
  if [ ! -d "$d" ]; then missing "MISSING: no directory in $V2/WP3/place_on_*/"; break; fi
  copy_small "${d%/}" "$OUT/wp3/$(basename "$(dirname "$d")")/$(basename "$d")"
done

log "Archive"
if [ ! -s "$MISSING" ]; then echo "Nothing missing." > "$MISSING"; fi
tar -C "$SCRATCH" -czf "$SCRATCH/$NAME.tar.gz" "$NAME"
# shellcheck disable=SC2034
COPY_BACK=("$NAME" "$NAME.tar.gz")
log "Done: $(stat -c %s "$SCRATCH/$NAME.tar.gz") bytes in $NAME.tar.gz. Missing or left out:"
cat "$MISSING"
