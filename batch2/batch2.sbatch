#!/bin/bash -l
#SBATCH --job-name=AMA15_DIAG_batch2
#SBATCH --partition=compute
#SBATCH --cpus-per-task=40
#SBATCH --mem=160G
#SBATCH --time=0-04:00:00
#SBATCH --output=%x_%j.out
# Batch 2 of the NOVOLoci diagnosis: the raw contigs of every NOVOLoci run placed on the released
# assembly, the released assembly aligned to itself, and one line per extension step of the
# per-seed logs. Submit with submit.sh (same directory), which sets V2, REPO, RELEASE, NAME, HERE
# and passes the optional variables on.
#   V2         the folder that holds WP2/ (read only here)
#   REPO       the clone of the assembly repository used by the jobs. Its scripts/wp1/config.sh
#              gives the minimap2 container (run, check_images) and the scratch handling
#              (start_scratch, finish_scratch).
#   RELEASE    the FASTA file of the released assembly, both haplotypes (read in place)
#   NAME       the results go to $V2/diagnosis/$NAME/ and $V2/diagnosis/$NAME.tar.gz
#   ARTEFACTS  optional: a table of places in raw contigs (columns id, run, contig,
#              contig_position), and
#   REGIONS    optional: a table of regions of raw contigs (columns region, novoloci_run,
#              raw_contig, raw_start, raw_end, places, type). For these places the whole lines of
#              the per-seed logs are kept (windows.py, log_steps.py).
#   PARTS      optional: which parts to run [A B C]
# A. placements/: for each raw contig file of WP2/raw_snapshots/*/run/, its contigs aligned to
#    RELEASE (minimap2 -cx asm5 --eqx --secondary=no), and the tables of paf_table.py: one line per
#    alignment with its columns by class, one line per run of 50 bases or more that only the
#    contig or only the release has, and the columns by class for each 10 kb of the release.
#    alignments_cg/ holds the alignments themselves (PAF with cg tags, gzip); it is in the archive
#    only if it is under MAX_CG bytes [20,000,000], and always in the results directory.
# B. self/: RELEASE aligned to itself, every chain but the diagonal (minimap2 -cx asm20 -X --eqx
#    -m 400 -s 800), alignments of 1,000 columns or more: the same tables, and the runs of 1,000
#    identical columns or more. Each pair of different sequences is there once (the query is the
#    sequence whose name sorts first); two places of one sequence can be there twice. The reading
#    stops after 2,000,000 alignments (MAX_SELF), which MISSING.txt then says. The alignments
#    themselves, self/self.paf.gz, stay in the results directory and are never in the archive.
# C. logs/<run>/: for each run directory of WP2/ with a log_extended.tar.gz, the tables of
#    log_steps.py. The extension of each step is located in the raw contigs of the run (the
#    snapshot whose folder name holds the name of the run directory).
# Time: each command has a limit (MAX_PLACE_SECONDS for one raw contig file [1800],
# MAX_SELF_SECONDS for B [5400], MAX_LOG_SECONDS for one archive of logs [5400]), and nothing
# starts or goes on after BUDGET_SECONDS [11700] from the start of the job, so that what is done
# is archived and copied back before the limit of the job. A command that is stopped is named in
# MISSING.txt.
# No FASTA, BAM or MAF file is kept. What fails or is absent is written to MISSING.txt, and the
# job goes on.
# Tested with stand-ins for Slurm, ssh, scp and singularity (README.md): bash 5.2, GNU tar 1.35,
# Python 3.13, minimap2 2.31. The Python scripts use the standard library only and need
# Python 3.5 or later.
set -euo pipefail
umask 002
: "${V2:?Set V2 to the AMA-15_v2 folder}"
: "${REPO:?Set REPO to the clone of the assembly repository}"
: "${RELEASE:?Set RELEASE to the FASTA file of the released assembly}"
: "${NAME:?Set NAME, the name of the results directory}"
: "${HERE:?Set HERE to the directory of this script}"
ARTEFACTS=${ARTEFACTS:-}
REGIONS=${REGIONS:-}
PARTS=${PARTS:-A B C}
MAX_SELF=${MAX_SELF:-2000000}
MAX_CG=${MAX_CG:-20000000}
REGION_TOP=${REGION_TOP:-10}
ARTEFACT_FLANK=${ARTEFACT_FLANK:-40000}
REGION_FLANK=${REGION_FLANK:-10000}
LOG_JOBS=${LOG_JOBS:-6}
MAX_PLACE_SECONDS=${MAX_PLACE_SECONDS:-1800}
MAX_SELF_SECONDS=${MAX_SELF_SECONDS:-5400}
MAX_LOG_SECONDS=${MAX_LOG_SECONDS:-5400}
BUDGET_SECONDS=${BUDGET_SECONDS:-11700}
DEADLINE=$(($(date +%s) + BUDGET_SECONDS))
TABLE=$HERE/../batch1/fasta_table.py
for f in "$REPO/scripts/wp1/config.sh" "$HERE/paf_table.py" "$HERE/log_steps.py" "$HERE/windows.py" "$TABLE" "$RELEASE"; do
  if [ ! -s "$f" ]; then echo "Missing or empty: $f" >&2; exit 1; fi
done
for f in "$ARTEFACTS" "$REGIONS"; do
  if [ -n "$f" ] && [ ! -s "$f" ]; then echo "Missing or empty: $f" >&2; exit 1; fi
done
if [ ! -d "$V2/WP2" ]; then echo "No WP2 directory in $V2" >&2; exit 1; fi
# shellcheck source=/dev/null
source "$REPO/scripts/wp1/config.sh"  # log, start_scratch, finish_scratch, run, check_images, load_singularity
load_singularity
check_images minimap2
# shellcheck disable=SC2034  # WORKDIR and COPY_BACK are read by finish_scratch
WORKDIR=$V2/diagnosis  # where finish_scratch copies the results
COPY_BACK=("$NAME")
SCRATCH_PREFIX=AMA15_DIAG start_scratch "$NAME"
OUT=$SCRATCH/$NAME
WORK=$SCRATCH/work  # work files: they go with the scratch directory when the job ends
mkdir -p "$OUT" "$WORK"
MISSING=$OUT/MISSING.txt
: > "$MISSING"
missing() { echo "$*" | tee -a "$MISSING" >&2; }
threads=${SLURM_CPUS_PER_TASK:-2}
part() { case " $PARTS " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
md5_of() { md5sum < "$1" | cut -d' ' -f1; }
kill_tree() { # kill_tree PID: end a process and what it started
  local child
  for child in $(pgrep -P "$1" 2> /dev/null || true); do kill_tree "$child"; done
  kill -TERM "$1" 2> /dev/null || true
}
limited_calls=0
limited() { # limited SECONDS COMMAND...: run COMMAND (a shell function too). It is ended, with status
  # 124, after SECONDS or at the deadline of the job, whichever comes first; status 125: not started.
  local seconds=$1 left pid watchdog flag status=0
  shift
  left=$((DEADLINE - $(date +%s)))
  if [ "$left" -le 0 ]; then return 125; fi
  if [ "$left" -lt "$seconds" ]; then seconds=$left; fi
  (
    trap - EXIT  # the scratch directory is handled by the job itself, not by this background shell
    "$@"
  ) &
  pid=$!
  limited_calls=$((limited_calls + 1))
  flag=$WORK/limit.$BASHPID.$limited_calls.$pid  # written by the watchdog when it ends the command
  (
    trap - EXIT
    sleep "$seconds"
    : > "$flag"
    kill_tree "$pid"
  ) > /dev/null 2>&1 &
  watchdog=$!
  wait "$pid" || status=$?
  kill_tree "$watchdog"
  wait "$watchdog" 2> /dev/null || true
  if [ -e "$flag" ]; then return 124; fi
  return "$status"
}
stopped() { # stopped STATUS: words for the status of a limited command
  case $1 in
    124) echo "stopped at its time limit or at the deadline of the job" ;;
    125) echo "not started: the time of the job (BUDGET_SECONDS $BUDGET_SECONDS) was used" ;;
    *) echo "status $1" ;;
  esac
}

{
  echo "date: $(date '+%F %T %z')"
  echo "host: $(hostname)"
  echo "scripts: $HERE, commit $(git -C "$HERE" rev-parse HEAD 2> /dev/null || echo unknown)"
  echo "repository: $REPO, commit $(git -C "$REPO" rev-parse HEAD 2> /dev/null || echo unknown)"
  echo "python3: $(python3 --version 2>&1)"
  echo "minimap2: $(run minimap2 minimap2 --version 2>&1 | tail -n 1)"
  echo "threads: $threads"
  echo "parts: $PARTS"
  echo "V2: $V2"
  echo "release: $RELEASE, $(stat -c %s "$RELEASE") bytes, md5 $(md5_of "$RELEASE")"
  if [ -n "$ARTEFACTS" ]; then echo "artefacts: $ARTEFACTS, md5 $(md5_of "$ARTEFACTS")"; fi
  if [ -n "$REGIONS" ]; then echo "regions: $REGIONS, md5 $(md5_of "$REGIONS")"; fi
  echo "limits: MAX_SELF $MAX_SELF, MAX_CG $MAX_CG, REGION_TOP $REGION_TOP, ARTEFACT_FLANK $ARTEFACT_FLANK, REGION_FLANK $REGION_FLANK"
  echo "seconds: MAX_PLACE_SECONDS $MAX_PLACE_SECONDS, MAX_SELF_SECONDS $MAX_SELF_SECONDS, MAX_LOG_SECONDS $MAX_LOG_SECONDS, BUDGET_SECONDS $BUDGET_SECONDS"
} > "$OUT/versions.txt"

log "Run directories and raw contig files"
runs=()      # names of the run directories of WP2
for d in "$V2"/WP2/*/; do
  if [ ! -d "$d" ]; then missing "MISSING: no directory in $V2/WP2/"; break; fi
  label=$(basename "$d")
  case $label in raw_snapshots|merge_only) continue ;; esac
  runs+=("$label")
done
run_of() { # run_of SNAPSHOT_FOLDER: the run directory whose name ends the folder name, before its last suffix
  # (the longest such name); if there is none, the folder name without its last suffix
  local folder=$1 r best=
  for r in ${runs[@]+"${runs[@]}"}; do
    case $folder in
      "$r".*|*_"$r".*|"$r"|*_"$r") if [ "${#r}" -gt "${#best}" ]; then best=$r; fi ;;
    esac
  done
  echo "${best:-${folder%.*}}"
}
labels=()    # snapshot folders, in the order of the glob
fastas=()    # their raw contig files
snap_runs=() # the run of each
printf 'kind\tlabel\trun\tpath\tbytes\n' > "$OUT/inputs.tsv"
printf 'release\trelease\tNA\t%s\t%s\n' "$RELEASE" "$(stat -c %s "$RELEASE")" >> "$OUT/inputs.tsv"
for f in "$V2"/WP2/raw_snapshots/*/run/assembly_raw_*.fasta; do
  if [ ! -e "$f" ]; then missing "MISSING: no raw contig file in $V2/WP2/raw_snapshots/*/run/"; break; fi
  label=$(basename "$(dirname "$(dirname "$f")")")
  r=$(run_of "$label")
  labels+=("$label")
  fastas+=("$f")
  snap_runs+=("$r")
  printf 'raw_contigs\t%s\t%s\t%s\t%s\n' "$label" "$r" "$f" "$(stat -c %s "$f")" >> "$OUT/inputs.tsv"
done
for r in ${runs[@]+"${runs[@]}"}; do
  a=$V2/WP2/$r/log_extended.tar.gz
  if [ -s "$a" ]; then printf 'logs\t%s\t%s\t%s\t%s\n' "$r" "$r" "$a" "$(stat -c %s "$a")" >> "$OUT/inputs.tsv"; fi
done

log "Tables of the sequences: the release and ${#fastas[@]} raw contig files"
mkdir -p "$OUT/contigs"
named=("release=$RELEASE")
for i in ${labels[@]+"${!labels[@]}"}; do named+=("snapshot:${labels[$i]}=${fastas[$i]}"); done
python3 "$TABLE" "$OUT/contigs/files.tsv" "$OUT/contigs/contigs.tsv" "${named[@]}" ||
  missing "FAILED or incomplete: fasta_table.py (see the job log)"

log_pids=()
log_runs=()
if part C; then
  log "C. Per-seed logs, up to $LOG_JOBS archives at a time, in the background"
  mkdir -p "$OUT/logs"
  windows=()
  if [ -n "$ARTEFACTS" ] || [ -n "$REGIONS" ]; then
    opts=()
    if [ -n "$ARTEFACTS" ]; then opts+=(--artefacts "$ARTEFACTS"); fi
    if [ -n "$REGIONS" ]; then opts+=(--regions "$REGIONS"); fi
    if python3 "$HERE/windows.py" "$OUT/logs/windows.tsv" "${opts[@]}" --region-top "$REGION_TOP" \
         --artefact-flank "$ARTEFACT_FLANK" --region-flank "$REGION_FLANK" 2> "$OUT/logs/windows.log"; then
      windows=(--windows "$OUT/logs/windows.tsv")
    else
      missing "FAILED: windows.py (logs/windows.log): no whole lines of the logs are kept"
    fi
    sed 's/^/  /' "$OUT/logs/windows.log"
  fi
  started=0
  for r in ${runs[@]+"${runs[@]}"}; do
    archive=$V2/WP2/$r/log_extended.tar.gz
    if [ ! -s "$archive" ]; then missing "NO LOGS: $archive is missing or empty"; continue; fi
    contigs=()
    for i in ${labels[@]+"${!labels[@]}"}; do
      if [ "${snap_runs[$i]}" = "$r" ]; then
        if [ "${#contigs[@]}" -eq 0 ]; then contigs=(--contigs "${fastas[$i]}")
        else missing "SEVERAL raw contig files for the run $r: the steps are located in the first, ${contigs[1]}"; fi
      fi
    done
    if [ "${#contigs[@]}" -eq 0 ]; then missing "NO raw contig file for the run $r: its steps are not located"; fi
    if [ "$started" -ge "$LOG_JOBS" ]; then wait -n || true; fi  # the status of each is read below
    mkdir -p "$OUT/logs/$r"
    (
      trap - EXIT  # the scratch directory is handled by the job itself, not by this background shell
      status=0
      limited "$MAX_LOG_SECONDS" python3 "$HERE/log_steps.py" "$archive" "$OUT/logs/$r" ${contigs[@]+"${contigs[@]}"} \
        ${windows[@]+"${windows[@]}"} --run "$r" > "$OUT/logs/$r/log_steps.log" 2>&1 || status=$?
      echo "$status" > "$WORK/log_steps.$r.status"
    ) &
    log_pids+=("$!")
    log_runs+=("$r")
    started=$((started + 1))
  done
  if [ "${#windows[@]}" -gt 0 ]; then
    # windows of runs that have no log archive here
    while IFS=$'\t' read -r id origin r contig _; do
      if [ "$id" = id ]; then continue; fi
      if [ ! -s "$V2/WP2/$r/log_extended.tar.gz" ]; then missing "NO LOGS for the window $id ($origin, run $r, contig $contig)"; fi
    done < "$OUT/logs/windows.tsv"
  fi
fi

if part A; then
  log "A. Raw contigs on the release"
  mkdir -p "$OUT/placements" "$OUT/alignments_cg"
  status=0
  limited "$MAX_PLACE_SECONDS" run minimap2 minimap2 -x asm5 -t "$threads" -d "$WORK/release.asm5.mmi" "$RELEASE" \
    > "$WORK/index.log" 2>&1 || status=$?
  if [ "$status" -eq 0 ]; then
    for i in ${labels[@]+"${!labels[@]}"}; do
      label=${labels[$i]}
      log "  $label"
      status=0
      limited "$MAX_PLACE_SECONDS" run minimap2 minimap2 -cx asm5 --eqx --secondary=no -t "$threads" "$WORK/release.asm5.mmi" \
        "${fastas[$i]}" > "$WORK/$label.paf" 2> "$OUT/placements/$label.minimap2.log" || status=$?
      if [ "$status" -eq 0 ]; then
        python3 "$HERE/paf_table.py" "$WORK/$label.paf" "${fastas[$i]}" "$RELEASE" "$OUT/placements/$label" --gzip --bins 10000 \
          2> "$OUT/placements/$label.paf_table.log" || missing "FAILED: paf_table.py for $label (placements/$label.paf_table.log)"
        gzip -c "$WORK/$label.paf" > "$OUT/alignments_cg/$label.paf.gz"
      else
        missing "FAILED: minimap2 for $label: $(stopped "$status") (placements/$label.minimap2.log)"
      fi
    done
  else
    missing "FAILED: minimap2 index of the release: $(stopped "$status"): $(tail -n 2 "$WORK/index.log" | tr '\n' ' ')"
  fi
fi

self_alignment() { # the release against itself, read by paf_table.py; the status of both in $WORK/self.status
  set +e
  run minimap2 minimap2 -cx asm20 -X --eqx -m 400 -s 800 -t "$threads" "$RELEASE" "$RELEASE" 2> "$OUT/self/minimap2.log" |
    python3 "$HERE/paf_table.py" - "$RELEASE" "$RELEASE" "$OUT/self/self" --gzip --min-columns 1000 --identical 1000 \
      --bins 10000 --max-alignments "$MAX_SELF" --keep-paf "$OUT/self/self.paf.gz" 2> "$OUT/self/paf_table.log"
  echo "${PIPESTATUS[*]}" > "$WORK/self.status"
}
if part B; then
  log "B. The release aligned to itself"
  mkdir -p "$OUT/self"
  status=0
  limited "$MAX_SELF_SECONDS" self_alignment || status=$?
  statuses=(NA NA)
  if [ -s "$WORK/self.status" ]; then read -r -a statuses < "$WORK/self.status"; fi
  if [ "$status" -ne 0 ]; then
    missing "FAILED or incomplete: the self-alignment: $(stopped "$status") (self/minimap2.log, self/paf_table.log)"
  elif [ "${statuses[1]:-NA}" = 3 ]; then
    missing "INCOMPLETE: the self-alignment was stopped after $MAX_SELF alignments (MAX_SELF)"
  elif [ "${statuses[1]:-NA}" != 0 ]; then
    missing "FAILED: paf_table.py for the self-alignment, status ${statuses[1]:-NA} (self/paf_table.log)"
  elif [ "${statuses[0]}" != 0 ]; then
    missing "FAILED: minimap2 for the self-alignment, status ${statuses[0]} (self/minimap2.log)"
  fi
fi

if part C; then
  log "C. Waiting for the per-seed logs"
  wait ${log_pids[@]+"${log_pids[@]}"} || true
  for r in ${log_runs[@]+"${log_runs[@]}"}; do
    status=$(cat "$WORK/log_steps.$r.status" 2> /dev/null || echo "not written")
    if [ "$status" != 0 ]; then missing "FAILED or incomplete: log_steps.py for the run $r: $(stopped "$status") (logs/$r/log_steps.log)"; fi
    log "  $r: $(tail -n 1 "$OUT/logs/$r/log_steps.log" 2> /dev/null || true)"
  done
fi

log "Archive"
if [ ! -s "$MISSING" ]; then echo "Nothing missing." > "$MISSING"; fi
exclude=(--exclude='*.fasta' --exclude="$NAME/self/self.paf.gz")
if [ -d "$OUT/alignments_cg" ]; then
  cg=0
  for f in "$OUT"/alignments_cg/*.paf.gz; do
    if [ -e "$f" ]; then cg=$((cg + $(stat -c %s "$f"))); fi
  done
  if [ "$cg" -gt "$MAX_CG" ]; then
    echo "LEFT OUT of the archive: alignments_cg/ ($cg bytes, over MAX_CG $MAX_CG); it is in $WORKDIR/$NAME/" >> "$MISSING"
    exclude+=(--exclude="$NAME/alignments_cg")
  fi
fi
tar -C "$SCRATCH" "${exclude[@]}" -czf "$SCRATCH/$NAME.tar.gz" "$NAME"
# shellcheck disable=SC2034
COPY_BACK=("$NAME" "$NAME.tar.gz")
log "Done: $(stat -c %s "$SCRATCH/$NAME.tar.gz") bytes in $NAME.tar.gz. Missing, failed or left out:"
cat "$MISSING"
