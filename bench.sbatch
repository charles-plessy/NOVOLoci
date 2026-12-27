#!/bin/bash -l
#SBATCH --job-name=bench
#SBATCH --partition=compute
#SBATCH --cpus-per-task=40
#SBATCH --mem=180G
#SBATCH --time=0-12:00:00
#SBATCH --output=%x_%j.out
# One job of the benchmark: runs of the published and of the patched program, one after the other. submit.sh submits the jobs.
#   sbatch bench.sbatch RESULTS demo
#   sbatch bench.sbatch RESULTS nanoplasty
#   sbatch bench.sbatch RESULTS genome published|patched REPEAT
# The programs work in a disk image (ext3, sparse, one file on /flash), since they write one file per read. If Singularity cannot use it, they
# work in a folder on /flash. The results go to RESULTS/runs/PART_<job ID>/.
set -euo pipefail
umask 002
RESULTS=$1 PART=$2 VERSION=${3:-} REPEAT=${4:-}
[[ $RESULTS =~ ^/bucket/([^/]+)/.+ ]] || { echo "Not a path in /bucket/UNIT/: $RESULTS" >&2; exit 1; }
UNIT=${BASH_REMATCH[1]}
CODE=$RESULTS/code
# shellcheck disable=SC1091
source "$RESULTS/settings.sh"
command -v singularity > /dev/null || ml singularity
log() { echo "[$(date '+%F %T')] $*"; }
mkdir -p "/flash/$UNIT/$(whoami)"
WORK=$(mktemp -d "/flash/$UNIT/$(whoami)/bench_$PART.XXXXXX"); chmod 775 "$WORK"
OUT=$WORK/${PART}${VERSION:+_$VERSION}${REPEAT:+_$REPEAT}_$SLURM_JOB_ID
finish() {
  trap '' INT
  ssh deigo mkdir -p "$RESULTS/runs" && scp -rpq "$OUT" "deigo:$RESULTS/runs/" && log "Results: $RESULTS/runs/$(basename "$OUT")"
  cd / && rm -rf "$WORK"
}
trap finish EXIT
trap ':' INT
mkdir -p "$OUT"
printf 'part\tversion\tthreads\trepeat\tstatus\tstopped\tseconds\tseconds_before_assembly\tsteps\treads_per_step\tsearch\talignment\tconsensus\tstep_total\tcontigs\tlengths\tmd5_sequences\tmd5_file\tmd5_logs\n' > "$OUT/runs.tsv"

disk=(--overlay "$WORK/disk.img")
export DISK=/bench SINGULARITYENV_DISK=/bench
if ! { singularity overlay create --size $((DISK_GB * 1024)) --sparse "$WORK/disk.img" &&
       singularity exec "${disk[@]}" "$IMAGE" mkdir -p /bench/test; }; then
  log "No disk image: the programs work in $WORK/disk"
  disk=() DISK=$WORK/disk SINGULARITYENV_DISK=$WORK/disk
  mkdir -p "$DISK"
fi
in_container() { singularity exec "${disk[@]}" --bind /bucket,/flash "$IMAGE" "$@"; }
disk_is_free() {  # a process of the previous run that still ends would keep the disk image in use
  for _ in $(seq 60); do in_container true 2> /dev/null && return; sleep 2; done
  log "The disk image is still in use"
}

{ echo "job $SLURM_JOB_ID, $(date '+%F %T'), node $(hostname), $(nproc) of $(getconf _NPROCESSORS_ONLN) processors, $(lscpu | sed -n 's/^Model name: *//p' | head -n 1), load $(cut -d' ' -f1 /proc/loadavg)"
  echo "disk: ${disk[*]:-$DISK}"
  in_container bash -c 'perl -e "print \"Perl \$^V\n\""; blastn -version | head -n 1; kalign --version 2>&1 | head -n 1' || true
  (cd "$CODE" && sha256sum programs/*/*.pl); } > "$OUT/versions.txt"

program() { echo "$CODE/programs/${1}_$2/$3"; }  # program novoloci|nanoplasty published|patched SCRIPT
novoloci_config() {  # novoloci_config PROJECT ASSEMBLY_LENGTH SEED GENOME_SIZE PLOIDY THREADS READS DEPTH R10 MIN_LEN
  cat <<CFG
Project:
-----------------------
Project name          = $1
Assembly length       = $2
Save assembled reads  =
Seed Input            = $3
Genome size           = $4
Ploidy                = $5
Circular              =
Threads               = $6
Output path           = @RUN@/
TMP path              = @RUN@/TMP/

Nanopore reads:
-----------------------
Nanopore reads        = $7
Local DB and NP reads =
Sequencing depth NP   = $8
R10                   = $9
Min read length NP    = ${10}

PacBio reads:
-----------------------
PacBio reads          =
Local DB and PB reads =
Sequencing depth PB   =
Min read length PB    =
CFG
}
nanoplasty_config() {  # nanoplasty_config PROJECT SEED THREADS READS R10 MIN_LEN
  cat <<CFG
Project:
-----------------------
Project name          = $1
Type                  = mito
Save assembled reads  =
Seed Input            = $2
Extend seed directly  =
Threads               = $3
Chloroplast sequence  =
Output path           = @RUN@/

Nanopore reads:
-----------------------
Nanopore reads        = $4
Local DB and NP reads =
R10                   = $5
Min read length NP    = $6
Use full dataset      = yes

PacBio reads:
-----------------------
PacBio reads          =
Local DB and PB reads =
Min read length PB    =
Use full dataset      =
CFG
}
one_run() {  # one_run VERSION THREADS REPEAT PROGRAM [SECONDS]: the configuration comes on standard input
  local name=${PART}_$1_t$2_r$3
  cat > "$OUT/$name.config.txt"
  disk_is_free
  log "$name starts"
  in_container bash "$CODE/one_run.sh" "$name" "$4" "$OUT/$name.config.txt" "$OUT" "$PART"$'\t'"$1"$'\t'"$2"$'\t'"$3" "${5:-}" < /dev/null || log "$name: failed"
  tail -n 1 "$OUT/runs.tsv" | cut -f 1-14
}
order() { if (($1 % 2)); then echo published patched; else echo patched published; fi; }  # the order changes at each repeat

case $PART in
demo)  # the demo of the NOVOLoci repository: targeted assembly with two haplotypes
  demo=$CODE/programs/novoloci_published/Demo
  for repeat in $(seq "$REPEATS"); do for threads in $DEMO_THREADS; do for version in $(order "$repeat"); do
    novoloci_config demo "$DEMO_LENGTH" "$demo/Seed_16p13.fasta" "" 2 "$threads" "$demo/16p13_filtered_reads.fasta.gz" 25 "" 5000 |
      one_run "$version" "$threads" "$repeat" "$(program novoloci "$version" NOVOLoci1.0.pl)" "$MAX_SECONDS"
  done; done; done ;;
nanoplasty)
  reads=$WORK/reads.fastq${NANOPLASTY_READS##*.fastq}; ln -s "$NANOPLASTY_READS" "$reads"  # a name without special characters
  cat "$reads" > /dev/null
  for repeat in $(seq "$REPEATS"); do for threads in $NANOPLASTY_THREADS; do for version in $(order "$repeat"); do
    nanoplasty_config mito "$CODE/seed.fasta" "$threads" "$reads" "$R10" "$MIN_LEN" |
      one_run "$version" "$threads" "$repeat" "$(program nanoplasty "$version" NANOPlasty0.7.pl)" "$MAX_SECONDS"
  done; done; done ;;
genome)  # a whole genome, stopped $GENOME_SECONDS seconds after the start of the assembly
  reads=$WORK/reads.fastq${NOVOLOCI_READS##*.fastq}; ln -s "$NOVOLOCI_READS" "$reads"
  novoloci_config genome WG "" "$GENOME_SIZE" 1 "$GENOME_THREADS" "$reads" "" "$R10" "$MIN_LEN" |
    one_run "$VERSION" "$GENOME_THREADS" "$REPEAT" "$(program novoloci "$VERSION" NOVOLoci1.0.pl)" "$GENOME_SECONDS" ;;
*) echo "Unknown part: $PART" >&2; exit 1 ;;
esac
log "Done"
