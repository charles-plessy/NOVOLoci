# Functions of the jobs of this folder, sourced by them and by submit.sh.
# shellcheck shell=bash disable=SC2034  # variables used by the scripts that source this file

# The patched NOVOLoci: this commit of the branch reads-from-blastdb of the repository that holds this branch too.
NOVOLOCI_COMMIT=4723d1165dfe30dd96b2b0038332f655760257a7

log() { echo "[$(date '+%F %T')] $*"; }

sha256() { sha256sum < "$1" | cut -d' ' -f1; }

load_settings() {  # load_settings RESULTS: the settings that submit.sh wrote there, and the names made from them
  RESULTS=$1
  # shellcheck disable=SC1091
  source "$RESULTS/settings.sh"
  INDEX=$RESULTS/index_min$MIN_LEN
}

load_singularity() { command -v singularity > /dev/null || ml singularity; }

in_image() {  # in_image COMMAND...: run COMMAND with the programs of the image
  singularity exec --bind /bucket,/flash "$IMAGE" "$@"
}

check_image() {  # the image is the one of the settings
  if [ ! -s "$IMAGE" ] || [ "$(sha256 "$IMAGE")" != "$IMAGE_SHA256" ]; then
    echo "$IMAGE is missing, or its SHA-256 is not $IMAGE_SHA256 ($RESULTS/settings.sh)." >&2
    return 1
  fi
}

to_bucket() {  # to_bucket FOLDER FILE...: copy to a folder of Bucket, made if missing (through the login node: compute nodes only read Bucket)
  local folder=$1
  shift
  ssh deigo mkdir -p "$folder" && scp -rpq "$@" "deigo:$folder/"
}

index_ok() {  # index_ok FOLDER: the index is complete and its files are as when it was made
  [ -s "$1/SHA256SUMS" ] && (cd "$1" && sha256sum --quiet -c SHA256SUMS)
}

same_index() {  # same_index FOLDER: a copy of the index of these settings, with the same files
  cmp -s "$INDEX/SHA256SUMS" "$1/SHA256SUMS" && index_ok "$1" 2> /dev/null
}

use_index() {  # sets USED_INDEX: the index on Bucket, or its copy on /flash if the settings say INDEX_ON_FLASH=yes
  local new
  if ! index_ok "$INDEX"; then
    echo "$INDEX is missing, incomplete or changed." >&2
    return 1
  fi
  USED_INDEX=$INDEX
  if [ "${INDEX_ON_FLASH:-no}" = yes ]; then
    USED_INDEX=$SCRATCH_DIR/$(basename "$INDEX")
    if ! same_index "$USED_INDEX"; then
      log "Copying the index to $USED_INDEX"
      new=$USED_INDEX.$SLURM_JOB_ID
      mkdir -p "$SCRATCH_DIR"
      rm -rf "$new"
      cp -R "$INDEX" "$new"
      if ! same_index "$new"; then echo "The copy in $new is wrong." >&2; return 1; fi
      # Another job may have copied it in the meantime
      if same_index "$USED_INDEX"; then rm -rf "$new"; else rm -rf "$USED_INDEX"; mv "$new" "$USED_INDEX"; fi
    fi
  fi
  log "Index: $USED_INDEX, checksums as when it was made"
}

check_seed() {  # the part SEED_RANGE of the sequence in SEED_FASTA can serve as seed; sets seed_from, seed_to, and seed_length, the length of the whole sequence
  seed_length=$(grep -v '^>' "$SEED_FASTA" | tr -cd 'A-Za-z' | wc -c)
  seed_from=${SEED_RANGE%-*}
  seed_to=${SEED_RANGE#*-}
  : "${seed_from:=1}" "${seed_to:=$seed_length}"
  if [ "$seed_to" -gt "$seed_length" ] || [ $((seed_to - seed_from + 1)) -lt 500 ]; then
    echo "The seed is bases $seed_from to $seed_to of the $seed_length of $SEED_FASTA. It needs 500 bases or more of this sequence, since NANOPlasty starts from a read that aligns with it over 350 bases or more." >&2
    return 1
  fi
}

contigs() {  # contigs FASTA: number of contigs, bases, N50, longest
  if [ ! -s "$1" ]; then echo "none"; return; fi
  awk '/^>/ { if (n) print n; n = 0; next } { n += length($0) } END { if (n) print n }' "$1" | sort -rn |
    awk '{ l[NR] = $1; t += $1 } END { for (i = 1; i <= NR; i++) { c += l[i]; if (c >= t / 2) break }
      printf "%d contigs, %d bases, N50 %d, longest %d\n", NR, t, l[i], l[1] }'
}

versions() {  # versions SCRIPT: what a job runs, for its records
  echo "job $SLURM_JOB_ID, $(date '+%F %T'), node $(hostname), $(nproc) CPUs: $(lscpu 2> /dev/null | sed -n 's/^Model name: *//p' | head -n 1)"
  echo "jobs: commit $(cat "$CODE/COMMIT")"
  echo "program: $(basename "$1"), SHA-256 $(sha256 "$1")"
  echo "image: $IMAGE, SHA-256 $IMAGE_SHA256"
  in_image sh -c 'perl -e "print \"Perl \$^V\\n\""; blastn -version | head -n 1; kalign --version 2>&1 | head -n 1' 2>&1 || true
}

job_memory() { bash "$CODE/job_memory.sh" 2>&1 || true; }

wait_for() {  # wait_for PID: waits until a program started in the background has ended, whatever signals arrive, and sets $status to its exit status
  local last
  status=0
  # wait returns 128 + N when a trapped signal N interrupts it: wait again while the program runs; once it has ended, wait gives its saved status
  # (127 where bash keeps none)
  wait "$1" || status=$?
  while [ "$status" -gt 128 ]; do
    if kill -0 "$1" 2> /dev/null; then status=0; wait "$1" || status=$?; continue; fi
    last=$status
    status=0
    wait "$1" || status=$?
    if [ "$status" -eq 127 ]; then status=$last; fi
    break
  done
  # A late INT of the MCE library (see the jobs) would stop the commands that copy the results
  trap '' INT
}

novoloci_config() {  # novoloci_config PROJECT OUTPUT_FOLDER READS INDEX: the configuration file
  cat <<CFG
Project:
-----------------------
Project name          = $1
Assembly length       = WG
Save assembled reads  =
Seed Input            =
Genome size           = $GENOME_SIZE
Ploidy                = $PLOIDY
Circular              =
Threads               = $CORES
Output path           = $2/
TMP path              = $2/TMP/

Nanopore reads:
-----------------------
Nanopore reads        = $3
Local DB and NP reads = $4
Sequencing depth NP   =
R10                   = $R10
Min read length NP    = $MIN_LEN

PacBio reads:
-----------------------
PacBio reads          =
Local DB and PB reads =
Sequencing depth PB   =
Min read length PB    =
CFG
}

nanoplasty_config() {  # nanoplasty_config PROJECT OUTPUT_FOLDER SEED INDEX: the configuration file
  cat <<CFG
Project:
-----------------------
Project name          = $1
Type                  = mito
Save assembled reads  =
Seed Input            = $3
Extend seed directly  =
Threads               = $CORES
Chloroplast sequence  =
Output path           = $2/

Nanopore reads:
-----------------------
Nanopore reads        =
Local DB and NP reads = $4
R10                   = $R10
Min read length NP    = $MIN_LEN
Use full dataset      = $FULL_DATASET

PacBio reads:
-----------------------
PacBio reads          =
Local DB and PB reads =
Min read length PB    =
Use full dataset      =
CFG
}
