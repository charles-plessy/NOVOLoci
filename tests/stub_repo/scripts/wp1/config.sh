# shellcheck shell=bash disable=SC2034
# Stand-in for scripts/wp1/config.sh of the assembly repository, for tests/run_batch1_test.sh and
# tests/run_batch1b_test.sh: the same interface (CLUSTER, log, start_scratch, finish_scratch; for
# batch 1b also SCRATCH_FS, NOVOLOCI_SIF, NOVOLOCI_FORK, NOVOLOCI_MERGE_ONLY_COMMIT,
# load_singularity, check_images, run), with the scratch root taken from TEST_SCRATCH_ROOT and the
# programs taken from the PATH instead of containers.
CLUSTER=deigo
SCRATCH_ROOT=${TEST_SCRATCH_ROOT:?Set TEST_SCRATCH_ROOT}
SCRATCH_FS=$SCRATCH_ROOT
NOVOLOCI_SIF=${TEST_NOVOLOCI_SIF:-}
NOVOLOCI_FORK=${NOVOLOCI_FORK:-}
NOVOLOCI_MERGE_ONLY_COMMIT=${NOVOLOCI_MERGE_ONLY_COMMIT:-2ea2ebb8292ea0c9e2b457ff011a1aca129e8897}
load_singularity() { command -v singularity > /dev/null; }
check_images() { :; }
run() { shift; "$@"; }  # run TOOL COMMAND...: here, COMMAND from the PATH
log() { echo "[$(date '+%F %T')] $*"; }
start_scratch() {
  mkdir -p "$SCRATCH_ROOT"
  SCRATCH=$(mktemp -d "$SCRATCH_ROOT/${SCRATCH_PREFIX:-TEST}_$1.XXXXXX")
  mkdir -p "$SCRATCH/tmp"
  export TMPDIR=$SCRATCH/tmp
  cd "$SCRATCH" || return 1
  trap finish_scratch EXIT
}
finish_scratch() {
  local status=$?
  if ssh "$CLUSTER" mkdir -p "$WORKDIR" &&
     scp -rpq "${COPY_BACK[@]/#/$SCRATCH/}" "$CLUSTER:$WORKDIR/"; then
    rm -rf "$SCRATCH"
    log "Results copied to $WORKDIR; $SCRATCH deleted."
  else
    echo "Copy to $WORKDIR failed; results are left in $SCRATCH (delete it when done)." >&2
  fi
  exit "$status"
}
