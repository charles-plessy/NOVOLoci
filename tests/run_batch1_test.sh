#!/bin/bash
# Test of batch1/ with stand-ins: a small AMA-15_v2 tree (make_tree.py), a stand-in for the
# assembly repository's config.sh (stub_repo/) and for ssh, scp, sbatch and sacct (bin/), which
# run everything here. Checks the archive with check_batch1.py, that the scratch directory is
# deleted, and that a second run with the same NAME is refused.
# Usage: run_batch1_test.sh OUTDIR   (OUTDIR must not exist; bash, GNU tar, python3)
set -euo pipefail
OUT=$1
HERE=$(cd "$(dirname "$0")" && pwd)
if [ -e "$OUT" ]; then echo "$OUT exists" >&2; exit 1; fi
mkdir -p "$OUT/home"
OUT=$(cd "$OUT" && pwd)
python3 --version
python3 "$HERE/make_tree.py" "$OUT/v2" "$OUT/home"
export PATH=$HERE/bin:$PATH HOME=$OUT/home TEST_SCRATCH_ROOT=$OUT/scratch MAX_COPY=100000
V2=$OUT/v2 REPO=$HERE/stub_repo JOBS=111,222 bash "$HERE/../batch1/submit.sh"
echo "== job log"
cat "$OUT/home/AMA15_DIAG_batch1_4242.out"
echo "== job status: $(cat "$OUT/home/AMA15_DIAG_batch1_4242.status")"
python3 "$HERE/check_batch1.py" "$OUT/v2/diagnosis/batch1.tar.gz"
if [ -z "$(ls -A "$OUT/scratch")" ]; then echo "ok: scratch directory deleted"; else echo "FAILED: scratch left"; exit 1; fi
if V2=$OUT/v2 REPO=$HERE/stub_repo JOBS=111,222 bash "$HERE/../batch1/submit.sh" 2> "$OUT/second.err"; then
  echo "FAILED: a second run with the same NAME was accepted"; exit 1
else
  echo "ok: second run refused: $(cat "$OUT/second.err")"
fi
if V2=$OUT/v2 REPO=$HERE/stub_repo JOBS="111 222" bash "$HERE/../batch1/submit.sh" other 2> "$OUT/third.err"; then
  echo "FAILED: malformed JOBS accepted"; exit 1
else
  echo "ok: malformed JOBS refused: $(cat "$OUT/third.err")"
fi
if REPO=$HERE/stub_repo JOBS=111 bash "$HERE/../batch1/submit.sh" other 2> "$OUT/fourth.err"; then
  echo "FAILED: a run without V2 was accepted"; exit 1
else
  echo "ok: run without V2 refused: $(tail -n 1 "$OUT/fourth.err")"
fi
