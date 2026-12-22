#!/bin/bash
# Test of batch1b/ with stand-ins: a small raw assembly with known pairs of contigs
# (make_contigs.py), an earlier merge-only run made here with the unchanged script of the fork, a
# stand-in for the assembly repository's config.sh (stub_repo/) and for ssh, scp, sbatch and
# singularity (bin/), which run everything here. NOVOLoci's merging step itself runs, five times
# (once unchanged, then once for each bar), about half a minute each on two cores.
# Checks the archive with check_batch1b.py, that the scratch directory is deleted, that a bar which
# reaches its time limit is stopped and reported while the job goes on, and that wrong requests are
# refused before a job is submitted.
# Usage: NOVOLOCI_FORK=/path/to/NOVOLoci run_batch1b_test.sh OUTDIR
#   NOVOLOCI_FORK: a clone of https://github.com/charles-plessy/NOVOLoci that holds commit 2ea2ebb
#   (branch merge-only). OUTDIR must not exist.
# On the PATH: bash, git, python3, GNU tar, perl with the modules that NOVOLoci 1.0 loads (MCE and
# Parallel::ForkManager among them), the programs that its merging step calls (blastn, makeblastdb,
# kalign), and minimap2.
set -euo pipefail
OUT=$1
HERE=$(cd "$(dirname "$0")" && pwd)
: "${NOVOLOCI_FORK:?Set NOVOLOCI_FORK to a clone of the NOVOLoci fork (usage at the top of this script)}"
COMMIT=2ea2ebb8292ea0c9e2b457ff011a1aca129e8897
if [ -e "$OUT" ]; then echo "$OUT exists" >&2; exit 1; fi
mkdir -p "$OUT/home" "$OUT/earlier/TMP"
OUT=$(cd "$OUT" && pwd)
NOVOLOCI_FORK=$(cd "$NOVOLOCI_FORK" && pwd)
RUN=$OUT/v2/WP2/raw_snapshots/AMA15_WP2_novoloci_runA.AAAAAA/run
MERGED=$OUT/v2/WP2/merge_only/m1
mkdir -p "$RUN" "$MERGED"
RAW=$RUN/assembly_raw_AMA15_runA.fasta
python3 --version
python3 "$HERE/make_contigs.py" "$RAW"

echo "== earlier merge-only run: the unchanged script of commit ${COMMIT:0:7}"
git -C "$NOVOLOCI_FORK" show "$COMMIT:NOVOLoci1.0.pl" > "$OUT/earlier/NOVOLoci1.0.pl"
cp "$RAW" "$OUT/earlier/input_raw.fasta"
cat > "$MERGED/AMA15_merge_m1.config" <<CFG
Project:
-----------------------
Project name          = AMA15_merge_m1
Assembly length       = WG
Save assembled reads  =
Seed Input            =
Genome size           = 0.0034
Ploidy                = 1
Circular              =
Threads               = 2
Output path           = $OUT/earlier/
TMP path              = $OUT/earlier/TMP/

Nanopore reads:
-----------------------
Nanopore reads        =
Local DB and NP reads =
Sequencing depth NP   =
R10                   = no
Min read length NP    =

PacBio reads:
-----------------------
PacBio reads          =
Local DB and PB reads =
Sequencing depth PB   =
Min read length PB    =
CFG
perl "$OUT/earlier/NOVOLoci1.0.pl" -c "$MERGED/AMA15_merge_m1.config" --merge-only "$OUT/earlier/input_raw.fasta" \
  > "$MERGED/novoloci.out" 2> "$MERGED/novoloci.err"
cp "$OUT/earlier/assembly_final_AMA15_merge_m1.fasta" "$OUT/earlier/log_AMA15_merge_m1.txt" "$MERGED/"
echo "input sha256 $(sha256sum < "$RAW" | cut -d' ' -f1)" > "$MERGED/versions.txt"
echo "stand-in for the NOVOLoci image" > "$OUT/stand_in.sif"

export PATH=$HERE/bin:$PATH HOME=$OUT/home TEST_SCRATCH_ROOT=$OUT/scratch TEST_NOVOLOCI_SIF=$OUT/stand_in.sif NOVOLOCI_FORK
request() { V2=$OUT/v2 REPO=$HERE/stub_repo RAW=$RAW MERGED=$MERGED bash "$HERE/../batch1b/submit.sh" "$@"; }
request
echo "== job log"
cat "$OUT/home/AMA15_DIAG_batch1b_4242.out"
echo "== job status: $(cat "$OUT/home/AMA15_DIAG_batch1b_4242.status")"
python3 "$HERE/check_batch1b.py" "$OUT/v2/diagnosis/batch1b.tar.gz"
if [ -z "$(ls -A "$OUT/scratch")" ]; then echo "ok: scratch directory deleted"; else echo "FAILED: scratch left"; exit 1; fi
echo "== a bar that reaches its time limit (2 s), and an earlier run made from another input"
echo "input sha256 0000" > "$MERGED/versions.txt"
MAX_SECONDS=2 BARS="0.006:99.9" request stopped
tar -xzOf "$OUT/v2/diagnosis/stopped.tar.gz" stopped/MISSING.txt > "$OUT/stopped_missing.txt"
cat "$OUT/stopped_missing.txt"
if grep -q -E '^FAILED: bar 0.006: NOVOLoci ended with status (124|137) ' "$OUT/stopped_missing.txt" &&
   grep -q '^MISSING: final contigs of bar 0.006' "$OUT/stopped_missing.txt"; then
  echo "ok: the stopped bar is reported and the job went on (status $(cat "$OUT/home/AMA15_DIAG_stopped_4242.status"))"
else
  echo "FAILED: the stopped bar is not reported"; exit 1
fi
if grep -q '^DIFFERENT INPUT: ' "$OUT/stopped_missing.txt"; then echo "ok: the other input of the earlier run is reported"
else echo "FAILED: the other input of the earlier run is not reported"; exit 1; fi
if [ -z "$(ls -A "$OUT/scratch")" ]; then echo "ok: scratch directory deleted"; else echo "FAILED: scratch left"; exit 1; fi
sleep 1
if command -v pgrep > /dev/null && pgrep -f "$OUT/scratch/" > /dev/null; then
  echo "FAILED: a process of the stopped run is left"; exit 1
else
  echo "ok: no process of the stopped run is left"
fi
if request 2> "$OUT/second.err"; then
  echo "FAILED: a second run with the same NAME was accepted"; exit 1
else
  echo "ok: second run refused: $(cat "$OUT/second.err")"
fi
if BARS="0.006 0.03" request other 2> "$OUT/third.err"; then
  echo "FAILED: BARS without identities accepted"; exit 1
else
  echo "ok: malformed BARS refused: $(cat "$OUT/third.err")"
fi
if V2=$OUT/v2 REPO=$HERE/stub_repo RAW=$RAW MERGED=$OUT/v2/WP2/merge_only/none bash "$HERE/../batch1b/submit.sh" other 2> "$OUT/fourth.err"; then
  echo "FAILED: a missing MERGED directory was accepted"; exit 1
else
  echo "ok: missing MERGED refused: $(cat "$OUT/fourth.err")"
fi
# another script than the one the patches were made for: the tag NOVOLoci1.0 itself
if NOVOLOCI_MERGE_ONLY_COMMIT=0ea0c9e request other 2> "$OUT/fifth.err"; then
  echo "FAILED: a script with another SHA-256 was accepted"; exit 1
else
  echo "ok: other script refused: $(tr '\n' ' ' < "$OUT/fifth.err")"
fi
if [ -e "$OUT/v2/diagnosis/other" ] || [ -e "$OUT/v2/diagnosis/other.tar.gz" ]; then
  echo "FAILED: a refused request left results"; exit 1
else
  echo "ok: the refused requests wrote nothing"
fi
