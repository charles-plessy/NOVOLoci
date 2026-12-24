#!/bin/bash
# Test of batch2/ with stand-ins: a small release and raw contigs with known differences, per-seed
# logs whose steps add known stretches of a contig (make_tree2.py), a stand-in for the assembly
# repository's config.sh (stub_repo/) and for ssh, scp and sbatch (bin/), which run everything
# here. minimap2 itself runs (from the PATH). Checks the archive with check_batch2.py, that the
# scratch directory is deleted, that the limits of size and time are reported, and that wrong
# requests are refused before a job is submitted. Before that, check_paf_table.py checks
# paf_table.py on alignments written by hand.
# Usage: run_batch2_test.sh OUTDIR     (OUTDIR must not exist)
# On the PATH: bash, git, python3, GNU tar, minimap2.
set -euo pipefail
OUT=$1
HERE=$(cd "$(dirname "$0")" && pwd)
if [ -e "$OUT" ]; then echo "$OUT exists" >&2; exit 1; fi
mkdir -p "$OUT/home"
OUT=$(cd "$OUT" && pwd)
python3 --version
minimap2 --version
python3 "$HERE/check_paf_table.py" "$OUT/paf_table"
python3 "$HERE/make_tree2.py" "$OUT/v2" "$OUT/tables"
export PATH=$HERE/bin:$PATH HOME=$OUT/home TEST_SCRATCH_ROOT=$OUT/scratch
RELEASE=$OUT/v2/release/diploid.fasta
request() {
  V2=$OUT/v2 REPO=$HERE/stub_repo RELEASE=$RELEASE RELEASE_MD5=$OUT/tables/release.md5 ARTEFACTS=$OUT/tables/artefacts.tsv \
    REGIONS=$OUT/tables/regions.tsv ARTEFACT_FLANK=1000 REGION_FLANK=500 REGION_TOP=1 bash "$HERE/../batch2/submit.sh" "$@"
}
request
echo "== job log"
cat "$OUT/home/AMA15_DIAG_batch2_4242.out"
echo "== job status: $(cat "$OUT/home/AMA15_DIAG_batch2_4242.status")"
python3 "$HERE/check_batch2.py" "$OUT/v2/diagnosis/batch2.tar.gz" "$OUT/tables/expected.json"
if [ -z "$(ls -A "$OUT/scratch")" ]; then echo "ok: scratch directory deleted"; else echo "FAILED: scratch left"; exit 1; fi
if [ -n "$(ls "$OUT/v2/diagnosis/batch2/alignments_cg/")" ] && [ -s "$OUT/v2/diagnosis/batch2/self/self.paf.gz" ] &&
   [ ! -e "$OUT/v2/diagnosis/batch2/work" ]; then
  echo "ok: the results directory holds the alignments, those of the release to itself too, and not the work files"
else
  echo "FAILED: results directory"; exit 1
fi

echo "== limits: one alignment of the release to itself, and alignments too large for the archive"
MAX_SELF=1 MAX_CG=100 PARTS="A B" request limits
tar -xzOf "$OUT/v2/diagnosis/limits.tar.gz" limits/MISSING.txt > "$OUT/limits_missing.txt"
cat "$OUT/limits_missing.txt"
if grep -q '^INCOMPLETE: the self-alignment was stopped after 1 alignments' "$OUT/limits_missing.txt" &&
   grep -q '^LEFT OUT of the archive: alignments_cg/' "$OUT/limits_missing.txt"; then
  echo "ok: both limits are reported (job status $(cat "$OUT/home/AMA15_DIAG_limits_4242.status"))"
else
  echo "FAILED: a limit is not reported"; exit 1
fi
listing=$(tar -tzf "$OUT/v2/diagnosis/limits.tar.gz")
if grep -q 'alignments_cg' <<< "$listing" || grep -q '^limits/logs/' <<< "$listing"; then
  echo "FAILED: the archive holds alignments_cg/ or logs/"; exit 1
elif [ -n "$(ls "$OUT/v2/diagnosis/limits/alignments_cg/")" ] && grep -q '^limits/placements/' <<< "$listing"; then
  echo "ok: alignments_cg/ is in the results directory and not in the archive; no logs/ without part C"
else
  echo "FAILED: alignments_cg/ is not in the results directory, or placements/ is not in the archive"; exit 1
fi
if [ "$(zcat "$OUT/v2/diagnosis/limits/self/self.alignments.tsv.gz" | wc -l)" -eq 2 ]; then echo "ok: one alignment kept"
else echo "FAILED: more than one alignment kept"; exit 1; fi

echo "== part C alone, without the tables of places"
V2=$OUT/v2 REPO=$HERE/stub_repo RELEASE=$RELEASE PARTS=C bash "$HERE/../batch2/submit.sh" logs_only
listing=$(tar -tzf "$OUT/v2/diagnosis/logs_only.tar.gz")
if grep -q '^logs_only/logs/runA/steps.tsv.gz$' <<< "$listing" && ! grep -q 'windows\|placements\|self/\|alignments_cg' <<< "$listing"; then
  echo "ok: the tables of the steps, and no window, placement or self-alignment"
else
  echo "FAILED: part C alone"; echo "$listing"; exit 1
fi
if [ -z "$(ls -A "$OUT/scratch")" ]; then echo "ok: scratch directory deleted"; else echo "FAILED: scratch left"; exit 1; fi

echo "== time limits: a minimap2 that does not end (2 s for each command), then a job whose time is used"
before=$(date +%s)
PATH=$HERE/bin_slow:$PATH MAX_PLACE_SECONDS=2 MAX_SELF_SECONDS=2 PARTS="A B" request slow
tar -xzOf "$OUT/v2/diagnosis/slow.tar.gz" slow/MISSING.txt > "$OUT/slow_missing.txt"
cat "$OUT/slow_missing.txt"
if grep -q '^FAILED: minimap2 index of the release: stopped at its time limit' "$OUT/slow_missing.txt" &&
   grep -q '^FAILED or incomplete: the self-alignment: stopped at its time limit' "$OUT/slow_missing.txt" &&
   [ "$(($(date +%s) - before))" -lt 30 ] && [ "$(cat "$OUT/home/AMA15_DIAG_slow_4242.status")" = 0 ]; then
  echo "ok: both commands were stopped and reported, and the job ended with status 0 after $(($(date +%s) - before)) s"
else
  echo "FAILED: time limits"; exit 1
fi
sleep 1
if pgrep -f "bin_slow/minimap2" > /dev/null || pgrep -f "sleep 120" > /dev/null; then
  echo "FAILED: a process of the stopped commands is left"; exit 1
else
  echo "ok: no process of the stopped commands is left"
fi
BUDGET_SECONDS=0 request late
tar -xzOf "$OUT/v2/diagnosis/late.tar.gz" late/MISSING.txt > "$OUT/late_missing.txt"
cat "$OUT/late_missing.txt"
if [ "$(grep -c 'not started: the time of the job (BUDGET_SECONDS 0) was used' "$OUT/late_missing.txt")" -eq 3 ] &&
   [ "$(cat "$OUT/home/AMA15_DIAG_late_4242.status")" = 0 ]; then
  echo "ok: after the deadline nothing starts, the three parts say so, and the job ends with status 0"
else
  echo "FAILED: deadline"; exit 1
fi
if [ -z "$(ls -A "$OUT/scratch")" ]; then echo "ok: scratch directory deleted"; else echo "FAILED: scratch left"; exit 1; fi

echo "== requests that must be refused"
refused() { # refused WHAT COMMAND...: COMMAND must fail and leave no results named "other"
  local what=$1
  shift
  if "$@" 2> "$OUT/refused.err"; then echo "FAILED: $what was accepted"; exit 1; fi
  echo "ok: $what refused: $(tr '\n' ' ' < "$OUT/refused.err")"
}
refused "a second run with the same NAME" request
PARTS="A,B" refused "malformed PARTS" request other
MAX_SELF=many refused "a limit that is no number" request other
printf '%s  diploid.fasta\n' 00000000000000000000000000000000 > "$OUT/tables/wrong.md5"
refused "a release with another MD5 sum" env V2="$OUT/v2" REPO="$HERE/stub_repo" RELEASE="$RELEASE" RELEASE_MD5="$OUT/tables/wrong.md5" bash "$HERE/../batch2/submit.sh" other
printf 'version https://git-lfs.github.com/spec/v1\noid sha256:0000\nsize 123456789\n' > "$OUT/tables/pointer.fa"
refused "a Git LFS pointer as release" env V2="$OUT/v2" REPO="$HERE/stub_repo" RELEASE="$OUT/tables/pointer.fa" bash "$HERE/../batch2/submit.sh" other
printf 'id\trun\tcontig\n' > "$OUT/tables/short.tsv"
refused "a table of places without its columns" env V2="$OUT/v2" REPO="$HERE/stub_repo" RELEASE="$RELEASE" ARTEFACTS="$OUT/tables/short.tsv" bash "$HERE/../batch2/submit.sh" other
refused "a missing V2" env V2="$OUT/none" REPO="$HERE/stub_repo" RELEASE="$RELEASE" bash "$HERE/../batch2/submit.sh" other
if [ -e "$OUT/v2/diagnosis/other" ] || [ -e "$OUT/v2/diagnosis/other.tar.gz" ]; then
  echo "FAILED: a refused request left results"; exit 1
else
  echo "ok: the refused requests wrote nothing"
fi
