#!/bin/bash
# One run of a program, in the container.
#   one_run.sh NAME PROGRAM CONFIG OUT LABELS [SECONDS]
# CONFIG: configuration file, in which @RUN@ stands for the folder of the run, /bench/NAME ($DISK/NAME).
# LABELS: first columns of the line that is added to OUT/runs.tsv.
# SECONDS: the run is stopped so long after the start of the assembly, which is when the first extended log appears (the databases are ready then).
# OUT gets NAME.steps.tsv.gz (times of each step), NAME.logs.tar.gz, NAME.fasta (contigs), NAME.stdout.txt and NAME.stderr.txt.
set -uo pipefail
umask 002
NAME=$1 PROGRAM=$2 CONFIG=$3 OUT=$4 LABELS=$5 LIMIT=${6:-}
HERE=$(dirname "$(realpath "$0")")
RUN=${DISK:-/bench}/$NAME
rm -rf "$RUN"; mkdir -p "$RUN/TMP"
sed "s#@RUN@#$RUN#" "$CONFIG" > "$RUN/config.txt"
cd "$RUN" || exit 1
now() { date +%s.%N; }
start=$(now) assembly="" status=0 stopped=no
# A process group of its own: the MCE library of the programs sends signals to its whole group
setsid perl "$PROGRAM" -c "$RUN/config.txt" > "$RUN/stdout.txt" 2> "$RUN/stderr.txt" < /dev/null &
pid=$!
while kill -0 "$pid" 2> /dev/null; do
  if [ -z "$assembly" ] && { compgen -G 'log_extended_*' || compgen -G 'logs/log_extended_*'; } > /dev/null; then assembly=$(now); fi
  if [ -n "$assembly" ] && [ -n "$LIMIT" ] && awk -v a="$assembly" -v b="$(now)" -v l="$LIMIT" 'BEGIN {exit !(b - a >= l)}'; then
    stopped=yes
    kill -TERM -- "-$pid"; sleep 10; kill -KILL -- "-$pid" 2> /dev/null
    break
  fi
  sleep 0.5
done
wait "$pid" 2> /dev/null || status=$?
end=$(now)

perl "$HERE/steps.pl" "$RUN" > "$OUT/$NAME.steps.tsv"
plain=$(perl "$HERE/plain_logs.pl" "$RUN" | md5sum | cut -c1-8)
contigs=$(find . -maxdepth 1 -name 'assembly_final_*.fasta' | head -n 1)
number=0 lengths=NA file=NA sequences=NA
if [ "$stopped" = no ] && [ -n "$contigs" ] && [ -s "$contigs" ]; then
  one_line() { awk '/^>/ {if (s) print s; s = ""; next} {s = s $0} END {if (s) print s}' "$contigs"; }
  number=$(grep -c '^>' "$contigs")
  lengths=$(one_line | awk '{print length($0)}' | paste -sd, -)
  file=$(md5sum < "$contigs" | cut -c1-8)
  sequences=$(one_line | sort | md5sum | cut -c1-8)
  cp "$contigs" "$OUT/$NAME.fasta"
fi
means=$(awk -F '\t' 'NR > 1 {n++; r += $3; s += $4; a += $5; c += $7; t += $8} END {if (n) printf "%d\t%.1f\t%.3f\t%.3f\t%.3f\t%.3f", n, r/n, s/n, a/n, c/n, t/n; else printf "0\tNA\tNA\tNA\tNA\tNA"}' "$OUT/$NAME.steps.tsv")
gzip -f "$OUT/$NAME.steps.tsv"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$LABELS" "$status" "$stopped" \
  "$(awk -v a="$start" -v b="$end" 'BEGIN {printf "%.1f", b - a}')" \
  "$(awk -v a="$start" -v b="${assembly:-0}" 'BEGIN {if (b) printf "%.1f", b - a; else print "NA"}')" \
  "$means" "$number" "$lengths" "$sequences" "$file" "$plain" >> "$OUT/runs.tsv"
find . \( -name 'log*.txt' -o -name config.txt \) -not -path './BLAST_DB*' -not -path './tmp_seq*' -print0 | tar --null -T - -czf "$OUT/$NAME.logs.tar.gz"
cp stdout.txt "$OUT/$NAME.stdout.txt"; head -c 1000000 stderr.txt > "$OUT/$NAME.stderr.txt"
cd / && if [ "$stopped" = no ]; then rm -rf "$RUN"; fi  # after the long runs, the job deletes the whole disk image
