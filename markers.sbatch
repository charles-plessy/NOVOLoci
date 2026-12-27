#!/bin/bash -l
#SBATCH --job-name=markers
#SBATCH --partition=compute
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=0-01:00:00
#SBATCH --output=%x_%j.out
# Order and distances of markers on the reads of a BLAST database, to check a contig or a circle. Submit from the folder of this script.
#   sbatch markers.sbatch INDEX_FOLDER /bucket/UNIT/.../RESULTS IMAGE.sif NAME=FILE[:CONTIG]:FROM-TO ...
# A marker is a part of a contig, of 300 to 1,000 bases: the first contig of FILE, or the one whose header starts with the word CONTIG. FROM larger than TO: across the end of a circle.
# The summary is printed; the table of the reads (names, lengths and positions, no sequences) goes to RESULTS/markers_<job ID>.tsv.
set -euo pipefail
umask 002
INDEX=$1 RESULTS=$2 IMAGE=$3; shift 3
[[ $RESULTS =~ ^/bucket/([^/]+)/.+ ]] || { echo "Not a path in /bucket/UNIT/: $RESULTS" >&2; exit 1; }
UNIT=${BASH_REMATCH[1]}
command -v singularity > /dev/null || ml singularity
mkdir -p "/flash/$UNIT/$(whoami)"
WORK=$(mktemp -d "/flash/$UNIT/$(whoami)/markers.XXXXXX"); chmod 775 "$WORK"
trap 'cd / && rm -rf "$WORK"' EXIT
TABLE=markers_$SLURM_JOB_ID.tsv
db=$(find "$INDEX" -maxdepth 1 -name '*.nal'); db=${db:-$(find "$INDEX" -maxdepth 1 -name '*.nin')}  # large databases have a .nal file
db=${db%.*}
in_image() { singularity exec --bind /bucket,/flash "$IMAGE" "$@"; }

for marker in "$@"; do
  [[ $marker =~ ^([A-Za-z0-9_]+)=([^:]+)(:([^:]+))?:([0-9]+)-([0-9]+)$ ]] || { echo "Not NAME=FILE[:CONTIG]:FROM-TO: $marker" >&2; exit 1; }
  awk -v name="${BASH_REMATCH[1]}" -v contig="${BASH_REMATCH[4]}" -v from="${BASH_REMATCH[5]}" -v to="${BASH_REMATCH[6]}" '
    /^>/ {p = (contig == "" ? !n : substr($1, 2) == contig); if (p) {n++; id = substr($1, 2)}; next}
    p {s = s $0}
    END {l = length(s); if (!l || from < 1 || from > l || to > l) {print "Marker " name ": no such contig or bases" > "/dev/stderr"; exit 1}
      print ">" name, id, l, from, to; print from <= to ? substr(s, from, to - from + 1) : substr(s, from) substr(s, 1, to)}' "${BASH_REMATCH[2]}"
done > "$WORK/markers.fasta"
cp "$SLURM_SUBMIT_DIR/markers.pl" "$WORK/"
start=$SECONDS
in_image blastn -task blastn -query "$WORK/markers.fasta" -db "$db" -evalue 1e-20 -max_target_seqs 1000000 -num_threads "$SLURM_CPUS_PER_TASK" \
  -outfmt "6 qseqid qlen qstart qend sseqid slen sstart send pident bitscore" > "$WORK/alignments.tsv"
echo "Markers searched in $db: $((SECONDS - start)) s"
echo "Markers that resemble each other (100 bases or more):"
in_image blastn -task blastn -query "$WORK/markers.fasta" -subject "$WORK/markers.fasta" -evalue 1e-10 -outfmt "6 qseqid qstart qend sseqid sstart send pident length" |
  awk '$1 < $4 && $8 >= 100' | sort | grep . || echo none
echo
in_image perl "$WORK/markers.pl" "$WORK/markers.fasta" "$WORK/$TABLE" < "$WORK/alignments.tsv"
ssh deigo mkdir -p "$RESULTS" && scp -pq "$WORK/$TABLE" "deigo:$RESULTS/" && echo && echo "Table: $RESULTS/$TABLE"
