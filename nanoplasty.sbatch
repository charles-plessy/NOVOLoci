#!/bin/bash -l
#SBATCH --job-name=nanoplasty
#SBATCH --partition=compute
#SBATCH --cpus-per-task=40
#SBATCH --mem=160G
#SBATCH --time=0-12:00:00
#SBATCH --output=%x_%j.out
# NANOPlasty 0.7, patched, on a BLAST database of the reads. Submit from the folder of this script.
#   sbatch nanoplasty.sbatch INDEX_FOLDER SEED.fasta /bucket/UNIT/.../RESULTS IMAGE.sif [KNOWN.fasta CONTIG]
# KNOWN.fasta CONTIG: a file and the name of a contig in it, with which the result is compared.
# The results go to RESULTS/nanoplasty_<job ID>/. NANOPlasty is stopped after 11 hours; what it wrote until then is kept.
set -euo pipefail
umask 002
INDEX=$1 SEED=$(realpath "$2") RESULTS=$3 IMAGE=$4 KNOWN=${5:-} CONTIG=${6:-}
[[ $RESULTS =~ ^/bucket/([^/]+)/.+ ]] || { echo "Not a path in /bucket/UNIT/: $RESULTS" >&2; exit 1; }
UNIT=${BASH_REMATCH[1]}
command -v singularity > /dev/null || ml singularity
mkdir -p "/flash/$UNIT/$(whoami)"
WORK=$(mktemp -d "/flash/$UNIT/$(whoami)/nanoplasty.XXXXXX"); chmod 775 "$WORK"
OUT=$WORK/nanoplasty_$SLURM_JOB_ID RUN=$WORK/run
finish() {
  ssh deigo mkdir -p "$RESULTS" && scp -rpq "$OUT" "deigo:$RESULTS/" && echo "Results: $RESULTS/$(basename "$OUT")"
  cd / && rm -rf "$WORK"
}
trap finish EXIT
mkdir "$OUT" "$RUN"
cp -r "$SLURM_SUBMIT_DIR/nanoplasty" "$WORK/program"
cp "$SEED" "$OUT/seed.fasta"
db=$(find "$INDEX" -maxdepth 1 -name '*.nal'); db=${db:-$(find "$INDEX" -maxdepth 1 -name '*.nin')}  # large databases have a .nal file
db=${db%.*}
in_image() { singularity exec --bind /bucket,/flash "$IMAGE" "$@"; }

cat > "$OUT/config.txt" <<CFG
Project:
-----------------------
Project name          = $(basename "$db")
Type                  = mito
Save assembled reads  =
Seed Input            = $OUT/seed.fasta
Extend seed directly  =
Threads               = $SLURM_CPUS_PER_TASK
Chloroplast sequence  =
Output path           = $RUN/

Nanopore reads:
-----------------------
Nanopore reads        =
Local DB and NP reads = $INDEX
R10                   = no
Min read length NP    = 1000
Use full dataset      = yes

PacBio reads:
-----------------------
PacBio reads          =
Local DB and PB reads =
Min read length PB    =
Use full dataset      =
CFG
{ in_image blastn -version | head -n 1; sha256sum "$WORK/program/NANOPlasty0.7.pl" "$IMAGE" | sed "s#$WORK/##"; } > "$OUT/versions.txt"

echo "[$(date '+%F %T')] NANOPlasty starts; its screen output: $OUT/stdout.txt"
start=$SECONDS status=0
cd "$RUN"
trap ':' INT  # sent by NANOPlasty's MCE library when it is stopped
timeout -k 120 11h singularity exec --bind /bucket,/flash "$IMAGE" perl "$WORK/program/NANOPlasty0.7.pl" -c "$OUT/config.txt" \
  > "$OUT/stdout.txt" 2> "$OUT/stderr.txt" < /dev/null || status=$?
find . -maxdepth 1 -type f -exec cp -p -t "$OUT" {} +
for folder in logs contigs_tmp; do if [ -d "$folder" ]; then tar czf "$OUT/$folder.tar.gz" "$folder"; fi; done

{
  echo "NANOPlasty: exit status $status after $((SECONDS - start)) s"
  # Depth of the reads on the seed: identity of 80 % or more over 500 bases or more
  in_image blastn -task blastn -query "$OUT/seed.fasta" -db "$db" -evalue 1e-20 -max_target_seqs 1000000 -max_hsps 1 -num_threads "$SLURM_CPUS_PER_TASK" \
    -outfmt "6 sseqid slen length pident qstart qend qlen" |
    awk '$3 >= 500 && $4 >= 80 {n++; b += $6-$5+1; l = $7} END {printf "Reads on the seed: %d, depth %.1f\n", n, n ? b/l : 0}'
  cat summary_contigs_*.tsv 2> /dev/null || true
  final=$(ls assembly_final_*.fasta 2> /dev/null || true)
  if [ -n "$KNOWN" ] && [ -s "$final" ]; then
    awk -v c="$CONTIG" '/^>/ {p = (substr($1,2) == c)} p' "$KNOWN" > "$WORK/known.fasta"
    if [ -s "$WORK/known.fasta" ]; then
      echo "Alignments of the final contigs with $CONTIG (500 bases or more):"
      echo "contig length start end known_length known_start known_end aligned identity" | tr ' ' '\t'
      in_image blastn -query "$final" -subject "$WORK/known.fasta" -evalue 1e-20 -outfmt "6 qseqid qlen qstart qend slen sstart send length pident" |
        awk '$8 >= 500' | sort -k1,1 -k3,3n | tee "$WORK/hits"
      awk '{a = $6 < $7 ? $6 : $7; b = $6 < $7 ? $7 : $6; for (i = a; i <= b; i++) k[i]; for (i = $3; i <= $4; i++) q[$1, i]; l = $5; if (!($1 in s)) {s[$1]; t += $2}}
        END {printf "Covered: %d of the %d bases of the known contig, %d of the %d bases of the new ones\n", length(k), l, length(q), t}' "$WORK/hits"
    else echo "No contig $CONTIG in $KNOWN"; fi
  fi
} 2>&1 | tee "$OUT/summary.txt"
