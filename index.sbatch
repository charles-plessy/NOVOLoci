#!/bin/bash -l
#SBATCH --job-name=blastdb
#SBATCH --partition=compute
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=0-04:00:00
#SBATCH --output=%x_%j.out
# Makes a BLAST database of Nanopore reads, the index for NOVOLoci and NANOPlasty (branch makeblastdb-index).
#   sbatch index.sbatch READS.fastq.gz /bucket/UNIT/.../FOLDER/NAME IMAGE.sif
# The database is made on /flash, then copied to FOLDER, which must not exist. IMAGE: the Singularity image of NOVOLoci 1.0, for BLAST+.
set -euo pipefail
umask 002
READS=$1 DB=$2 IMAGE=$3
FOLDER=$(dirname "$DB") NAME=$(basename "$DB")
[[ $DB =~ ^/bucket/([^/]+)/.+/.+ ]] || { echo "Not a path in /bucket/UNIT/: $DB" >&2; exit 1; }
UNIT=${BASH_REMATCH[1]}
[ ! -e "$FOLDER" ] || { echo "$FOLDER exists already" >&2; exit 1; }
command -v singularity > /dev/null || ml singularity
mkdir -p "/flash/$UNIT/$(whoami)"
WORK=$(mktemp -d "/flash/$UNIT/$(whoami)/blastdb.XXXXXX"); chmod 775 "$WORK"
trap 'cd /; rm -rf "$WORK"' EXIT
in_image() { singularity exec --bind /bucket,/flash "$IMAGE" "$@"; }

# The command of the README
mkdir "$WORK/db"
zcat "$READS" | awk 'NR%4==1 {print ">" substr($1,2)} NR%4==2' | in_image makeblastdb -in - -dbtype nucl -title "$NAME" -out "$WORK/db/$NAME"
echo "Database made after $SECONDS s"

# As many reads and bases as in the file
expected=$(zcat "$READS" | awk 'NR%4==2 && length($0) {n++; b+=length($0)} END {printf "%d reads, %.0f bases", n, b}')
found=$(in_image blastdbcmd -db "$WORK/db/$NAME" -info | tr -d ',' | awk '/total bases/ {printf "%s reads, %s bases", $1, $3}')
echo "File: $expected. Database: $found"
[ "$expected" = "$found" ] || { echo "They differ: nothing is copied" >&2; exit 1; }

# Compute nodes only read Bucket: copy through the login node, and compare
(cd "$WORK/db" && sha256sum -- * > "$WORK/sums")
ssh deigo mkdir -p "$(dirname "$FOLDER")"
scp -rpq "$WORK/db" "deigo:$FOLDER"
for try in 1 2 3 4 5 6; do
  if (cd "$FOLDER" && sha256sum --quiet -c "$WORK/sums"); then ls -l "$FOLDER"; echo "Index complete after $SECONDS s: $FOLDER"; exit 0; fi
  sleep 20
done
echo "The copy in $FOLDER is not complete: delete it before another try" >&2
exit 1
