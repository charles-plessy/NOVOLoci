# shellcheck shell=bash
# Report on the contigs that NOVOLoci's merging step joined. Sourced by merge_bars.sbatch.
#   join_report RAW FINAL OUTDIR
# RAW: the raw contigs given to the merging step. FINAL: the contigs it wrote. For each sequence of
# FINAL whose name holds "_m_" (A_m_B: the contigs A and B, its parents, joined), OUTDIR gets:
#   joined.tsv              joined contig, length, parents
#   joined_vs_parents.paf   the joined contig aligned to each of its parents, one parent at a time
#                           (minimap2 -cx asm5 --eqx, with cg tags and up to 10 secondary
#                           alignments), to see which part of which parent it holds, and what it
#                           holds twice or leaves out
#   joined_vs_parents.columns.tsv  the aligned columns of these alignments by class: same base,
#                           different bases, N in both, N in one; bases in one sequence only; gaps of
#                           100 bases or more. A stretch copied from a parent has no different base
#                           against it.
#   parents.paf             each pair of parents aligned to each other (first against second)
#   parents.columns.tsv     the same classes of columns for parents.paf
#   probes.tsv              BLAST hits, in BLAST's order, of the two windows that the merging step
#                           takes as probes (1,000 bases, 1,500 bases from each end of a contig) against
#                           the other parent, with the thresholds of NOVOLoci 1.0 (megablast, identity
#                           98, query coverage 98, no dust filter)
#   minimap2.log, blastn.log
# Nothing but tables and PAF files is kept: the sequences stay in the scratch directory.
# Uses: HERE (directory of join_report.py), SCRATCH, SCRATCH_FS, NOVOLOCI_SIF, run (the container
# function of the assembly repository's config.sh), missing (records a problem and goes on).

append_table() { # append_table TABLE ALL: add the rows of TABLE to ALL, which keeps one header line
  if [ -s "$2" ]; then tail -n +2 "$1" >> "$2"; else cp "$1" "$2"; fi
}

join_report() {
  local raw=$1 final=$2 out=$3
  local work joined length parents a b i j probe subject threads=${SLURM_CPUS_PER_TASK:-2}
  local -a names
  mkdir -p "$out"
  work=$(mktemp -d "$SCRATCH/joins.XXXXXX")
  if ! python3 "$HERE/join_report.py" joined "$final" "$out/joined.tsv" "$work/joined.txt" "$work/parents.txt"; then
    missing "FAILED: join_report.py joined $final"
    rm -rf "$work"
    return 0
  fi
  if [ ! -s "$work/joined.txt" ]; then  # no joined contig: joined.tsv has its header only
    rm -rf "$work"
    return 0
  fi
  python3 "$HERE/join_report.py" split "$final" "$work/joined.txt" "$work/joined" ||
    missing "FAILED: join_report.py split $final"
  python3 "$HERE/join_report.py" split "$raw" "$work/parents.txt" "$work/parents" probes ||
    missing "INCOMPLETE: a parent of a joined contig of $final is not in $raw (see the job log)"
  : > "$out/joined_vs_parents.paf"
  : > "$out/parents.paf"
  printf 'probe\tsubject\tidentity\tlength\tmismatches\tgap_openings\tprobe_start\tprobe_end\tsubject_start\tsubject_end\tevalue\tbit_score\n' > "$out/probes.tsv"
  while IFS=$'\t' read -r -u 3 joined length parents; do
    if [ "$joined" = joined ]; then continue; fi  # header
    if [[ ! $joined =~ ^[A-Za-z0-9._-]+$ ]]; then missing "LEFT OUT: joined contig with an unusual name: $joined"; continue; fi
    IFS=, read -r -a names <<< "$parents"
    if [ ! -s "$work/joined/$joined.fasta" ]; then missing "LEFT OUT: $joined (no sequence for it)"; continue; fi
    for a in "${names[@]}"; do
      # One parent at a time: with both as targets, wherever the parents hold the same sequence the
      # alignment to the shorter one is a secondary alignment with a low score, which is not written.
      if [ ! -s "$work/parents/$a.fasta" ]; then missing "LEFT OUT: parent $a of $joined (no sequence for it)"; continue; fi
      if run minimap2 minimap2 -cx asm5 --eqx --secondary=yes -N 10 -p 0.5 -t "$threads" \
           "$work/parents/$a.fasta" "$work/joined/$joined.fasta" < /dev/null > "$work/one.paf" 2>> "$out/minimap2.log"; then
        cat "$work/one.paf" >> "$out/joined_vs_parents.paf"
        if python3 "$HERE/join_report.py" columns "$work/one.paf" "$work/joined/$joined.fasta" "$work/parents/$a.fasta" "$work/one.tsv"; then
          append_table "$work/one.tsv" "$out/joined_vs_parents.columns.tsv"
        else
          missing "FAILED: join_report.py columns for $joined and $a"
        fi
      else
        missing "FAILED: minimap2 of $joined ($length bases) against its parent $a"
      fi
    done
    for ((i = 0; i < ${#names[@]}; i++)); do
      for ((j = i + 1; j < ${#names[@]}; j++)); do
        a=${names[i]}
        b=${names[j]}
        if [ ! -s "$work/parents/$a.fasta" ] || [ ! -s "$work/parents/$b.fasta" ]; then continue; fi
        if run minimap2 minimap2 -cx asm5 --eqx --secondary=no -t "$threads" \
             "$work/parents/$b.fasta" "$work/parents/$a.fasta" < /dev/null > "$work/pair.paf" 2>> "$out/minimap2.log"; then
          cat "$work/pair.paf" >> "$out/parents.paf"
          if python3 "$HERE/join_report.py" columns "$work/pair.paf" "$work/parents/$a.fasta" "$work/parents/$b.fasta" "$work/pair.tsv"; then
            append_table "$work/pair.tsv" "$out/parents.columns.tsv"
          else
            missing "FAILED: join_report.py columns for $a and $b"
          fi
        else
          missing "FAILED: minimap2 of $a against $b"
        fi
        for probe in "$a.probe_start:$b" "$a.probe_end:$b" "$b.probe_start:$a" "$b.probe_end:$a"; do
          subject=${probe#*:}
          probe=${probe%%:*}
          if [ ! -s "$work/parents/$probe.fasta" ]; then continue; fi
          singularity exec --bind "/bucket,$SCRATCH_FS" "$NOVOLOCI_SIF" \
            blastn -query "$work/parents/$probe.fasta" -subject "$work/parents/$subject.fasta" \
            -outfmt 6 -perc_identity 98 -qcov_hsp_perc 98 -dust no < /dev/null >> "$out/probes.tsv" 2>> "$out/blastn.log" ||
            missing "FAILED: blastn of $probe against $subject"
        done
      done
    done
  done 3< "$out/joined.tsv"
  rm -rf "$work"
}
