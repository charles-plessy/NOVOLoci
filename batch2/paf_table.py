#!/usr/bin/env python3
"""Tables of the alignments of a PAF file that minimap2 wrote with base-level alignment (-c, cg tag).

Usage:
  paf_table.py [options] PAF QUERY.fasta TARGET.fasta PREFIX

PAF is a file, or - for the standard input. QUERY.fasta and TARGET.fasta are the sequences that
were aligned (the same file twice for an alignment of a file to itself); they are read to tell N
from other bases. Positions are counted from 0 and intervals are half-open, as in PAF; query
positions are on the forward strand of the query, whatever the strand of the alignment.

Written:
  PREFIX.alignments.tsv   one line per alignment, numbered in the order of the PAF file: its
      coordinates, mapping quality and type (tp tag: P primary, S secondary, I inversion); the
      aligned columns by class (same base, different bases, N in both sequences, N in one); the
      bases that only the query or only the target has, the number of such runs and the longest;
      and diagonal_columns, the columns that align a base to itself (same sequence, same
      position, same strand: an alignment of a sequence to itself can run along its diagonal for
      a while, in tandem repeats for instance). These columns are counted as same bases too.
  PREFIX.gaps.tsv         every run of MIN_GAP bases or more that one sequence has and the other
      has not, with its place in both sequences (the sequence without the bases has start = end).
  PREFIX.identical_runs.tsv   with --identical N: every run of N or more consecutive columns
      where both sequences have the same base (an = operation of the cg tag, so this needs
      minimap2 --eqx), none of them N. Runs that align a stretch to itself are left out.
  PREFIX.bins.tsv         with --bins N: for each alignment and each stretch of N bases of the
      target that it crosses (0 to N, N to 2N, ...), the aligned columns by class and the bases
      that only one sequence has. Bases that only the query has are counted where they are
      inserted; an alignment's lines add up to its line of PREFIX.alignments.tsv.

Options:
  --min-gap N          shortest run listed in the gaps table [50]
  --min-columns N      alignments with fewer aligned columns are left out of everything [0]
  --identical N        write the table of identical runs of N columns or more
  --bins N             write the table by stretches of N bases of the target
  --max-alignments N   stop reading after N alignments were kept; the exit status is then 3
  --keep-paf FILE      gzip copy of the PAF lines that were kept
  --gzip               the tables are written as .tsv.gz

Exit status: 0; 3 when --max-alignments or a TERM signal stopped the reading (the tables are then
closed properly and hold what was read); 1 on an error. Alignments without a
cg tag, or with a sequence name that the FASTA files do not have, are counted on standard error
and left out. Python 3.2 or later, standard library only.
"""
import argparse
import gzip
import re
import signal
import sys

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def records(path):
    """Yield (name, sequence) for each sequence of a FASTA file."""
    name = None
    parts = []
    with open(path, "r", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                name = line[1:].split()[0] if len(line) > 1 else ""
                parts = []
            elif line and name is not None:
                parts.append(line)
        if name is not None:
            yield name, "".join(parts)


def classify(a, b):
    """Counts of columns (same, different, N in both, N in one) for two aligned strings."""
    if a == b:
        n_both = a.count("N")
        return len(a) - n_both, 0, n_both, 0
    same = different = n_both = n_one = 0
    for x, y in zip(a, b):
        if x == "N" or y == "N":
            if x == y:
                n_both += 1
            else:
                n_one += 1
        elif x == y:
            same += 1
        else:
            different += 1
    return same, different, n_both, n_one


class Stop(Exception):
    """Raised when the script is told to end (SIGTERM), so that the tables are closed properly."""


def stop(signum, frame):
    raise Stop()


def writer(path, zipped):
    if zipped:
        return gzip.open(path + ".gz", "wt")
    return open(path, "w")


def main(argv):
    parser = argparse.ArgumentParser(description="Tables of the alignments of a PAF file (see the top of the script).")
    parser.add_argument("paf")
    parser.add_argument("query")
    parser.add_argument("target")
    parser.add_argument("prefix")
    parser.add_argument("--min-gap", type=int, default=50)
    parser.add_argument("--min-columns", type=int, default=0)
    parser.add_argument("--identical", type=int, default=0)
    parser.add_argument("--bins", type=int, default=0)
    parser.add_argument("--max-alignments", type=int, default=0)
    parser.add_argument("--keep-paf")
    parser.add_argument("--gzip", action="store_true")
    args = parser.parse_args(argv[1:])

    targets = dict((n, s.upper()) for n, s in records(args.target))
    queries = targets if args.query == args.target else dict((n, s.upper()) for n, s in records(args.query))
    source = sys.stdin if args.paf == "-" else open(args.paf, "r", errors="replace")
    kept_paf = gzip.open(args.keep_paf, "wt") if args.keep_paf else None
    out = writer(args.prefix + ".alignments.tsv", args.gzip)
    gaps = writer(args.prefix + ".gaps.tsv", args.gzip)
    runs = writer(args.prefix + ".identical_runs.tsv", args.gzip) if args.identical else None
    bins = writer(args.prefix + ".bins.tsv", args.gzip) if args.bins else None
    width = args.bins
    out.write("\t".join((
        "alignment", "query", "query_length", "query_start", "query_end", "strand", "target", "target_length",
        "target_start", "target_end", "mapq", "type", "same", "different", "n_both", "n_one",
        "query_only_bases", "query_only_runs", "longest_query_only",
        "target_only_bases", "target_only_runs", "longest_target_only", "diagonal_columns")) + "\n")
    place = "\t".join(("query", "query_start", "query_end", "strand", "target", "target_start", "target_end"))
    gaps.write("alignment\tkind\tlength\t%s\n" % place)
    if runs:
        runs.write("alignment\tlength\t%s\n" % place)
    if bins:
        bins.write("alignment\tquery\tstrand\ttarget\tbin_start\tsame\tdifferent\tn_both\tn_one\t"
                   "query_only_bases\ttarget_only_bases\n")
    counts = {"read": 0, "kept": 0, "skipped": 0, "short": 0, "disagree": 0}
    stopped = False
    signal.signal(signal.SIGTERM, stop)
    try:
        for line in source:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            counts["read"] += 1
            cigar = None
            kind = "NA"
            for tag in f[12:]:
                if tag.startswith("cg:Z:"):
                    cigar = tag[5:]
                elif tag.startswith("tp:A:"):
                    kind = tag[5:]
            if cigar is None or f[0] not in queries or f[5] not in targets:
                counts["skipped"] += 1
                continue
            qs, qe, ts, te = int(f[2]), int(f[3]), int(f[7]), int(f[8])
            minus = f[4] == "-"
            q = queries[f[0]][qs:qe]
            if minus:
                q = q.translate(COMPLEMENT)[::-1]
            t = targets[f[5]]
            qi = 0
            ti = ts
            itself = f[0] == f[5] and not minus   # a sequence aligned to itself on the same strand
            diagonal = 0
            same = different = n_both = n_one = 0
            q_only = q_runs = q_longest = t_only = t_runs = t_longest = 0
            gap_rows = []
            run_rows = []
            binned = {}   # start of the stretch of the target -> [same, different, n_both, n_one, query only, target only]
            for step in CIGAR.finditer(cigar):
                count = int(step.group(1))
                op = step.group(2)
                if op == "=":
                    n = q.count("N", qi, qi + count)
                    same += count - n
                    n_both += n
                    if itself and qs + qi == ti:
                        diagonal += count
                    elif args.identical and count >= args.identical and n == 0:
                        run_rows.append((count, qi, ti))
                    if width:
                        done = 0
                        while done < count:
                            start = (ti + done) // width * width
                            piece = min(count - done, start + width - ti - done)
                            cell = binned.get(start)
                            if cell is None:
                                cell = binned[start] = [0, 0, 0, 0, 0, 0]
                            pn = q.count("N", qi + done, qi + done + piece) if n else 0
                            cell[0] += piece - pn
                            cell[2] += pn
                            done += piece
                    qi += count
                    ti += count
                elif op == "X" or op == "M":
                    if width and (ti // width != (ti + count - 1) // width):
                        # crosses a limit between stretches: class the columns piece by piece
                        s = d = nb = no = 0
                        done = 0
                        while done < count:
                            start = (ti + done) // width * width
                            piece = min(count - done, start + width - ti - done)
                            ps, pd, pnb, pno = classify(q[qi + done:qi + done + piece], t[ti + done:ti + done + piece])
                            cell = binned.get(start)
                            if cell is None:
                                cell = binned[start] = [0, 0, 0, 0, 0, 0]
                            cell[0] += ps
                            cell[1] += pd
                            cell[2] += pnb
                            cell[3] += pno
                            s += ps
                            d += pd
                            nb += pnb
                            no += pno
                            done += piece
                    else:
                        s, d, nb, no = classify(q[qi:qi + count], t[ti:ti + count])
                        if width:
                            start = ti // width * width
                            cell = binned.get(start)
                            if cell is None:
                                cell = binned[start] = [0, 0, 0, 0, 0, 0]
                            cell[0] += s
                            cell[1] += d
                            cell[2] += nb
                            cell[3] += no
                    same += s
                    different += d
                    n_both += nb
                    n_one += no
                    qi += count
                    ti += count
                elif op == "I":
                    q_only += count
                    q_runs += 1
                    q_longest = max(q_longest, count)
                    if count >= args.min_gap:
                        gap_rows.append(("query_only", count, qi, ti))
                    if width:
                        start = min(ti, te - 1) // width * width
                        cell = binned.get(start)
                        if cell is None:
                            cell = binned[start] = [0, 0, 0, 0, 0, 0]
                        cell[4] += count
                    qi += count
                elif op == "D" or op == "N":
                    t_only += count
                    t_runs += 1
                    t_longest = max(t_longest, count)
                    if count >= args.min_gap:
                        gap_rows.append(("target_only", count, qi, ti))
                    if width:
                        done = 0
                        while done < count:
                            start = (ti + done) // width * width
                            piece = min(count - done, start + width - ti - done)
                            cell = binned.get(start)
                            if cell is None:
                                cell = binned[start] = [0, 0, 0, 0, 0, 0]
                            cell[5] += piece
                            done += piece
                    ti += count
            if qi != len(q) or ti != te:
                counts["disagree"] += 1
                sys.stderr.write("cigar and coordinates disagree, alignment left out: %s\n" % "\t".join(f[:12]))
                continue
            if same + different + n_both + n_one < args.min_columns:
                counts["short"] += 1
                continue
            counts["kept"] += 1
            kept = counts["kept"]
            if kept_paf:
                kept_paf.write(line if line.endswith("\n") else line + "\n")
            out.write("\t".join([str(kept), f[0], f[1], str(qs), str(qe), f[4], f[5], f[6], str(ts), str(te), f[11], kind] +
                                [str(v) for v in (same, different, n_both, n_one, q_only, q_runs, q_longest,
                                                  t_only, t_runs, t_longest, diagonal)]) + "\n")

            def query_interval(offset, length):
                """Interval on the forward strand of the query for LENGTH columns from OFFSET of the alignment."""
                if minus:
                    return qe - offset - length, qe - offset
                return qs + offset, qs + offset + length

            for name, count, a, b in gap_rows:
                if name == "query_only":
                    q1, q2 = query_interval(a, count)
                    t1 = t2 = b
                else:
                    q1, q2 = query_interval(a, 0)
                    t1, t2 = b, b + count
                gaps.write("%d\t%s\t%d\t%s\t%d\t%d\t%s\t%s\t%d\t%d\n" % (kept, name, count, f[0], q1, q2, f[4], f[5], t1, t2))
            for count, a, b in run_rows:
                q1, q2 = query_interval(a, count)
                runs.write("%d\t%d\t%s\t%d\t%d\t%s\t%s\t%d\t%d\n" % (kept, count, f[0], q1, q2, f[4], f[5], b, b + count))
            for start in sorted(binned):
                bins.write("%d\t%s\t%s\t%s\t%d\t%s\n" % (kept, f[0], f[4], f[5], start, "\t".join(str(v) for v in binned[start])))
            if args.max_alignments and kept >= args.max_alignments:
                stopped = True
                sys.stderr.write("STOPPED after %d alignments (--max-alignments): the tables are incomplete\n" % kept)
                break
    except Stop:
        stopped = True
        sys.stderr.write("STOPPED by a signal: the tables are incomplete\n")
    for handle in (out, gaps, runs, bins, kept_paf):
        if handle:
            handle.close()
    sys.stderr.write("%d alignments read, %d kept, %d under %d aligned columns, %d without a cg tag or with an "
                     "unknown name, %d whose cigar and coordinates disagree\n"
                     % (counts["read"], counts["kept"], counts["short"], args.min_columns, counts["skipped"], counts["disagree"]))
    if stopped:
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
