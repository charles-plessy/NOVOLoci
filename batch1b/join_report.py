#!/usr/bin/env python3
"""Helpers for the report on the contigs that NOVOLoci's merging step joined.

NOVOLoci names a joined contig after the contigs it was made of: A_m_B (and A_m_B_m_C when a
joined contig is joined again). The parts are called its parents here.

Usage:
  join_report.py joined FINAL.fasta JOINED.tsv JOINED_NAMES.txt PARENT_NAMES.txt
      JOINED.tsv: joined contig, its length, its parents (separated by commas), for every
      sequence of FINAL.fasta whose name holds "_m_". The two name lists have one name per line.
  join_report.py split FASTA NAMES.txt OUTDIR [probes]
      One file OUTDIR/<name>.fasta for each listed sequence. With "probes", also the two
      windows that the merging step uses to look for partners (1,000 bases, 1,500 bases from
      each end): OUTDIR/<name>.probe_start.fasta and OUTDIR/<name>.probe_end.fasta, for
      sequences of 2,500 bases or more. Exit status 3 if a listed name is absent (the others
      are written).
  join_report.py columns PAF QUERY.fasta TARGET.fasta COLUMNS.tsv
      For each alignment of the PAF file (minimap2 -c, with a cg tag) between a sequence of
      QUERY.fasta and one of TARGET.fasta: its type (tp tag: P primary, S secondary), the
      aligned columns by class (same base, different bases, N in both, N in one), the bases
      present in one sequence only, and the gaps of 100 bases or more with their position on
      the target.

Python 3.6 or later, standard library only.
"""
import os
import re
import sys

PROBE = 1000   # $length_seq of NOVOLoci 1.0
SKIP = 1500    # $skip_length of NOVOLoci 1.0
LONG_GAP = 100
SAFE = re.compile(r"[^A-Za-z0-9._-]")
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


def read_names(path):
    with open(path) as handle:
        return [line.strip() for line in handle if line.strip()]


def write_fasta(path, name, sequence):
    with open(path, "w") as handle:
        handle.write(">%s\n" % name)
        for i in range(0, len(sequence), 100):
            handle.write(sequence[i:i + 100] + "\n")


def joined(final, table, joined_names, parent_names):
    rows = []
    parents = []
    for name, sequence in records(final):
        if "_m_" in name:
            parts = [p for p in name.split("_m_") if p]
            rows.append((name, len(sequence), parts))
            for p in parts:
                if p not in parents:
                    parents.append(p)
    with open(table, "w") as handle:
        handle.write("joined\tlength\tparents\n")
        for name, length, parts in rows:
            handle.write("%s\t%d\t%s\n" % (name, length, ",".join(parts)))
    with open(joined_names, "w") as handle:
        handle.write("".join(r[0] + "\n" for r in rows))
    with open(parent_names, "w") as handle:
        handle.write("".join(p + "\n" for p in parents))
    print("%d joined contigs, %d parents" % (len(rows), len(parents)))
    return 0


def split(fasta, names_file, outdir, probes):
    wanted = set(read_names(names_file))
    os.makedirs(outdir, exist_ok=True)
    found = set()
    for name, sequence in records(fasta):
        if name not in wanted or name in found:
            continue
        found.add(name)
        base = os.path.join(outdir, SAFE.sub("_", name))
        write_fasta(base + ".fasta", name, sequence)
        if probes and len(sequence) >= SKIP + PROBE:
            write_fasta(base + ".probe_start.fasta", name + ":probe_start", sequence[SKIP:SKIP + PROBE])
            start = len(sequence) - PROBE - SKIP
            write_fasta(base + ".probe_end.fasta", name + ":probe_end", sequence[start:start + PROBE])
    absent = sorted(wanted - found)
    for name in absent:
        sys.stderr.write("absent from %s: %s\n" % (fasta, name))
    return 3 if absent else 0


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


def columns(paf, query_fasta, target_fasta, table):
    queries = dict((n, s.upper()) for n, s in records(query_fasta))
    targets = dict((n, s.upper()) for n, s in records(target_fasta))
    header = ["query", "query_length", "query_start", "query_end", "strand", "target", "target_length",
              "target_start", "target_end", "mapq", "type", "same", "different", "n_both", "n_one",
              "query_only_bases", "target_only_bases", "gaps_of_%d_or_more" % LONG_GAP]
    skipped = 0
    with open(paf) as handle, open(table, "w") as out:
        out.write("\t".join(header) + "\n")
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            cigar = [x[5:] for x in f[12:] if x.startswith("cg:Z:")]
            kind = ([x[5:] for x in f[12:] if x.startswith("tp:A:")] + ["NA"])[0]
            if not cigar or f[0] not in queries or f[5] not in targets:
                skipped += 1
                continue
            qs, qe, ts, te = int(f[2]), int(f[3]), int(f[7]), int(f[8])
            q = queries[f[0]][qs:qe]
            if f[4] == "-":
                q = q.translate(COMPLEMENT)[::-1]
            t = targets[f[5]]
            qi = 0
            ti = ts
            same = different = n_both = n_one = q_only = t_only = 0
            gaps = []
            for count, op in CIGAR.findall(cigar[0]):
                count = int(count)
                if op in "M=X":
                    s, d, nb, no = classify(q[qi:qi + count], t[ti:ti + count])
                    same += s
                    different += d
                    n_both += nb
                    n_one += no
                    qi += count
                    ti += count
                elif op == "I":
                    q_only += count
                    if count >= LONG_GAP:
                        gaps.append("query_only:%d@%d" % (count, ti))
                    qi += count
                elif op in "DN":
                    t_only += count
                    if count >= LONG_GAP:
                        gaps.append("target_only:%d@%d" % (count, ti))
                    ti += count
            if qi != len(q) or ti != te:
                sys.stderr.write("cigar and coordinates disagree: %s\n" % "\t".join(f[:12]))
            out.write("\t".join(f[:2] + [str(qs), str(qe), f[4], f[5], f[6], str(ts), str(te), f[11], kind] +
                                [str(v) for v in (same, different, n_both, n_one, q_only, t_only)] +
                                [";".join(gaps)]) + "\n")
    if skipped:
        sys.stderr.write("%d alignments without a cg tag or with an unknown name were left out\n" % skipped)
    return 0


def main(argv):
    if len(argv) == 6 and argv[1] == "joined":
        return joined(*argv[2:6])
    if len(argv) in (5, 6) and argv[1] == "split" and (len(argv) == 5 or argv[5] == "probes"):
        return split(argv[2], argv[3], argv[4], len(argv) == 6)
    if len(argv) == 6 and argv[1] == "columns":
        return columns(*argv[2:6])
    sys.stderr.write(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
