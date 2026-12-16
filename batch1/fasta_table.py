#!/usr/bin/env python3
"""Tables of contig files: one row per file, one row per sequence, in file order.

Usage: fasta_table.py FILES.tsv CONTIGS.tsv LABEL=FASTA [LABEL=FASTA ...]

NOVOLoci appends each finished contig to its raw contig file, so the order of the sequences
is the order in which they were finished. A copy made while the file was being written can
lack the end of its last sequence: the file table says whether the file ends with a line
break, and the sequence table gives the length of the last line of each sequence.

FILES.tsv: label, path, bytes, modified, md5, sequences, bases, ends_with_newline.
CONTIGS.tsv: label, order, contig, length, n_bases, lines, last_line_length,
start_CCCTAA, start_TTAGGG, end_CCCTAA, end_TTAGGG (copies of each motif, on the strand of the
file, in the first and in the last 2,000 bases).

Python 3.6 or later, standard library only. A file that is missing or cannot be read is
reported on standard error and in FILES.tsv (sequences = NA), and the others are still done.
"""
import hashlib
import os
import sys
import time

END = 2000
MOTIFS = ("CCCTAA", "TTAGGG")


def md5_and_tail(path):
    """MD5 of the file and whether its last byte is a line break."""
    md5 = hashlib.md5()
    last = b""
    with open(path, "rb") as handle:
        while True:
            block = handle.read(1 << 22)
            if not block:
                break
            md5.update(block)
            last = block[-1:]
    return md5.hexdigest(), last == b"\n"


def records(path):
    """Yield (name, sequence, lines, last_line_length) for each sequence of a FASTA file."""
    name = None
    parts = []
    with open(path, "r", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts), len(parts), len(parts[-1]) if parts else 0
                name = line[1:].split()[0] if len(line) > 1 else ""
                parts = []
            elif line:
                if name is None:  # text before the first header
                    name = ""
                parts.append(line)
        if name is not None:
            yield name, "".join(parts), len(parts), len(parts[-1]) if parts else 0


def main(argv):
    if len(argv) < 4:
        sys.stderr.write(__doc__)
        return 2
    files_out, contigs_out = argv[1], argv[2]
    status = 0
    with open(files_out, "w") as files, open(contigs_out, "w") as contigs:
        files.write("label\tpath\tbytes\tmodified\tmd5\tsequences\tbases\tends_with_newline\n")
        contigs.write("label\torder\tcontig\tlength\tn_bases\tlines\tlast_line_length\t"
                      "start_CCCTAA\tstart_TTAGGG\tend_CCCTAA\tend_TTAGGG\n")
        for arg in argv[3:]:
            label, _, path = arg.partition("=")
            if not path:
                sys.stderr.write("Not LABEL=FASTA: %s\n" % arg)
                status = 1
                continue
            try:
                stat = os.stat(path)
                modified = time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(stat.st_mtime))
                md5, newline = md5_and_tail(path)
                count = 0
                bases = 0
                for name, seq, lines, last in records(path):
                    count += 1
                    bases += len(seq)
                    upper = seq.upper()
                    start, end = upper[:END], upper[-END:]
                    contigs.write("\t".join(str(x) for x in (
                        label, count, name, len(seq), upper.count("N"), lines, last,
                        start.count(MOTIFS[0]), start.count(MOTIFS[1]),
                        end.count(MOTIFS[0]), end.count(MOTIFS[1]))) + "\n")
                files.write("\t".join(str(x) for x in (
                    label, path, stat.st_size, modified, md5, count, bases,
                    "yes" if newline else "no")) + "\n")
            except (OSError, IOError) as error:
                sys.stderr.write("MISSING or unreadable: %s (%s)\n" % (path, error))
                files.write("\t".join((label, path, "NA", "NA", "NA", "NA", "NA", "NA")) + "\n")
                status = 1
    return status


if __name__ == "__main__":
    sys.exit(main(sys.argv))
