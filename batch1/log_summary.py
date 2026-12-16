#!/usr/bin/env python3
"""Summaries of NOVOLoci logs, small enough to be sent, without changing the logs.

Usage:
  log_summary.py file PREFIX LOG          one text file
  log_summary.py tar OUTDIR ARCHIVE       every member of a .tar.gz archive, read as a stream
                                          (nothing is unpacked on disk)

For a text file or archive member, written as PREFIX.<name> (in OUTDIR, PREFIX is the member's
file name):
  txt        the whole text, when it has at most WHOLE bytes [2,000,000]; otherwise
  head.txt   its first HEAD lines [300] and
  tail.txt   its last TAIL lines [3,000];
  tags.tsv   every tag (a last word in capital letters, digits and "_", as NOVOLoci ends its
             log lines: "<value> TAG"), with its count and its first and last line numbers;
  key.txt    line number and text of the lines that end with a tag of KEY_TAGS or contain a
             pattern of KEY_PATTERNS, at most MAX_KEY [20,000] of them;
  progress.tsv  line number and value of every THIN-th [20] line "<number> READ_LENGTH", and
             of the last one; THIN doubles each time MAX_PROGRESS [20,000] points are kept.
Lines longer than 2,000 characters are cut, with the number of characters left out.

For an archive, OUTDIR/members.tsv also lists every member: bytes, modification time, kind
(log, fasta, other), lines, and for FASTA members the sequences and bases.

Python 3.6 or later, standard library only. A member or file that cannot be read is reported
on standard error and the others are still done.
"""
import collections
import os
import re
import sys
import tarfile
import time

WHOLE = 2000000
HEAD = 300
TAIL = 3000
MAX_KEY = 20000
THIN = 20
MAX_PROGRESS = 20000
CUT = 2000
TAG = re.compile(r"^[A-Z][A-Z0-9_]{2,}$")
KEY_TAGS = frozenset("""
ALREADY_ASSEMBLED COUNT_ASS END_TRIGGER END_STUCK_IN_REP NO_MATCH_STOP LOW_SCORE_STOP REJECT_STOP
TERMINATE EARLY2 TERMINATE_CONFLICTING_MISMATCHES FULL_RESET_TIME_STOP READ_REJECTED1
SEED_NO_MATCH SEED_ERROR2 LAST_SEED CONTIG_BREAK_MATCH CLIP_ALERT POS_ERROR
DELETE1 DELETE2 DELETE3 DELETE_MERGE DELETE_BLOCKED MERGE1 MERGE2 MERGE3 ALREADY_MERGED
ERROR1 ERROR_BLAST_MERGE1 ERROR_BLAST_MERGE2
""".split())
KEY_PATTERNS = re.compile(
    r"^Seed \d|PRE-PASS|Merge contigs|Overlap length|Skip merge|ERROR|SYSTEM:|died|Killed|"
    r"Remaining reads|circularized|Final length|Contig ID|Initial length|not accessible|"
    r"Reduced sequencing depth|WARNING|Can't|Cannot")


def cut(line):
    if len(line) > CUT:
        return "%s...[+%d characters]" % (line[:CUT], len(line) - CUT)
    return line


def summarise(lines, prefix, size):
    """Read an iterable of text lines once and write the summary files. Returns the line count."""
    whole = open(prefix + ".txt", "w") if size is not None and size <= WHOLE else None
    head = None if whole else open(prefix + ".head.txt", "w")
    tail = collections.deque(maxlen=TAIL)
    tags = {}
    n = 0
    keys = 0
    progress_seen = 0
    last_progress = None
    points = []
    thin = THIN
    with open(prefix + ".key.txt", "w") as key:
        for line in lines:
            n += 1
            line = line.rstrip("\r\n")
            if whole:
                whole.write(cut(line) + "\n")
            else:
                if n <= HEAD:
                    head.write(cut(line) + "\n")
                tail.append((n, line))
            fields = line.rsplit(None, 1)
            tag = fields[-1] if fields else ""
            is_key = False
            if TAG.match(tag):
                entry = tags.get(tag)
                if entry is None:
                    tags[tag] = [1, n, n]
                else:
                    entry[0] += 1
                    entry[2] = n
                if tag in KEY_TAGS:
                    is_key = True
                elif tag == "READ_LENGTH" and len(fields) == 2:
                    value = fields[0].split()[-1]
                    if progress_seen % thin == 0:
                        points.append((n, value))
                        last_progress = None
                        if len(points) >= MAX_PROGRESS:
                            points = points[::2]
                            thin *= 2
                    else:
                        last_progress = (n, value)
                    progress_seen += 1
            if not is_key and KEY_PATTERNS.search(line):
                is_key = True
            if is_key and keys < MAX_KEY:
                key.write("%d\t%s\n" % (n, cut(line)))
                keys += 1
        if keys >= MAX_KEY:
            key.write("# stopped after %d key lines\n" % MAX_KEY)
    if last_progress:
        points.append(last_progress)
    with open(prefix + ".progress.tsv", "w") as progress:
        progress.write("line\tread_length\n")
        for point in points:
            progress.write("%d\t%s\n" % point)
    if whole:
        whole.close()
    else:
        head.close()
        with open(prefix + ".tail.txt", "w") as out:
            for number, line in tail:
                out.write("%d\t%s\n" % (number, cut(line)))
    with open(prefix + ".tags.tsv", "w") as out:
        out.write("tag\tcount\tfirst_line\tlast_line\n")
        for tag in sorted(tags, key=lambda t: (-tags[t][0], t)):
            out.write("%s\t%d\t%d\t%d\n" % (tag, tags[tag][0], tags[tag][1], tags[tag][2]))
    return n


def fasta_counts(lines):
    sequences = 0
    bases = 0
    n = 0
    for line in lines:
        n += 1
        if line.startswith(">"):
            sequences += 1
        else:
            bases += len(line.rstrip("\r\n"))
    return n, sequences, bases


def decoded(raw):
    """Text lines of a binary file object that can only be read forward (a tar stream)."""
    for line in raw:
        yield line.decode("utf-8", "replace")


def safe(name):
    return re.sub(r"[^A-Za-z0-9._@+-]", "_", os.path.basename(name)) or "member"


def do_file(prefix, path):
    size = os.path.getsize(path)
    with open(path, "r", errors="replace") as handle:
        n = summarise(handle, prefix, size)
    print("%s\t%d bytes\t%d lines" % (path, size, n))
    return 0


def do_tar(outdir, archive):
    os.makedirs(outdir, exist_ok=True)
    status = 0
    with open(os.path.join(outdir, "members.tsv"), "w") as table:
        table.write("archive\tmember\tbytes\tmodified\tkind\tlines\tsequences\tbases\n")
        with tarfile.open(archive, "r|*") as tar:
            for member in tar:
                if not member.isfile():
                    continue
                modified = time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(member.mtime))
                kind, lines, sequences, bases = "other", "NA", "NA", "NA"
                try:
                    text = decoded(tar.extractfile(member))
                    if re.search(r"\.(fasta|fa|fna)$", member.name):
                        kind = "fasta"
                        lines, sequences, bases = fasta_counts(text)
                    else:
                        kind = "log"
                        lines = summarise(text, os.path.join(outdir, safe(member.name)), member.size)
                except Exception as error:  # report and go on with the next member
                    sys.stderr.write("Unreadable member %s of %s: %s\n" % (member.name, archive, error))
                    status = 1
                table.write("\t".join(str(x) for x in (
                    archive, member.name, member.size, modified, kind, lines, sequences, bases)) + "\n")
                table.flush()
    return status


def main(argv):
    if len(argv) != 4 or argv[1] not in ("file", "tar"):
        sys.stderr.write(__doc__)
        return 2
    try:
        if argv[1] == "file":
            return do_file(argv[2], argv[3])
        return do_tar(argv[2], argv[3])
    except (OSError, IOError, tarfile.TarError) as error:
        sys.stderr.write("MISSING or unreadable: %s (%s)\n" % (argv[3], error))
        return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
