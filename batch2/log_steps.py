#!/usr/bin/env python3
"""One line per extension step of NOVOLoci's per-seed logs, read from a .tar.gz archive as a stream.

Usage:
  log_steps.py ARCHIVE.tar.gz OUTDIR [--contigs RAW_CONTIGS.fasta] [--windows WINDOWS.tsv --run LABEL]

A per-seed log (log_extended_<project>_<seed>.txt) is a series of steps. Each step starts with a
line "<length> READ_LENGTH", the length of the sequence assembled so far, and adds one stretch of
sequence (the extension), which the log prints on a line "<sequence> EXT0". Most lines end with a
tag: a last word of letters, digits and "_", at least three characters, not made of the letters
A, C, G, T, N alone. Nothing is unpacked on disk and the archive is not changed.

Written in OUTDIR:
  logs.tsv            one line per log: number (used in the other tables), member name, seed,
                      contig, size, lines, steps, first and last READ_LENGTH, steps located.
  steps.tsv.gz        one line per step; columns below.
  step_tags.tsv.gz    log, step, tag, count: every tag of a step that steps.tsv.gz does not hold
                      (neither a column there nor in LEFT_OUT below). Step 0 holds the lines
                      before the first READ_LENGTH.
  windows.tsv, windows/<window>.<seed>.txt.gz   with --windows: for each row of WINDOWS.tsv
                      (windows.py) whose run is LABEL, the whole lines, with their line numbers,
                      of the steps whose extension lies in the window of the contig (START - FLANK
                      to END + FLANK), and of up to 20 steps after them whose extension was not
                      located. Lines over 12,000 characters are cut in the middle. A window stops
                      at 400,000 lines. windows.tsv says what was written for each window and log.

Columns of steps.tsv.gz:
  log, step, first_line, lines, read_length
  ext_tag, ext_length      the last line of the step that prints the extension (one of EXT_TAGS),
                           and the length of its sequence
  contig_start, contig_end, strand, match, probe_offset, search, shift
                           with --contigs: where the extension lies in the contig of the seed
                           (the sequence named <seed>, or <seed>b for a log without the final b),
                           from 0, half-open. A 200-base probe of the extension (its start, else
                           its middle, else its end) is looked for where the previous step ended
                           (within 20,000 bases; search = near), else in the whole contig on both
                           strands (whole; whole_both if both strands have it). match: full (the
                           whole extension is there, base for base), probe (the probe only: the
                           interval is where the extension would lie), none, short (extension
                           under 40 bases), NA (no contig). shift: start of the extension minus
                           the end of the previous one (for the - strand, the mirror), 0 when
                           they touch.
  VALUE columns            the first word of the first line of the step that ends with the tag
                           (AVERAGE_HIGH_SCORE_matches_NP: its first two words); numbers with
                           decimals are rounded to two places
  SUM columns (sum_<tag>)  sum over the step of the first word of the lines that end with the tag
  sep_hap_*                from the lines "<a> A <c> C <t> T <g> G <gap> GAP <total> TOTAL"
                           (one after each SEP_HAP line): their number, the sum and the smallest of
                           TOTAL, the lines where GAP has the largest count, and those where the
                           largest count is under 70 % of TOTAL
  resolve_lines, resolve_with_base, resolve_n
                           lines that end with "RESOLVE N", those that name a base before it,
                           and those where that base is N
  COUNT columns (n_<tag>)  number of lines of the step that end with the tag

Python 3.5 or later, standard library only.
"""
import argparse
import gzip
import os
import re
import signal
import sys
import tarfile

VALUE = ("LAST_1000_matches_EXTRA LAST_1000_matches HIGH_SCORE_matches AVERAGE_HIGH_SCORE_matches_NP "
         "AVERAGE_LENGTH EXT_COUNT REF_END_REJECTION READ_START_POS_REJECTION NO_HIT_REJECTION "
         "ALMOST_NO_HIT_REJECTION ACCURACY_REJECTION EXT_TOO_SHORT READ_POS_DISCONTINUOUS_REJECTION "
         "OVERLAP_TOO_SHORT MULTI_MATCH_REJECTION SKIPPED_MATCHES SHORTEST_EXT LENGTH_EXTENSION "
         "LENGTH_EXTENSION_PART").split()
SUM = "TIME0 TIME1 TIME_BLAST2 TIME_MAFFT TIME_pre_CONS TIME_CONS TIME_CONSENSUS TIME_ITERATION SNR_READ_AHEAD".split()
COUNT = ("READ_TRIM REVERSE TOOSHORT DEL LIST MERGE1 SEP_HAP SNR_READ_AHEAD SNP_CHECK COUNT POS_MATCH RANK "
         "RANK2 PATTERN_MATCH PATTERN_MATCH_FINAL LONGEST_MATCH POST_PATTERN_MATCH FIRST_NO_MATCH "
         "AVERAGE_RANK SNP_PATTERN_AVERAGE MISMATCH_SCORE_ALL GAP_SCORE NEXT_MAFFT TIME_MAFFT "
         "LENGTH_EXTENSION EXT_MATCH_DUP EXT_NO_MATCH_DUP DUP_POS_TMP_HALL DUP_POS_TMP "
         "BEST_EXT_EXACT_MATCH BEST_EXT_CLIP SELECT LAST12_TEST COUNT_MATCHES NO_MATCH REJ "
         "READ_START_POS_REJECTION2 CANCEL_REMOVE DUP_BATCH_STORED SCORE_NO_SCORE_MATCH0 "
         "DUP_BATCH_PURGED_NP LINKED_POS_TMP_HALLE_2 FINAL_PATTERN_MATCH2 HALLE2 EXT0").split()
# Tags that are in no table: printed once for each read or each column, or together with a tag
# that has a column (their totals for each log are in the tags.tsv files of batch 1).
LEFT_OUT = ("READ_LENGTH SEED_exists TOTAL READ_TRIM_LENGTHS READ_WINDOW LENGTH_MATCH LENGTH SCORE "
            "POST_PATTERN_MATCH_AVERAGE POST_PATTERN_MATCH_EXTRA TOTAL_COUNT_PREV_PATTERNS "
            "TOTAL_COUNT_PREV_PATTERNS_ALL SKIP_LENGTH TIME_CONS1 TIME_CONS2 TIME_CONS2b COUNT_NO_MATCHES "
            "COUNT_NO_MATCHES2 SNP_PATTERN_AVERAGE_REMOVE READ_END BEST_EXT_CHOPPED "
            "FINAL_PATTERN_MATCH_NUC2 REMOVE_BY_REJ").split()
EXT_TAGS = ("EXT0 EXT0a EXT0_CUT EXT CUT_REPEAT_SEQ0 CUT_REPEAT_SEQ1 CUT_REPEAT_SEQ2 BEST_EXT_FOUND_HAPS "
            "BEST_EXT_END LAST_EXTENSION LAST_EXTENSION0 EXT_FIRST_SPLIT_POS").split()

PROBE = 200
MIN_PROBE = 40
NEAR = 20000
MAX_LINE = 12000
MAX_WINDOW_LINES = 400000
MAX_UNLOCATED = 20
TAG = re.compile(br"^[A-Za-z][A-Za-z0-9_]{2,}$")
BASES = re.compile(br"^[ACGTNacgtn]+$")
NUMBER = re.compile(br"^-?[0-9]+(\.[0-9]+)?(e-?[0-9]+)?$")
COMPLEMENT = bytes.maketrans(b"ACGTN", b"TGCAN")
# kinds of tags: 1 counted only, 2 READ_LENGTH, 3 first value, 4 summed, 5 TOTAL, 6 extension
KINDS = {b"READ_LENGTH": 2, b"TOTAL": 5}
KINDS.update((t.encode(), 3) for t in VALUE)
KINDS.update((t.encode(), 4) for t in SUM)
KINDS.update((t.encode(), 6) for t in EXT_TAGS)
IN_STEPS = set(t.encode() for t in VALUE + SUM + COUNT + LEFT_OUT)
TWO_WORDS = b"AVERAGE_HIGH_SCORE_matches_NP"


def contigs_of(path):
    """Name -> sequence (upper case, bytes) of a FASTA file."""
    found = {}
    name = None
    parts = []
    with open(path, "rb") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(b">"):
                if name is not None:
                    found[name] = b"".join(parts).upper()
                fields = line[1:].split()
                name = fields[0].decode("ascii", "replace") if fields else ""
                parts = []
            elif line and name is not None:
                parts.append(line)
    if name is not None:
        found[name] = b"".join(parts).upper()
    return found


def windows_of(path, run):
    """Contig -> [(window, low, high)] for the rows of WINDOWS.tsv of this run."""
    by_contig = {}
    rows = []
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            if row.get("run") != run:
                continue
            flank = int(row["flank"])
            rows.append(row["id"])
            by_contig.setdefault(row["contig"], []).append((row["id"], int(row["start"]) - flank, int(row["end"]) + flank))
    return by_contig, rows


def nearest(contig, needle, expected):
    """Position of NEEDLE in CONTIG at EXPECTED, else the nearest one within NEAR bases, else -1."""
    if expected >= 0 and contig.startswith(needle, expected):
        return expected
    low = max(0, expected - NEAR)
    high = expected + NEAR + len(needle)
    best = -1
    p = contig.find(needle, low, high)
    tries = 0
    while p >= 0 and tries < 200:
        if best < 0 or abs(p - expected) < abs(best - expected):
            best = p
        p = contig.find(needle, p + 1, high)
        tries += 1
    return best


def locate(contig, ext, previous):
    """Where the extension lies in the contig: (start, end, strand, match, probe offset, search, shift)."""
    length = len(ext)
    if length < MIN_PROBE:
        return ("NA", "NA", "NA", "short", "NA", "NA", "NA")
    size = min(PROBE, length)
    offsets = []
    for offset in (0, max(0, length // 2 - size // 2), length - size):
        if offset not in offsets:
            offsets.append(offset)
    reverse = ext.translate(COMPLEMENT)[::-1]
    found = None
    if previous is not None:
        p_start, p_end, p_strand = previous
        for offset in offsets:
            if p_strand == "+":
                p = nearest(contig, ext[offset:offset + size], p_end + offset)
                if p >= 0:
                    found = (p - offset, "+", offset, "near")
            else:
                # the reverse complement of the probe ends OFFSET bases before the previous start
                p = nearest(contig, reverse[length - offset - size:length - offset], p_start - offset - size)
                if p >= 0:
                    found = (p + size + offset - length, "-", offset, "near")
            if found:
                break
    if found is None:
        for offset in offsets:
            plus = contig.find(ext[offset:offset + size])
            minus = contig.find(reverse[length - offset - size:length - offset])
            if plus < 0 and minus < 0:
                continue
            search = "whole_both" if plus >= 0 and minus >= 0 else "whole"
            if plus >= 0 and (minus < 0 or previous is None or previous[2] == "+"):
                found = (plus - offset, "+", offset, search)
            else:
                found = (minus + size + offset - length, "-", offset, search)
            break
    if found is None:
        return ("NA", "NA", "NA", "none", "NA", "NA", "NA")
    start, strand, offset, search = found
    end = start + length
    whole = start >= 0 and contig[start:end] == (ext if strand == "+" else reverse)
    shift = "NA"
    if previous is not None and previous[2] == strand:
        shift = start - previous[1] if strand == "+" else previous[0] - end
    return (start, end, strand, "full" if whole else "probe", offset, search, shift)


def cut(line):
    if len(line) > MAX_LINE:
        return line[:MAX_LINE // 2] + ("...[%d characters left out]..." % (len(line) - MAX_LINE)).encode() + line[-MAX_LINE // 2:]
    return line


class Outputs(object):
    def __init__(self, outdir, with_windows):
        self.outdir = outdir
        self.steps = gzip.open(os.path.join(outdir, "steps.tsv.gz"), "wb", 6)
        self.tags = gzip.open(os.path.join(outdir, "step_tags.tsv.gz"), "wb", 6)
        self.logs = open(os.path.join(outdir, "logs.tsv"), "w")
        self.windows = open(os.path.join(outdir, "windows.tsv"), "w") if with_windows else None
        header = ["log", "step", "first_line", "lines", "read_length", "ext_tag", "ext_length", "contig_start",
                  "contig_end", "strand", "match", "probe_offset", "search", "shift"]
        for tag in VALUE:
            header.append(tag)
            if tag == "AVERAGE_HIGH_SCORE_matches_NP":
                header.append(tag + "_2")
        header += ["sum_" + tag for tag in SUM]
        header += ["sep_hap_lines", "sep_hap_total_sum", "sep_hap_total_min", "sep_hap_gap_top", "sep_hap_top_under_70",
                   "resolve_lines", "resolve_with_base", "resolve_n"]
        header += ["n_" + tag for tag in COUNT]
        self.steps.write(("\t".join(header) + "\n").encode())
        self.tags.write(b"log\tstep\ttag\tcount\n")
        self.logs.write("log\tmember\tseed\tcontig\tcontig_length\tbytes\tlines\tlines_before_first_step\tsteps\t"
                        "first_read_length\tlast_read_length\tsteps_with_extension\tlocated_full\tlocated_probe\t"
                        "not_located\tplus\tminus\n")
        if self.windows:
            self.windows.write("window\tlog\tmember\tsteps\tlines\tfirst_step\tlast_step\tstopped_at_line_limit\n")

    def close(self):
        for handle in (self.steps, self.tags, self.logs, self.windows):
            if handle:
                handle.close()


def number(word):
    """A number as the log prints it; with decimals, rounded to two places."""
    if not NUMBER.match(word):
        return b"NA"
    if b"." in word or b"e" in word:
        return ("%.2f" % float(word)).encode()
    return word


class Log(object):
    """What is kept from one step of a per-seed log to the next, and the writing of a step."""

    def __init__(self, index, name, contigs, windows, out):
        self.index = index
        self.name = name
        self.out = out
        stem = os.path.basename(name)
        if stem.endswith(".txt"):
            stem = stem[:-4]
        self.seed = stem.rsplit("_", 1)[-1]
        self.contig_name = "NA"
        self.contig = None
        if contigs is not None:
            for candidate in ([self.seed] if self.seed.endswith("b") else [self.seed, self.seed + "b"]):
                if candidate in contigs:
                    self.contig_name, self.contig = candidate, contigs[candidate]
                    break
        self.wanted = windows.get(self.contig_name, []) if windows else []
        self.window_files = {}
        self.window_stats = {}
        self.previous = None
        self.last_selected = []
        self.unlocated_run = 0
        self.totals = {"ext": 0, "full": 0, "probe": 0, "none": 0, "+": 0, "-": 0}
        self.value_tags = [t.encode() for t in VALUE]
        self.sum_tags = [t.encode() for t in SUM]
        self.count_tags = [t.encode() for t in COUNT]

    def finish(self, step, first_line, last_line, read_length, counts, values, second, sums, hap, resolve, ext, ext_tag, buf):
        """Write the step that just ended."""
        out = self.out
        if step == 0:
            for tag in sorted(counts):
                out.tags.write(b"%d\t0\t%s\t%d\n" % (self.index, tag, counts[tag]))
            return
        where = ("NA",) * 7
        if ext is not None:
            self.totals["ext"] += 1
            if self.contig is not None:
                where = locate(self.contig, ext, self.previous)
        located = where[3] in ("full", "probe")
        if located:
            self.totals[where[3]] += 1
            self.totals[where[2]] += 1
            self.previous = (where[0], where[1], where[2])
        else:
            if where[3] == "none":
                self.totals["none"] += 1
            self.previous = None
        lines = last_line - first_line + 1
        row = [str(self.index), str(step), str(first_line), str(lines), read_length.decode(), ext_tag.decode(),
               "NA" if ext is None else str(len(ext))] + [str(v) for v in where]
        for tag in self.value_tags:
            row.append(values.get(tag, b"NA").decode())
            if tag == TWO_WORDS:
                row.append(second.decode())
        for tag in self.sum_tags:
            row.append("%.2f" % sums[tag] if tag in sums else "NA")
        row += [str(hap[0]), str(hap[1]), "NA" if hap[2] < 0 else str(hap[2]), str(hap[3]), str(hap[4]),
                str(resolve[0]), str(resolve[1]), str(resolve[2])]
        for tag in self.count_tags:
            row.append(str(counts.get(tag, 0)))
        out.steps.write(("\t".join(row) + "\n").encode())
        for tag in sorted(counts):
            if tag not in IN_STEPS:
                out.tags.write(b"%d\t%d\t%s\t%d\n" % (self.index, step, tag, counts[tag]))
        if not self.wanted:
            return
        if located:
            selected = [w[0] for w in self.wanted if where[0] < w[2] and where[1] > w[1]]
            self.unlocated_run = 0
        else:
            self.unlocated_run += 1
            selected = self.last_selected if self.unlocated_run <= MAX_UNLOCATED else []
        for window in selected:
            stats = self.window_stats.setdefault(window, [0, 0, step, step, "no"])
            if stats[1] >= MAX_WINDOW_LINES:
                stats[4] = "yes"
                continue
            handle = self.window_files.get(window)
            if handle is None:
                handle = gzip.open(os.path.join(out.outdir, "windows", "%s.%s.txt.gz" % (window, self.seed)), "wb", 6)
                self.window_files[window] = handle
            handle.write(("# step %d, lines %d to %d, READ_LENGTH %s, extension in %s: %s %s %s (%s)\n" % (
                step, first_line, last_line, read_length.decode(), self.contig_name, where[0], where[1], where[2],
                where[3])).encode())
            number_of_line = first_line
            for text in buf:
                handle.write(b"%d\t%s\n" % (number_of_line, cut(text)))
                number_of_line += 1
            stats[0] += 1
            stats[1] += lines
            stats[3] = step
        self.last_selected = selected

    def close_windows(self):
        for handle in self.window_files.values():
            handle.close()
        self.window_files = {}

    def close(self, size, lines, before_first, steps, first_length, last_length):
        self.close_windows()
        totals = self.totals
        self.out.logs.write("\t".join(str(v) for v in (
            self.index, self.name, self.seed, self.contig_name, "NA" if self.contig is None else len(self.contig),
            size, lines, before_first, steps, first_length, last_length, totals["ext"], totals["full"],
            totals["probe"], totals["none"], totals["+"], totals["-"])) + "\n")
        if self.out.windows:
            for window in sorted(self.window_stats):
                stats = self.window_stats[window]
                self.out.windows.write("%s\t%d\t%s\t%d\t%d\t%d\t%d\t%s\n" % (
                    window, self.index, self.name, stats[0], stats[1], stats[2], stats[3], stats[4]))


def read_log(index, name, size, stream, contigs, windows, out):
    """Read one per-seed log and write its lines of the tables. Returns its number of lines."""
    log = Log(index, name, contigs, windows, out)
    try:
        return read_lines(log, stream, size)
    finally:
        log.close_windows()


def read_lines(log, stream, size):
    """The loop over the lines of one log."""
    keep = bool(log.wanted)
    kinds = dict(KINDS)
    n = 0
    step = 0
    first_line = 1
    before_first = 0
    read_length = b"NA"
    first_length = last_length = "NA"
    counts = {}
    values = {}
    sums = {}
    second = b"NA"
    hap = [0, 0, -1, 0, 0]      # lines, sum of TOTAL, smallest TOTAL, GAP on top, top under 70 %
    resolve = [0, 0, 0]         # lines, with a base, base N
    ext = None
    ext_tag = b"NA"
    buf = []
    for raw in stream:
        line = raw.rstrip()
        i = line.rfind(b" ")
        j = line.rfind(b"\t")
        if j > i:
            i = j
        tag = line[i + 1:]
        kind = kinds.get(tag)
        if kind is None:
            if len(tag) >= 3 and TAG.match(tag) and not BASES.match(tag):
                kind = 1
                if len(tag) <= 48 and len(kinds) < 100000:
                    kinds[tag] = 1
            else:
                kind = 0
        if kind == 2:
            # this line starts a step: the lines before it belong to the step before
            log.finish(step, first_line, n, read_length, counts, values, second, sums, hap, resolve, ext, ext_tag, buf)
            step += 1
            first_line = n + 1
            words = line[:i].split() if i >= 0 else []
            read_length = number(words[0]) if words else b"NA"
            if step == 1:
                before_first = n
                first_length = read_length.decode()
            last_length = read_length.decode()
            counts = {}
            values = {}
            sums = {}
            second = b"NA"
            hap = [0, 0, -1, 0, 0]
            resolve = [0, 0, 0]
            ext = None
            ext_tag = b"NA"
            buf = []
        n += 1
        if keep:
            buf.append(line)
        if kind == 0:
            if tag == b"N" and line.endswith(b" RESOLVE N"):
                resolve[0] += 1
                words = line.split()
                if len(words) == 4:
                    resolve[1] += 1
                    if words[1] == b"N":
                        resolve[2] += 1
            continue
        counts[tag] = counts.get(tag, 0) + 1
        if kind < 3:
            continue
        words = line[:i].split() if i >= 0 else []
        if kind == 3:
            if tag not in values:
                values[tag] = number(words[0]) if words else b"NA"
                if tag == TWO_WORDS:
                    second = number(words[1]) if len(words) > 1 else b"NA"
        elif kind == 4:
            if words and NUMBER.match(words[0]):
                sums[tag] = sums.get(tag, 0.0) + float(words[0])
        elif kind == 5:
            if len(words) == 11:
                try:
                    five = (int(words[0]), int(words[2]), int(words[4]), int(words[6]), int(words[8]))
                    total = int(words[10])
                except ValueError:
                    continue
                hap[0] += 1
                hap[1] += total
                if hap[2] < 0 or total < hap[2]:
                    hap[2] = total
                top = max(five)
                if five[4] == top and top > 0:
                    hap[3] += 1
                if total > 0 and top * 10 < total * 7:
                    hap[4] += 1
        elif kind == 6:
            if not words:
                ext, ext_tag = b"", tag
            elif BASES.match(words[-1]):
                ext, ext_tag = words[-1].upper(), tag
    log.finish(step, first_line, n, read_length, counts, values, second, sums, hap, resolve, ext, ext_tag, buf)
    log.close(size, n, before_first if step else n, step, first_length, last_length)
    return n


def main(argv):
    parser = argparse.ArgumentParser(description="One line per step of NOVOLoci's per-seed logs (see the top of the script).")
    parser.add_argument("archive")
    parser.add_argument("outdir")
    parser.add_argument("--contigs")
    parser.add_argument("--windows")
    parser.add_argument("--run")
    args = parser.parse_args(argv[1:])
    if args.windows and not args.run:
        parser.error("--windows needs --run")
    os.makedirs(args.outdir, exist_ok=True)
    contigs = contigs_of(args.contigs) if args.contigs else None
    windows, asked = (windows_of(args.windows, args.run) if args.windows else ({}, []))
    if args.windows:
        os.makedirs(os.path.join(args.outdir, "windows"), exist_ok=True)
        if contigs is not None:
            for name in sorted(windows):
                if name not in contigs:
                    sys.stderr.write("window on %s: no such contig in %s\n" % (name, args.contigs))
    out = Outputs(args.outdir, bool(args.windows))
    status = 0
    index = 0
    lines = 0

    def stop(signum, frame):
        raise SystemExit(4)
    signal.signal(signal.SIGTERM, stop)
    try:
        with tarfile.open(args.archive, "r|*") as tar:
            for member in tar:
                if not member.isfile() or not os.path.basename(member.name).startswith("log_extended_"):
                    continue
                index += 1
                try:
                    lines += read_log(index, member.name, member.size, tar.extractfile(member), contigs, windows, out)
                except Exception as error:  # report, and go on with the next log
                    sys.stderr.write("FAILED on %s: %s: %s\n" % (member.name, type(error).__name__, error))
                    status = 1
    except (OSError, IOError, tarfile.TarError, EOFError) as error:
        sys.stderr.write("MISSING or unreadable: %s (%s)\n" % (args.archive, error))
        status = 1
    except SystemExit:
        sys.stderr.write("STOPPED by a signal in the log number %d: the tables are incomplete\n" % index)
        status = 4
    out.close()
    sys.stderr.write("%d logs, %d lines, %d windows asked for this run\n" % (index, lines, len(asked)))
    return status


if __name__ == "__main__":
    sys.exit(main(sys.argv))
