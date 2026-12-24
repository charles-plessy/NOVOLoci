#!/usr/bin/env python3
"""Stretches of contigs for which log_steps.py keeps the whole lines of the per-seed logs.

Usage:
  windows.py OUT.tsv [--artefacts TABLE.tsv] [--regions TABLE.tsv] [--region-top N]
             [--artefact-flank BASES] [--region-flank BASES]

Both tables are tab-separated with a header line and are read as they are; nothing of them is
kept but the rows written to OUT.tsv.

--artefacts: columns id, run, contig, contig_position. A position is a number or START-END. A
    row can name several contigs and positions, separated by " and " in both columns ("c1 and
    c2", "0-6310 and 75-6403"): one window for each. Rows that do not read so (a list of contigs
    kept elsewhere, "whole contigs") are written to the standard error and left out.
--regions: columns region, novoloci_run, raw_contig, raw_start, raw_end, places, type. For each
    type, the N regions with the most places are taken [N = 10].

OUT.tsv: id, source (artefact or region), run, contig, start, end, flank. log_steps.py keeps the
steps whose sequence overlaps START - FLANK to END + FLANK of the contig [flank: 40,000 bases
for artefacts, 10,000 for regions].

Python 3.2 or later, standard library only.
"""
import argparse
import re
import sys

NUMBER = re.compile(r"^(\d+)$")
RANGE = re.compile(r"^(\d+)\s*-\s*(\d+)$")
NAME = re.compile(r"^[A-Za-z0-9._-]+$")


def table(path, needed):
    """Rows of a tab-separated file as dictionaries; exits if a needed column is absent."""
    with open(path, "r", errors="replace") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        absent = [c for c in needed if c not in header]
        if absent:
            sys.stderr.write("%s: no column %s\n" % (path, ", ".join(absent)))
            sys.exit(1)
        rows = []
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < len(header):
                fields += [""] * (len(header) - len(fields))
            rows.append(dict(zip(header, fields)))
    return rows


def interval(text):
    text = text.strip().replace(",", "")
    match = NUMBER.match(text)
    if match:
        return int(match.group(1)), int(match.group(1))
    match = RANGE.match(text)
    if match:
        a, b = int(match.group(1)), int(match.group(2))
        return min(a, b), max(a, b)
    return None


def main(argv):
    parser = argparse.ArgumentParser(description="Windows of contigs for log_steps.py (see the top of the script).")
    parser.add_argument("out")
    parser.add_argument("--artefacts")
    parser.add_argument("--regions")
    parser.add_argument("--region-top", type=int, default=10)
    parser.add_argument("--artefact-flank", type=int, default=40000)
    parser.add_argument("--region-flank", type=int, default=10000)
    args = parser.parse_args(argv[1:])
    rows = []
    if args.artefacts:
        for row in table(args.artefacts, ("id", "run", "contig", "contig_position")):
            contigs = [c.strip() for c in row["contig"].split(" and ")]
            places = [interval(p) for p in row["contig_position"].split(" and ")]
            if len(contigs) != len(places) or None in places or not all(NAME.match(c) for c in contigs):
                sys.stderr.write("artefact %s left out: no contig with a position (%s; %s)\n"
                                 % (row["id"], row["contig"], row["contig_position"]))
                continue
            for i, (contig, place) in enumerate(zip(contigs, places)):
                name = row["id"] if len(contigs) == 1 else "%s.%d" % (row["id"], i + 1)
                rows.append((name, "artefact", row["run"].strip(), contig, place[0], place[1], args.artefact_flank))
    if args.regions:
        by_type = {}
        for row in table(args.regions, ("region", "novoloci_run", "raw_contig", "raw_start", "raw_end", "places", "type")):
            try:
                found = (int(row["places"]), int(row["raw_start"]), int(row["raw_end"]))
            except ValueError:
                sys.stderr.write("region %s left out: places, raw_start or raw_end is not a number\n" % row["region"])
                continue
            by_type.setdefault(row["type"], []).append((found[0], row["region"], row, found[1], found[2]))
        for kind in sorted(by_type):
            ranked = sorted(by_type[kind], key=lambda r: (-r[0], r[1]))
            for places, name, row, a, b in ranked[:args.region_top]:
                rows.append((name, "region", row["novoloci_run"].strip(), row["raw_contig"].strip(),
                             min(a, b), max(a, b), args.region_flank))
    seen = set()
    with open(args.out, "w") as out:
        out.write("id\tsource\trun\tcontig\tstart\tend\tflank\n")
        for row in rows:
            name = re.sub(r"[^A-Za-z0-9._-]", "_", row[0])
            if name in seen:
                sys.stderr.write("window %s left out: the name is there twice\n" % name)
                continue
            seen.add(name)
            out.write("\t".join([name] + [str(v) for v in row[1:]]) + "\n")
    sys.stderr.write("%d windows\n" % len(seen))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
