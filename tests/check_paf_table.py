#!/usr/bin/env python3
"""Checks of batch2/paf_table.py on three alignments written by hand.

Usage: check_paf_table.py WORKDIR     (made here; must not exist)

The sequence s is a 1,000-base stretch twice, then 1,000 other bases with an N. The alignments:
the two copies to each other (one run of 1,000 identical columns); an alignment of s to itself
that starts 100 bases off the diagonal and comes back to it (the 900 columns that align a base to
itself are counted apart and are no identical run); and the reverse strand of a stretch with the
N, against a copy of it that has another base there and lacks 60 bases.
"""
import os
import random
import subprocess
import sys

random.seed(3)
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def main(work):
    os.makedirs(work)
    a = "".join(random.choice("ACGT") for _ in range(1000))
    rest = "".join(random.choice("ACGT") for _ in range(1000))
    rest = rest[:500] + "N" + rest[501:]
    s = a + a + rest
    piece = s[2200:2800]                      # holds the N at 2,500
    other = piece[:300] + "A" + piece[301:400] + piece[460:]   # another base in place of N, 60 bases fewer
    t = other.translate(COMPLEMENT)[::-1]
    with open(os.path.join(work, "s.fasta"), "w") as out:
        out.write(">s\n%s\n>t\n%s\n" % (s, t))
    lines = [
        "s\t3000\t0\t1000\t+\ts\t3000\t1000\t2000\t1000\t1000\t0\ttp:A:S\tcg:Z:1000=",
        "s\t3000\t0\t1000\t+\ts\t3000\t100\t1000\t900\t1000\t0\ttp:A:S\tcg:Z:100I900=",
        # t is the reverse strand of s 2,200-2,800 without 60 bases: on the - strand, s as target
        "t\t540\t0\t540\t-\ts\t3000\t2200\t2800\t539\t600\t60\ttp:A:P\tcg:Z:300=1X99=60D140=",
        "t\t540\t0\t540\t-\ts\t3000\t2200\t2800\t539\t600\t60\ttp:A:P",
    ]
    with open(os.path.join(work, "in.paf"), "w") as out:
        out.write("\n".join(lines) + "\n")
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "batch2", "paf_table.py")
    fasta = os.path.join(work, "s.fasta")
    done = subprocess.run([sys.executable, script, os.path.join(work, "in.paf"), fasta, fasta, os.path.join(work, "out"),
                           "--identical", "500", "--bins", "1000", "--min-gap", "50"], stderr=subprocess.PIPE, universal_newlines=True)

    def table(name):
        rows = [line.split("\t") for line in open(os.path.join(work, "out." + name + ".tsv")).read().splitlines()]
        return [dict(zip(rows[0], row)) for row in rows[1:]]
    ok = []

    def check(name, good, detail=""):
        ok.append(bool(good))
        print("%s: %s%s" % ("ok" if good else "FAILED", name, "" if good else " (%s)" % detail))
    rows = table("alignments")
    check("status 0, three alignments kept, the one without cg tag left out",
          done.returncode == 0 and len(rows) == 3 and "1 without a cg tag" in done.stderr, done.stderr)
    check("the two copies: 1,000 same bases, no column on the diagonal",
          [rows[0][c] for c in ("same", "different", "diagonal_columns")] == ["1000", "0", "0"], str(rows[0]))
    check("the alignment that comes back to the diagonal: 900 same bases, all of them a base aligned to itself, 100 bases of the query alone",
          [rows[1][c] for c in ("same", "diagonal_columns", "query_only_bases", "query_only_runs")] == ["900", "900", "100", "1"], str(rows[1]))
    check("the other strand: 539 same bases, an N against a base, 60 bases of the target alone",
          [rows[2][c] for c in ("strand", "same", "different", "n_both", "n_one", "target_only_bases", "longest_target_only")] ==
          ["-", "539", "0", "0", "1", "60", "60"], str(rows[2]))
    runs = table("identical_runs")
    check("one identical run, that of the two copies; none for the diagonal",
          [[r[c] for c in ("alignment", "length", "query_start", "query_end", "target_start", "target_end")] for r in runs] ==
          [["1", "1000", "0", "1000", "1000", "2000"]], str(runs))
    gaps = table("gaps")
    check("gaps: the 100 bases of the query, and the 60 bases of the target with their place on the forward strand of the query",
          [[g[c] for c in ("alignment", "kind", "length", "query_start", "query_end", "target_start", "target_end")] for g in gaps] ==
          [["2", "query_only", "100", "0", "100", "100", "100"], ["3", "target_only", "60", "140", "140", "2600", "2660"]], str(gaps))
    bins = [b for b in table("bins") if b["alignment"] == "3"]
    check("the third alignment by 1,000 bases of the target: one stretch, with every count",
          [[b[c] for c in ("bin_start", "same", "different", "n_both", "n_one", "query_only_bases", "target_only_bases")] for b in bins] ==
          [["2000", "539", "0", "0", "1", "0", "60"]], str(bins))
    print("%d of %d checks of paf_table.py passed" % (sum(ok), len(ok)))
    return 0 if all(ok) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
