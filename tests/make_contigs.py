#!/usr/bin/env python3
"""A small raw assembly for the test of batch1b/: pairs of contigs with known relations.

Usage: make_contigs.py RAW.fasta

Random sequence, fixed seed. In each pair the first contig is named so that it sorts first.
  11a1001a1b, 12a1002a1b   the second is 100 kb of the first, same strand, identical
  13a1003a1b, 14a1004a1b   the second is 100 kb of the first, other strand, identical
  15a1005a1b, 16a1006a1b   100 kb of the first with 10 substitutions (0.010 %)
  17a1007a1b, 18a1008a1b   200 kb of the first with 100 substitutions (0.05 %)
  19a1009a1b, 20a1010a1b   two 250-kb sequences 2.5 % apart (two haplotypes)
  21a1011a1b, 22a1012a1b   two 200-kb contigs that overlap by 50 kb at their ends, identical
  23a1013a1b, 24a1014a1b   the first 100 kb of the first with 8 substitutions (0.008 %), and
                           6 N at the same places in both
  25a1015a1b, 26a1016a1b   100 kb of the first with 1,000 substitutions (1 %)

Python 3.6 or later, standard library only.
"""
import random
import sys

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def main(path):
    rng = random.Random(20261222)

    def rand(n):
        return [rng.choice("ACGT") for _ in range(n)]

    def substitute(seq, count, lo, hi):
        seq = list(seq)
        for p in rng.sample(range(lo, hi), count):
            seq[p] = rng.choice([c for c in "ACGT" if c != seq[p]])
        return seq

    contigs = []
    h = rand(300000)
    contigs += [("11a1001a1b", h), ("12a1002a1b", h[100000:200000])]
    h = rand(300000)
    contigs += [("13a1003a1b", h), ("14a1004a1b", list("".join(h[100000:200000]).translate(COMPLEMENT)[::-1]))]
    h = rand(300000)
    contigs += [("15a1005a1b", h), ("16a1006a1b", substitute(h[100000:200000], 10, 5000, 95000))]
    h = rand(300000)
    contigs += [("17a1007a1b", h), ("18a1008a1b", substitute(h[50000:250000], 100, 5000, 195000))]
    h = rand(250000)
    contigs += [("19a1009a1b", h), ("20a1010a1b", substitute(h, 6250, 0, 250000))]
    g = rand(350000)
    contigs += [("21a1011a1b", g[:200000]), ("22a1012a1b", g[150000:])]
    h = rand(300000)
    places = rng.sample(range(5000, 95000), 14)
    c = list(h[:100000])
    for p in places[:8]:
        c[p] = rng.choice([x for x in "ACGT" if x != c[p]])
    for p in places[8:]:
        c[p] = "N"
        h[p] = "N"
    contigs += [("23a1013a1b", h), ("24a1014a1b", c)]
    h = rand(300000)
    contigs += [("25a1015a1b", h), ("26a1016a1b", substitute(h[100000:200000], 1000, 5000, 95000))]
    with open(path, "w") as out:
        for name, seq in contigs:
            seq = "".join(seq)
            out.write(">%s\n" % name)
            for i in range(0, len(seq), 150):
                out.write(seq[i:i + 150] + "\n")
    print("%d contigs, %d bases" % (len(contigs), sum(len(s) for _, s in contigs)))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.stderr.write(__doc__)
        sys.exit(2)
    main(sys.argv[1])
