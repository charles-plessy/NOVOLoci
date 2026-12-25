#!/usr/bin/env python3
"""Simulated Nanopore reads for test.sh.
Usage: simulate.py OUTPUT_FOLDER DEPTH [CIRCLE [CIRCLE_DEPTH]]
Reads of two unrelated sequences of 20 and 15 kb, DEPTH times each. (NOVOLoci 1.0, changed or not, gives no contig on two haplotypes of this size
that differ by 2 to 10 %.) CIRCLE: reads of a circular genome are mixed with them, CIRCLE_DEPTH times (default 60): the first sequence of this FASTA
file, or for "random" a sequence of about 17 kb with runs of 8 to 18 A or T. Errors of the reads: 0.5 % of single bases and, in the circle, the
length of runs of 7 or more equal bases.
Writes genome.fasta, reads_r9.4.1@v3.6.fastq.gz ("@" as in the names of Dorado models) and, with a circle, circle.fasta and seed.fasta (the circle
written from another base)."""
import gzip, random, re, sys
out, depth = sys.argv[1], float(sys.argv[2])
circle_from = sys.argv[3] if len(sys.argv) > 3 else None
circle_depth = float(sys.argv[4]) if len(sys.argv) > 4 else 60
r = random.Random(1)
rc = str.maketrans("ACGT", "TGCA")
def bases(k): return "".join(r.choices("ACGT", (3, 2, 2, 3), k=k))
genome = {n: bases(k) for n, k in (("A", 20000), ("B", 15000))}
def noisy(s):
    new = []
    for b in s:
        x = r.random()
        if x < 0.001: continue
        new.append(r.choice("ACGT") if x < 0.004 else b)
        if r.random() < 0.001: new.append(r.choice("ACGT"))
    return "".join(new)
def runs(s):  # other lengths for the runs of equal bases
    return re.sub(r"(.)\1{6,}", lambda m: m[1] * max(5, round(r.gauss(0.97 * len(m[0]), 0.4 + 0.05 * len(m[0])))), s)
reads = []
def sample(s, times, circular=False):
    total = 0
    while total < times * len(s):
        k = min(len(s) - (500 if circular else 0), max(1500, int(r.lognormvariate(8.85, 0.5)))) if len(reads) % 10 else r.randint(200, 900)
        i = r.randint(0, len(s) - 1) if circular else r.randint(0, len(s) - k)
        q = noisy(runs((s + s)[i:i + k]) if circular else s[i:i + k])
        if r.random() < 0.5: q = q.translate(rc)[::-1]
        reads.append((q, "".join(r.choices("#+5?", k=len(q)))))
        total += k
for s in genome.values(): sample(s, depth)
with open(out + "/genome.fasta", "w") as f: f.writelines(f">{n}\n{s}\n" for n, s in genome.items())
if circle_from:
    if circle_from == "random": circle = "".join(bases(r.randint(700, 1300)) + r.choice("AT") * r.randint(8, 18) for _ in range(16))
    else: circle = "".join(l.strip().upper() for l in open(circle_from).read().split(">")[1].split("\n")[1:])
    sample(circle, circle_depth, True)
    with open(out + "/circle.fasta", "w") as f: f.write(f">circle\n{circle}\n")
    turned = circle[20:] + circle[:20]
    with open(out + "/seed.fasta", "w") as f: f.write(">seed\n" + "\n".join(turned[i:i + 70] for i in range(0, len(turned), 70)) + "\n")
    r.shuffle(reads)
with gzip.open(out + "/reads_r9.4.1@v3.6.fastq.gz", "wt", 4) as f:
    for q, quality in reads:
        x = f"{r.getrandbits(128):032x}"
        f.write(f"@{x[:8]}-{x[8:12]}-{x[12:16]}-{x[16:20]}-{x[20:]} qs:f:12\n{q}\n+\n{quality}\n")
print(len(reads), "reads,", sum(len(q) for q, _ in reads), "bases" + (f"; circle of {len(circle)}" if circle_from else ""))
