#!/usr/bin/env python3
"""Stand-in for the AMA-15_v2 folder and for the tables of the assembly repository, for
tests/run_batch2_test.sh.

Usage: make_tree2.py V2 TABLES

Writes, with sequences made here (fixed seed):
  V2/release/diploid.fasta       two haplotypes of one 80-kb arm. arm_h1 holds a 3-kb stretch
      twice on the same strand (10,000 and 50,000) and a 2-kb stretch twice on opposite strands
      (20,000 and 60,000). arm_h2 is arm_h1 with one base in 50 changed, except between 30,000
      and 36,000, and without the 500 bases from 40,000.
  V2/WP2/raw_snapshots/...       raw contigs of three snapshots: runA (a contig that lacks 300
      bases of arm_h1, has 120 bases more and 3 other bases; a contig on the other strand of
      arm_h2; a contig made of a stretch of each haplotype; a contig of other sequence),
      runA_rep2 and runB (no run directory of these names).
  V2/WP2/runA/log_extended.tar.gz   per-seed logs whose steps add stretches of the first contig
      of runA, with one step whose stretch has a changed base, one whose stretch is not in the
      contig, one that starts 1,500 bases before the end of the step before, and a log of a seed
      without contig.
  V2/WP2/runC/                   a run directory without archive of logs.
  TABLES/artefacts.tsv, regions.tsv, release.md5
  TABLES/expected.json           what tests/check_batch2.py compares the archive with.
"""
import hashlib
import io
import json
import os
import random
import sys
import tarfile

random.seed(2)
COMPLEMENT = str.maketrans("ACGT", "TGCA")
NEXT = str.maketrans("ACGT", "CGTA")


def seq(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def rc(s):
    return s.translate(COMPLEMENT)[::-1]


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as out:
        out.write(text)


def fasta(records):
    out = []
    for name, s in records:
        out.append(">" + name)
        out.extend(s[i:i + 150] for i in range(0, len(s), 150))
    return "\n".join(out) + "\n"


def tar_gz(path, members):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with tarfile.open(path, "w:gz") as tar:
        for name, text in members:
            data = text.encode()
            info = tarfile.TarInfo("./" + name)
            info.size = len(data)
            info.mtime = 1765500000
            tar.addfile(info, io.BytesIO(data))


def step_lines(length, ext, seed, tag="EXT0", extra=()):
    """The lines of one step: a fixed set with known values, then the extension."""
    lines = [
        "%d READ_LENGTH" % length, "0.002 TIME0", "20 LAST_1000_matches_EXTRA", "", "0.3 TIME1",
        "70 LAST_1000_matches", "91a111a1 ID 50000 READ_TRIM",
        "read_full=60000 read_trimmed=9000 assembly_growth=7000 ref_full=65000 READ_TRIM_LENGTHS",
        "91a111a1 50000 10000 READ_WINDOW", "92a222a2 ID", "8000 LENGTH_MATCH", "93a333a1 REVERSE",
        "REDO LIST", "---------", "94a444a1\t", "95a555a1\t500", "",
        "18 REF_END_REJECTION", "9 READ_START_POS_REJECTION", "0 NO_HIT_REJECTION", "0 ALMOST_NO_HIT_REJECTION",
        "0 ACCURACY_REJECTION", "2 EXT_TOO_SHORT", "0 READ_POS_DISCONTINUOUS_REJECTION", "0 OVERLAP_TOO_SHORT",
        "0 MULTI_MATCH_REJECTION", "0 SKIPPED_MATCHES", "30 HIGH_SCORE_matches", "",
        "25.5\t3 AVERAGE_HIGH_SCORE_matches_NP", "0.7 TIME_BLAST2", "", "12000.4567 AVERAGE_LENGTH", "0 EXT_COUNT",
        " MERGE1", "2200 SHORTEST_EXT", "7000 LENGTH_EXTENSION", "900 LENGTH_EXTENSION_PART", "0.5 TIME_MAFFT",
        "20 SKIP_LENGTH", "0.25 TIME_MAFFT", "", "24 SEP_HAP", "0 A 23 C 0 T 0 G 7 GAP 30 TOTAL", "",
        "6 SNR_READ_AHEAD", "0.68 C RESOLVE N", "", "31 SEP_HAP", "3 A 0 C 0 T 0 G 9 GAP 12 TOTAL", "0.68  RESOLVE N",
        "40 SEP_HAP", "5 A 4 C 0 T 0 G 1 GAP 10 TOTAL", "0.7 N RESOLVE N", "29 RANK1  29 RANK2 ", "ACGTACGTAC",
    ]
    lines.extend(extra)
    if ext is not None:
        lines.append("%s %s" % (ext, tag))
    lines += ["7.6 TIME_CONSENSUS", "8.7 TIME_ITERATION", "", "4", "", "", "%s SEED_exists" % seed, ""]
    return lines


def main(v2, tables):
    # the release
    base = seq(80000)
    h1 = list(base)
    h1[50000:53000] = base[10000:13000]
    h1[60000:62000] = rc(base[20000:22000])
    h1 = "".join(h1)
    h2 = list(h1)
    for p in range(25, 80000, 50):
        if not 30000 <= p < 36000:
            h2[p] = h1[p].translate(NEXT)
    h2 = "".join(h2)
    identical_start = max(p for p in range(25, 30000, 50)) + 1
    identical_end = min(p for p in range(36025, 80000, 50))
    h2 = h2[:40000] + h2[40500:]
    release = os.path.join(v2, "release", "diploid.fasta")
    text = fasta([("arm_h1", h1), ("arm_h2", h2), ("tiny", seq(300))])
    write(release, text)
    write(os.path.join(tables, "release.md5"),
          "%s  other.fasta\n%s  diploid.fasta\n" % ("0" * 32, hashlib.md5(text.encode()).hexdigest()))

    # raw contigs of runA
    c1 = list(h1[2000:32000])
    for offset in (5000, 14000, 24000):
        c1[offset] = c1[offset].translate(NEXT)
    c1 = "".join(c1)
    extra = seq(120)
    # without arm_h1 17,000 to 17,300 (offsets 15,000 to 15,300), and 120 bases more before arm_h1 27,000
    c1 = c1[:15000] + c1[15300:25000] + extra + c1[25000:]
    c2 = rc(h2[35000:70000])
    c3 = h1[66000:76000] + h2[2000:12000]
    c4 = seq(5000)
    wp2 = os.path.join(v2, "WP2")
    write(os.path.join(wp2, "raw_snapshots", "AMA15_WP2_novoloci_runA.AAAAAA", "run", "assembly_raw_AMA15_runA.fasta"),
          fasta([("10a1a1b", c1), ("10a2a1b", c2), ("11a3a2b", c3), ("12a4a1b", c4)]))
    b1 = list(h2)
    for p in (1000, 70000):
        b1[p] = b1[p].translate(NEXT)
    write(os.path.join(wp2, "raw_snapshots", "AMA15_WP2_novoloci_runB.BBBBBB", "run", "assembly_raw_AMA15_runB.fasta"),
          fasta([("20a1a1b", "".join(b1))]))
    write(os.path.join(wp2, "raw_snapshots", "AMA15_WP2_novoloci_runA_rep2.CCCCCC", "run", "assembly_raw_AMA15_runA_rep2.fasta"),
          fasta([("30a1a1b", h1[0:20000])]))
    os.makedirs(os.path.join(wp2, "merge_only", "m1"), exist_ok=True)
    write(os.path.join(wp2, "runC", "AMA15_runC.config"), "Project name          = AMA15_runC\n")
    write(os.path.join(wp2, "runA", "AMA15_runA.config"), "Project name          = AMA15_runA\n")

    # per-seed logs of the contig 10a1a1b (29,820 bases): its first 14,000 bases come from the
    # forward log (on the other strand), the rest from the back log
    limit = 14000
    forward = rc(c1[:limit])
    expected_steps = []   # log, step, read_length, ext_length, start, end, strand, match, search, shift

    lines = ["", "1", "", "10a1a1 SEED_exists", ""]
    step = 0
    for length in (3000, 5000, 7000, 9000, 11000, 13000):
        step += 1
        ext = forward[length:length + 2000]
        match = "full"
        if length == 7000:
            ext = ext[:1000] + ext[1000].translate(NEXT) + ext[1001:]
            match = "probe"
        lines += step_lines(length, ext, "10a1a1", extra=("3 LONG_REP_TEST", "5 LONG_REP_TEST", "x FULL_RESET") if length == 5000 else ())
        expected_steps.append(["10a1a1", step, length, len(ext), limit - length - len(ext), limit - length, "-",
                               match, "whole" if step == 1 else "near", "NA" if step == 1 else 0])
    step += 1
    lines += step_lines(14000, "", "10a1a1", tag="BEST_EXT_END", extra=("LENGTH_MAX END_TRIGGER",))
    expected_steps.append(["10a1a1", step, 14000, 0, "NA", "NA", "NA", "short", "NA", "NA"])
    log_forward = "\n".join(lines) + "\n"

    lines = ["", "1", "", "10a1a1b SEED_exists", ""]
    step = 0
    wrong = seq(2000)
    plan = [(14000, c1[14000:16500], "full", "whole", "NA"), (16500, c1[16500:19000], "full", "near", 0),
            (19000, c1[19000:21500], "full", "near", 0), (21500, wrong, "none", "NA", "NA"),
            (21500, c1[21500:24000], "full", "whole", "NA"), (24000, c1[24000:26500], "full", "near", 0),
            (25000, c1[25000:27500], "full", "near", -1500), (27500, c1[27500:29000], "full", "near", 0),
            (29000, c1[29000:29820], "full", "near", 0)]
    for length, ext, match, search, shift in plan:
        step += 1
        lines += step_lines(length, ext, "10a1a1b")
        located = match != "none"
        expected_steps.append(["10a1a1b", step, length, len(ext), length if located else "NA",
                               length + len(ext) if located else "NA", "+" if located else "NA", match, search, shift])
    step += 1
    lines += step_lines(29820, seq(30), "10a1a1b", tag="BEST_EXT_END")
    expected_steps.append(["10a1a1b", step, 29820, 30, "NA", "NA", "NA", "short", "NA", "NA"])
    log_back = "\n".join(lines) + "\n"

    lines = ["", "99a9a1 SEED_exists"]
    lines += step_lines(2500, seq(1500), "99a9a1") + step_lines(4000, seq(1500), "99a9a1")
    log_other = "\n".join(lines) + "\n"
    expected_steps.append(["99a9a1", 1, 2500, 1500, "NA", "NA", "NA", "NA", "NA", "NA"])
    expected_steps.append(["99a9a1", 2, 4000, 1500, "NA", "NA", "NA", "NA", "NA", "NA"])
    tar_gz(os.path.join(wp2, "runA", "log_extended.tar.gz"),
           [("log_extended_AMA15_runA_10a1a1.txt", log_forward), ("notes.txt", "not a log\n"),
            ("log_extended_AMA15_runA_10a1a1b.txt", log_back), ("log_extended_AMA15_runA_99a9a1.txt", log_other)])

    # tables of the assembly repository
    write(os.path.join(tables, "artefacts.tsv"),
          "id\trun\tcontig\tcontig_position\tkind\n"
          "A1\trunA\t10a1a1b\t20000-21000\tone place\n"
          "A2\trunA\t10a1a1b and 10a2a1b\t100-200 and 300\ttwo places\n"
          "A3\trunA\tcontigs of a list\twhole contigs\tno position\n"
          "A9\trunZ\t5a5a5b\t10\tother run\n")
    write(os.path.join(tables, "regions.tsv"),
          "region\tcontig\tstart\tend\tplaces\ttype\tnovoloci_run\traw_contig\traw_start\traw_end\n"
          "R001\tarm_h1\t7000\t8000\t16\thomopolymers\trunA\t10a1a1b\t5000\t6000\n"
          "R002\tarm_h1\t9000\t9500\t9\thomopolymers\trunA\t10a1a1b\t7000\t7500\n"
          "R003\tarm_h1\t28000\t29000\t15\tall_kinds\trunA\t10a1a1b\t26000\t27000\n")

    expected = {
        "identical_run": [identical_start, identical_end],
        "c1_length": len(c1), "c2_length": len(c2), "c3_length": len(c3), "h2_length": len(h2),
        "steps": expected_steps,
        # windows (artefact flank 1,000, region flank 500, one region per type): window -> seed -> steps
        "windows": {"A1": {"10a1a1b": [3, 4, 5]}, "A2.1": {"10a1a1": [5, 6, 7]},
                    "R001": {"10a1a1": [3, 4]}, "R003": {"10a1a1b": [6, 7]}},
    }
    write(os.path.join(tables, "expected.json"), json.dumps(expected, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
