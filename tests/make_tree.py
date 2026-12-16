#!/usr/bin/env python3
"""Stand-in for the AMA-15_v2 folder, for tests/run_batch1_test.sh.

Usage: make_tree.py V2 HOME

Writes a small WP2/ and WP3/ tree with the kinds of files that batch 1 reads (raw contig files,
run directories with and without archives of per-seed files, a merge-only directory, tables of
WP3 next to files that must not be copied) and job logs in HOME.
"""
import gzip
import io
import os
import random
import sys
import tarfile

random.seed(1)


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as out:
        out.write(text)


def seq(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def fasta(records, newline_at_end=True):
    out = []
    for name, s in records:
        out.append(">" + name)
        out.extend(s[i:i + 150] for i in range(0, len(s), 150))
    text = "\n".join(out)
    return text + "\n" if newline_at_end else text


def tar_gz(path, members):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with tarfile.open(path, "w:gz") as tar:
        for name, text, mtime in members:
            data = text.encode()
            info = tarfile.TarInfo("./" + name)
            info.size = len(data)
            info.mtime = mtime
            tar.addfile(info, io.BytesIO(data))


def main(v2, home):
    wp2, wp3 = os.path.join(v2, "WP2"), os.path.join(v2, "WP3")
    # Raw contigs: c1 with 30 CCCTAA at its start and 5 Ns, c2 with 12 TTAGGG at its end, c3 cut
    # in the middle of a line (no line break at the end of the file).
    c1 = "CCCTAA" * 30 + seq(4000) + "N" * 5 + seq(815)
    c2 = seq(3000) + "TTAGGG" * 12
    c3 = seq(1000)
    snap = os.path.join(wp2, "raw_snapshots", "AMA15_WP2_novoloci_runA.AAAAAA", "run")
    write(os.path.join(snap, "assembly_raw_AMA15_runA.fasta"),
          fasta([("10a1a1b", c1), ("10a2a1b", c2), ("11a3a2b", c3)], newline_at_end=False))
    # Run A: every file, with archives of per-seed files.
    run_a = os.path.join(wp2, "runA")
    write(os.path.join(run_a, "AMA15_runA.config"), "Project name          = AMA15_runA\n")
    write(os.path.join(run_a, "versions.txt"), "image sha256 0000\n")
    write(os.path.join(run_a, "summary.txt"), "label runA; NOVOLoci status 137\n")
    write(os.path.join(run_a, "novoloci.err"), "")
    write(os.path.join(run_a, "novoloci.out"), "Seed 1: 10a1a1\n10a1a1 ALREADY_ASSEMBLED\n")
    write(os.path.join(run_a, "log_AMA15_runA.txt"), "Start Assembly...\nSeed 1: 10a1a1\n")
    log1 = "".join("%d READ_LENGTH\n" % (1000 + 10 * i) for i in range(5000))
    log1 += "4 COUNT_ASS\n61000 ALREADY_ASSEMBLED\n"
    log2 = "17 READ_END\nACGT LOW_SCORE_STOP\n"
    tar_gz(os.path.join(run_a, "log_extended.tar.gz"),
           [("log_extended_AMA15_runA_10a1a1.txt", log1, 1765500000),
            ("log_extended_AMA15_runA_10a1a1b.txt", log2, 1765503600)])
    tar_gz(os.path.join(run_a, "contigs_tmp.tar.gz"),
           [("contigs_tmp_10a1a1_AMA15_runA.fasta", fasta([("10a1a1", c1)]), 1765503600)])
    # Run B: no archive, no main log, a standard output of 3.3 MB, larger than MAX_COPY of the test.
    run_b = os.path.join(wp2, "runB")
    write(os.path.join(run_b, "AMA15_runB.config"), "Project name          = AMA15_runB\n")
    write(os.path.join(run_b, "novoloci.err"), "File is not accessible\n")
    write(os.path.join(run_b, "novoloci.out"),
          "".join("%d READ_LENGTH\n" % i for i in range(200000)) + "10a9a1 ALREADY_ASSEMBLED\n")
    # Merge-only directory.
    merge = os.path.join(wp2, "merge_only", "m1")
    write(os.path.join(merge, "summary.txt"), "merging step 725 s\n")
    write(os.path.join(merge, "novoloci.out"), "[PRE-PASS] round 1 KEEP 10a2a1b\n")
    write(os.path.join(merge, "assembly_final_m1.fasta"), fasta([("10a1a1b", c1)]))
    # WP3: tables to copy, sequence and alignment files to leave.
    write(os.path.join(wp3, "m2m_classes", "c1", "c1.contigs.tsv"), "contig\tlength\n10a1a1b\t5000\n")
    test = os.path.join(wp3, "read_test", "r1")
    os.makedirs(test, exist_ok=True)
    with gzip.open(os.path.join(test, "whole.windows.tsv.gz"), "wt") as out:
        out.write("contig\tstart\tdepth\n10a1a1b\t0\t31.6\n")
    write(os.path.join(test, "whole.bam"), "not a BAM file\n")
    write(os.path.join(test, "r1.reduced.fasta"), fasta([("10a1a1b", c1)]))
    asm = os.path.join(wp3, "assemblies", "it1")
    write(os.path.join(asm, "it1.fasta"), fasta([("10a1a1b", c1)]))
    write(os.path.join(asm, "it1.fasta.fai"), "10a1a1b\t5000\t9\t150\t151\n")
    place = os.path.join(wp3, "place_on_it1", "runA")
    os.makedirs(place, exist_ok=True)
    with gzip.open(os.path.join(place, "runA.vs_target.paf.gz"), "wt") as out:
        out.write("10a1a1b\t5000\t0\t5000\t+\t10a1a1b\t5000\t0\t5000\t5000\t5000\t60\n")
    write(os.path.join(place, "runA.target_tiling.tsv"), "v1_sequence\tcontig\n10a1a1b\t10a1a1b\n")
    os.makedirs(os.path.join(wp3, "self_m2m_it1", "alignment"), exist_ok=True)
    # Job logs in the home directory.
    write(os.path.join(home, "AMA15_WP2_novoloci_runA_111.out"), "[2026-12-11 09:39:40] NOVOLoci 1.0\n")
    write(os.path.join(home, "AMA15_WP3_read_test_r1_222.out"), "[2026-12-16 10:00:00] Done\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
