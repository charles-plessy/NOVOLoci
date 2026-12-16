#!/usr/bin/env python3
"""Checks of the archive that batch 1 makes from the stand-in tree of make_tree.py.

Usage: check_batch1.py ARCHIVE.tar.gz

Prints one line per check and exits with 1 if any fails.
"""
import sys
import tarfile


def main(archive):
    with tarfile.open(archive) as tar:
        names = [m.name for m in tar.getmembers() if m.isfile()]
        text = {}
        for m in tar.getmembers():
            if m.isfile() and not m.name.endswith(".gz"):
                text[m.name.split("/", 1)[1]] = tar.extractfile(m).read().decode()
    short = [n.split("/", 1)[1] for n in names]
    checks = []

    def check(label, ok):
        checks.append(ok)
        print("%s: %s" % ("ok" if ok else "FAILED", label))

    rows = [line.split("\t") for line in text["contigs/contigs.tsv"].splitlines()[1:]]
    raw = [r for r in rows if r[0].startswith("snapshot:")]
    check("three raw contigs, in file order", [r[2] for r in raw] == ["10a1a1b", "10a2a1b", "11a3a2b"])
    check("lengths 5000, 3072, 1000", [r[3] for r in raw] == ["5000", "3072", "1000"])
    check("5 N in the first contig", raw[0][4] == "5")
    check("30 CCCTAA at the start of the first contig", raw[0][7] == "30" and raw[0][8] == "0")
    check("12 TTAGGG at the end of the second contig", raw[1][10] == "12")
    check("last line of the cut contig: 100 bases", raw[2][6] == "100")
    files = [line.split("\t") for line in text["contigs/files.tsv"].splitlines()[1:]]
    snapshot = [f for f in files if f[0].startswith("snapshot:")][0]
    check("raw contig file without a final line break is flagged", snapshot[7] == "no")
    check("label of the snapshot is its scratch directory",
          snapshot[0] == "snapshot:AMA15_WP2_novoloci_runA.AAAAAA")
    check("contig files of the merge-only directory are in the tables",
          any(f[0] == "merge_only:m1:assembly_final_m1.fasta" and f[5] == "1" for f in files))
    check("no FASTA or BAM file in the archive",
          not any(n.endswith((".fasta", ".fa", ".bam")) for n in short))
    check("small tables of WP3 copied", all(n in short for n in (
        "wp3/m2m_classes/c1/c1.contigs.tsv", "wp3/read_test/r1/whole.windows.tsv.gz",
        "wp3/assemblies/it1/it1.fasta.fai", "wp3/place_on_it1/runA/runA.vs_target.paf.gz",
        "wp3/place_on_it1/runA/runA.target_tiling.tsv")))
    check("small files of run A copied whole", all(n in short for n in (
        "runs/runA/AMA15_runA.config", "runs/runA/versions.txt", "runs/runA/summary.txt",
        "runs/runA/novoloci.out", "runs/runA/log_AMA15_runA.txt")))
    members = [line.split("\t") for line in text["runs/runA/log_extended/members.tsv"].splitlines()[1:]]
    check("two per-seed logs listed with their lines", [m[5] for m in members] == ["5002", "2"])
    check("modification times of the members kept", all(m[3].startswith("2025-12-1") for m in members))
    seed = "runs/runA/log_extended/log_extended_AMA15_runA_10a1a1.txt"
    tags = dict(line.split("\t")[:2] for line in text[seed + ".tags.tsv"].splitlines()[1:])
    check("tag counts of a per-seed log", tags == {"READ_LENGTH": "5000", "COUNT_ASS": "1", "ALREADY_ASSEMBLED": "1"})
    check("key lines with their line numbers",
          text[seed + ".key.txt"] == "5001\t4 COUNT_ASS\n5002\t61000 ALREADY_ASSEMBLED\n")
    progress = text[seed + ".progress.tsv"].splitlines()[1:]
    check("progress: every 20th READ_LENGTH line and the last one",
          len(progress) == 251 and progress[0] == "1\t1000" and progress[-1] == "5000\t50990")
    check("a log under 2 MB is kept whole", seed + ".txt" in short and seed + ".head.txt" not in short)
    contigs_tmp = text["runs/runA/contigs_tmp/members.tsv"].splitlines()[1].split("\t")
    check("per-seed contig file: kind, sequences, bases", contigs_tmp[4:8] == ["fasta", "35", "1", "5000"])
    big = "runs/runB/novoloci.out"
    check("a file over MAX_COPY is summarised, not copied",
          big not in short and big + ".head.txt" in short and big + ".tail.txt" in short)
    check("tail of the summarised file ends with its last line",
          text[big + ".tail.txt"].splitlines()[-1] == "200001\t10a9a1 ALREADY_ASSEMBLED")
    missing = text["MISSING.txt"]
    check("absent archives and logs of run B are reported",
          "runB/log_extended.tar.gz" in missing and "runB/contigs_tmp.tar.gz" in missing
          and "runB/log_*.txt" in missing and "runB/versions.txt" in missing)
    check("listings and Slurm records of the login node are in the archive", all(n in short for n in (
        "login/listings.txt", "login/sacct.txt", "login/slurm_logs.txt",
        "login/slurm_logs/AMA15_WP2_novoloci_runA_111.out", "login/slurm_logs/AMA15_WP3_read_test_r1_222.out")))
    listing = text["login/listings.txt"]
    check("listings name the run and snapshot directories",
          "WP2/runA" in listing and "raw_snapshots/AMA15_WP2_novoloci_runA.AAAAAA/run" in listing
          and "whole.bam" in listing)
    check("sacct was called once with the job IDs", "-j 111,222" in text["login/sacct.txt"])
    print("%d of %d checks passed" % (sum(checks), len(checks)))
    return 0 if all(checks) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
