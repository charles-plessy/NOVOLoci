#!/usr/bin/env python3
"""Checks of the archive that batch 1b makes from the contigs of make_contigs.py.

Usage: check_batch1b.py ARCHIVE.tar.gz [show]

Prints one line per check and exits with 1 if any fails. With "show", prints first the final
contigs and the joined contigs of each run.
"""
import sys
import tarfile

BARS = (("0.006", "99.9"), ("0.03", "99.9"), ("0.15", "99.5"), ("0.3", "99.5"))
BASE = "e94eb61cfaa0ff742f062d6a60d813f7822546bbc49ec41d78049f89be971e02"
PATCHED = "267a6097419d54215bc1afa773b16cd9f35f728b9a0eeff3d9f07f816413e1ad"
# Contigs that every run must keep as they are: the first contig of each pair but the last-but-one
# overlap pair and the pair with N, the two haplotypes, and the copy that is 1 % apart.
ALWAYS = {"11a1001a1b": 300000, "13a1003a1b": 300000, "15a1005a1b": 300000, "17a1007a1b": 300000,
          "19a1009a1b": 250000, "20a1010a1b": 250000, "25a1015a1b": 300000, "26a1016a1b": 100000}
OVERLAP = ("21a1011a1b_m_22a1012a1b", 350000)
# What else each bar must leave: the copies whose differences are at or above the bar.
EXTRA = {
    "0.006": {"16a1006a1b": 100000, "18a1008a1b": 200000},
    "0.03": {"18a1008a1b": 200000, "23a1013a1b": 300000},
    "0.15": {"23a1013a1b": 300000},
    "0.3": {"23a1013a1b": 300000},
}


def table(text):
    rows = [line.split("\t") for line in text.splitlines()]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


def main(archive, show):
    with tarfile.open(archive) as tar:
        members = [m for m in tar.getmembers() if m.isfile()]
        text = dict((m.name.split("/", 1)[1], tar.extractfile(m).read().decode()) for m in members)
    checks = []

    def check(label, ok):
        checks.append(ok)
        print("%s: %s" % ("ok" if ok else "FAILED", label))

    if show:
        for name in sorted(text):
            if name.endswith("contigs.tsv") and not name.startswith("input"):
                print("== " + name)
                for r in table(text[name]):
                    print("   %s\t%s\tN %s" % (r["contig"], r["length"], r["n_bases"]))
            if name.endswith("joins/joined.tsv") or name.endswith("columns.tsv") or name.endswith("probes.tsv"):
                print("== " + name)
                print("   " + text[name].rstrip("\n").replace("\n", "\n   "))
            if name.endswith("summary.txt") or name == "MISSING.txt":
                print("== " + name + "\n   " + text[name].rstrip("\n").replace("\n", "\n   "))

    check("no sequence file in the archive", not any(n.endswith((".fasta", ".fa", ".fasta.gz")) for n in text))
    check("nothing missing", text.get("MISSING.txt", "").strip() == "Nothing missing.")
    versions = text.get("versions.txt", "")
    check("script and patched script have the recorded SHA-256", BASE in versions and PATCHED in versions)
    check("the earlier run is found to have the same input", "earlier merge-only run: same input as RAW" in versions)
    check("16 contigs in the table of the raw assembly", len(table(text.get("input_contigs.tsv", "label\n"))) == 16)
    for bar, pid in BARS:
        d = "bar_%s/" % bar
        out = text.get(d + "novoloci.out", "")
        check("bar %s: the script reports the bars it was given" % bar,
              "[merge bars] differences below %s %%, BLAST identity %s %%" % (bar, pid) in out)
        check("bar %s: NOVOLoci status 0" % bar, "NOVOLoci status 0;" in text.get(d + "summary.txt", ""))
        final = dict((r["contig"], int(r["length"])) for r in table(text.get(d + "contigs.tsv", "contig\tlength\n")))
        expected = dict(ALWAYS)
        expected.update(EXTRA[bar])
        expected[OVERLAP[0]] = OVERLAP[1]
        if bar == "0.006":
            joined_n = [n for n in final if "24a1014a1b" in n and "23a1013a1b" in n]
            check("bar 0.006: the pair with N is joined into a contig of 300,000 bases (no base twice)",
                  len(joined_n) == 1 and final[joined_n[0]] == 300000)
            rows = dict((r["target"], r) for r in table(text.get(d + "joins/joined_vs_parents.columns.tsv", "query\n"))
                        if r["query"] in joined_n and r["type"] == "P")
            holder, contained = rows.get("23a1013a1b", {}), rows.get("24a1014a1b", {})
            check("bar 0.006: that contig is aligned to each parent apart: no different base against its "
                  "holder over 300,000 bases, 8 against the contained contig over 100,000",
                  holder.get("different") == "0" and holder.get("query_end") == "300000" and
                  contained.get("different") == "8" and contained.get("n_both") == "6" and
                  contained.get("target_end") == "100000")
            for n in joined_n:
                expected[n] = final[n]
        check("bar %s: final contigs as expected (%d)" % (bar, len(expected)), final == expected)
        joined = table(text.get(d + "joins/joined.tsv", "joined\n"))
        check("bar %s: the overlap pair is in the table of joined contigs" % bar,
              any(r["joined"] == OVERLAP[0] and r["length"] == str(OVERLAP[1]) for r in joined))
        check("bar %s: alignments of the joined contigs to their parents" % bar,
              OVERLAP[0] in text.get(d + "joins/joined_vs_parents.paf", ""))
    e = "earlier_m1/joins/"
    joined = table(text.get(e + "joined.tsv", "joined\n"))
    with_n = [r for r in joined if "24a1014a1b" in r["joined"] and "23a1013a1b" in r["joined"]]
    check("earlier run: the pair with N was joined with 2,500 bases twice (302,500)",
          len(with_n) == 1 and with_n[0]["length"] == "302500")
    cols = [r for r in table(text.get(e + "parents.columns.tsv", "query\n"))
            if set((r["query"], r["target"])) == set(("23a1013a1b", "24a1014a1b"))]
    check("earlier run: the pair with N has 8 different columns and 6 with N in both",
          len(cols) == 1 and cols[0]["different"] == "8" and cols[0]["n_both"] == "6" and cols[0]["n_one"] == "0")
    probes = [r for r in table(text.get(e + "probes.tsv", "probe\n")) if r["probe"] == "24a1014a1b:probe_start"]
    check("earlier run: the start probe of the contained contig hits its holder at 1,501-2,500",
          any(r["subject"] == "23a1013a1b" and r["subject_start"] == "1501" and r["subject_end"] == "2500" for r in probes))
    print("%d of %d checks passed" % (sum(checks), len(checks)))
    return 0 if all(checks) else 1


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.stderr.write(__doc__)
        sys.exit(2)
    sys.exit(main(sys.argv[1], len(sys.argv) == 3))
