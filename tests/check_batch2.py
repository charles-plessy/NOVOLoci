#!/usr/bin/env python3
"""Checks of the archive that batch 2 makes from the tree of make_tree2.py.

Usage: check_batch2.py ARCHIVE.tar.gz EXPECTED.json [show]

Prints one line per check and exits with 1 if any fails. With "show", prints first the tables of
the alignments and of the steps.
"""
import gzip
import io
import json
import sys
import tarfile

A = "AMA15_WP2_novoloci_runA.AAAAAA"
REP2 = "AMA15_WP2_novoloci_runA_rep2.CCCCCC"
B = "AMA15_WP2_novoloci_runB.BBBBBB"
results = []


def check(name, ok, detail=""):
    ok = bool(ok)
    results.append(ok)
    print("%s: %s%s" % ("ok" if ok else "FAILED", name, (" (%s)" % detail) if detail and not ok else ""))


def table(text):
    rows = [line.split("\t") for line in text.splitlines()]
    return [dict(zip(rows[0], row)) for row in rows[1:]]


def near(value, target, by=30):
    return abs(int(value) - target) <= by


def main(argv):
    show = len(argv) > 3 and argv[3] == "show"
    expected = json.load(open(argv[2]))
    files = {}
    with tarfile.open(argv[1]) as tar:
        for member in tar:
            if member.isfile():
                data = tar.extractfile(member).read()
                name = member.name.split("/", 1)[1]
                if name.endswith(".gz"):
                    data = gzip.GzipFile(fileobj=io.BytesIO(data)).read()
                    name = name[:-3]
                files[name] = data.decode("utf-8", "replace")
    names = sorted(files)
    check("no FASTA file in the archive", not [n for n in names if n.endswith((".fasta", ".fa"))])
    check("nothing but the expected lines in MISSING.txt", sorted(files["MISSING.txt"].splitlines()) == [
        "NO LOGS for the window A9 (artefact, run runZ, contig 5a5a5b)",
        "NO LOGS: %s/WP2/runC/log_extended.tar.gz is missing or empty" % files["versions.txt"].split("V2: ")[1].split("\n")[0],
    ], files["MISSING.txt"])
    versions = files["versions.txt"]
    check("versions.txt names the release with its MD5 sum, minimap2 and the tables",
          all(word in versions for word in ("release: ", " md5 ", "minimap2: 2.", "artefacts: ", "regions: ", "parts: A B C")), versions)

    inputs = table(files["inputs.tsv"])
    runs = dict((row["label"], row["run"]) for row in inputs if row["kind"] == "raw_contigs")
    check("the snapshot of runA goes with the run directory runA, the two others with no run directory",
          runs == {A: "runA", REP2: "AMA15_WP2_novoloci_runA_rep2", B: "AMA15_WP2_novoloci_runB"}, str(runs))
    check("one archive of logs listed", [row["label"] for row in inputs if row["kind"] == "logs"] == ["runA"])
    contigs = table(files["contigs/contigs.tsv"])
    check("table of the sequences: 3 of the release and 6 raw contigs", len(contigs) == 9, str(len(contigs)))

    # A. placements
    rows = table(files["placements/%s.alignments.tsv" % A])
    if show:
        print(files["placements/%s.alignments.tsv" % A])
        print(files["placements/%s.gaps.tsv" % A])
    by_query = {}
    for row in rows:
        by_query.setdefault(row["query"], []).append(row)
    one = by_query.get("10a1a1b", [])
    check("contig 1: one alignment to arm_h1, 2,000 to 32,000, forward strand",
          len(one) == 1 and (one[0]["target"], one[0]["target_start"], one[0]["target_end"], one[0]["strand"]) ==
          ("arm_h1", "2000", "32000", "+") and (one[0]["query_start"], one[0]["query_end"]) == ("0", str(expected["c1_length"])), str(one))
    check("contig 1: 29,697 same bases, 3 different, 120 bases more in one run, 300 fewer in one run",
          len(one) == 1 and [one[0][c] for c in ("same", "different", "n_both", "n_one", "query_only_bases", "query_only_runs",
                                                 "longest_query_only", "target_only_bases", "target_only_runs", "longest_target_only")] ==
          ["29697", "3", "0", "0", "120", "1", "120", "300", "1", "300"], str(one))
    gaps = [g for g in table(files["placements/%s.gaps.tsv" % A]) if g["query"] == "10a1a1b"]
    lost = [g for g in gaps if g["kind"] == "target_only"]
    more = [g for g in gaps if g["kind"] == "query_only"]
    check("contig 1: the 300 bases that it lacks are listed at arm_h1 17,000 and contig 15,000",
          len(lost) == 1 and lost[0]["length"] == "300" and near(lost[0]["target_start"], 17000, 5) and
          int(lost[0]["target_end"]) - int(lost[0]["target_start"]) == 300 and near(lost[0]["query_start"], 15000, 5) and
          lost[0]["query_start"] == lost[0]["query_end"], str(lost))
    check("contig 1: the 120 bases that it has more are listed at contig 24,700 and arm_h1 27,000",
          len(more) == 1 and more[0]["length"] == "120" and near(more[0]["query_start"], 24700, 5) and
          int(more[0]["query_end"]) - int(more[0]["query_start"]) == 120 and near(more[0]["target_start"], 27000, 5) and
          more[0]["target_start"] == more[0]["target_end"], str(more))
    two = by_query.get("10a2a1b", [])
    check("contig 2: one alignment to arm_h2, 35,000 to 70,000, other strand, no difference",
          len(two) == 1 and [two[0][c] for c in ("target", "target_start", "target_end", "strand", "same", "different")] ==
          ["arm_h2", "35000", "70000", "-", "35000", "0"], str(two))
    three = sorted(by_query.get("11a3a2b", []), key=lambda r: int(r["query_start"]))
    check("contig 3: two alignments, to arm_h1 from 66,000 and to arm_h2 from 2,000, that meet at 10,000 of the contig",
          len(three) == 2 and three[0]["target"] == "arm_h1" and near(three[0]["target_start"], 66000, 0) and
          near(three[0]["query_end"], 10000) and three[1]["target"] == "arm_h2" and near(three[1]["query_start"], 10000) and
          near(three[1]["target_end"], 12000, 0), str(three))
    check("contig 4 (other sequence) has no alignment", "12a4a1b" not in by_query)
    rows_b = table(files["placements/%s.alignments.tsv" % B])
    check("runB: the whole of arm_h2 with 2 different bases",
          len(rows_b) == 1 and [rows_b[0][c] for c in ("target", "target_start", "target_end", "different")] ==
          ["arm_h2", "0", str(expected["h2_length"]), "2"], str(rows_b))
    rows_r = table(files["placements/%s.alignments.tsv" % REP2])
    check("runA_rep2: arm_h1 0 to 20,000 without difference",
          len(rows_r) == 1 and [rows_r[0][c] for c in ("target", "target_start", "target_end", "same", "different")] ==
          ["arm_h1", "0", "20000", "20000", "0"], str(rows_r))
    check("alignments with cg tags kept for the three snapshots; those of the release to itself are not in the archive",
          all("alignments_cg/%s.paf" % label in files and "cg:Z:" in files["alignments_cg/%s.paf" % label] for label in (A, REP2, B))
          and not [n for n in names if "self.paf" in n], str([n for n in names if n.endswith(".paf.gz")]))
    bins = [b for b in table(files["placements/%s.bins.tsv" % A]) if b["query"] == "10a1a1b"]
    check("contig 1 by 10 kb of arm_h1: four stretches, with the 3 different bases, the 300 bases fewer and the 120 more in their stretch",
          [[b[c] for c in ("target", "bin_start", "same", "different", "n_both", "n_one", "query_only_bases", "target_only_bases")] for b in bins] ==
          [["arm_h1", "0", "7999", "1", "0", "0", "0", "0"], ["arm_h1", "10000", "9699", "1", "0", "0", "0", "300"],
           ["arm_h1", "20000", "9999", "1", "0", "0", "120", "0"], ["arm_h1", "30000", "2000", "0", "0", "0", "0", "0"]], str(bins))
    whole = True
    for label in (A, REP2, B):
        totals = {}
        for b in table(files["placements/%s.bins.tsv" % label]):
            cell = totals.setdefault(b["alignment"], [0] * 6)
            for k, c in enumerate(("same", "different", "n_both", "n_one", "query_only_bases", "target_only_bases")):
                cell[k] += int(b[c])
        for row in table(files["placements/%s.alignments.tsv" % label]):
            whole = whole and totals.get(row["alignment"]) == [int(row[c]) for c in (
                "same", "different", "n_both", "n_one", "query_only_bases", "target_only_bases")]
    check("the stretches of each alignment add up to its line in the table of alignments", whole)

    # B. the release aligned to itself
    rows = table(files["self/self.alignments.tsv"])
    runs_ = table(files["self/self.identical_runs.tsv"])
    if show:
        print(files["self/self.alignments.tsv"])
        print(files["self/self.identical_runs.tsv"])
        print(files["self/self.gaps.tsv"])

    def pair(a, b, strand, start_a, start_b, length):
        """Alignments between two places, whichever is the query."""
        found = []
        for row in rows:
            if row["strand"] != strand:
                continue
            for q, t in ((a, b), (b, a)):
                qs, ts = (start_a, start_b) if (q, t) == (a, b) else (start_b, start_a)
                if row["query"] == q and row["target"] == t and near(row["query_start"], qs) and near(row["target_start"], ts) \
                        and abs(int(row["same"]) + int(row["different"]) - length) <= 60:
                    found.append(row)
        return found
    direct = pair("arm_h1", "arm_h1", "+", 10000, 50000, 3000)
    check("self: the two copies of the 3-kb stretch of arm_h1, same strand, no difference in 3,000 columns",
          len(direct) >= 1 and all(int(r["same"]) >= 3000 and int(r["different"]) <= 3 for r in direct), str(direct))
    inverted = [r for r in rows if r["query"] == r["target"] == "arm_h1" and r["strand"] == "-" and
                abs(int(r["same"]) + int(r["different"]) - 2000) <= 60 and
                (near(r["query_start"], 20000) and near(r["target_start"], 60000) or
                 near(r["query_start"], 60000) and near(r["target_start"], 20000))]
    check("self: the two copies of the 2-kb stretch of arm_h1 on opposite strands", len(inverted) >= 1, str(inverted))
    check("self: arm_h1 is the query of every alignment between arm_h1 and arm_h2",
          not [r for r in rows if r["query"] == "arm_h2" and r["target"] == "arm_h1"] and
          [r for r in rows if r["query"] == "arm_h1" and r["target"] == "arm_h2"])
    a, b = expected["identical_run"]
    long_runs = [r for r in runs_ if r["query"] == "arm_h1" and r["target"] == "arm_h2" and int(r["query_start"]) == a]
    check("self: the stretch that both haplotypes share is one identical run, %d to %d of both" % (a, b),
          len(long_runs) == 1 and [long_runs[0][c] for c in ("query_end", "target_start", "target_end", "length", "strand")] ==
          [str(b), str(a), str(b), str(b - a), "+"], str(long_runs))
    check("self: identical runs of the two copies of the 3-kb stretch and of the 2-kb stretch",
          [r for r in runs_ if r["query"] == r["target"] == "arm_h1" and r["strand"] == "+" and int(r["length"]) >= 3000] and
          [r for r in runs_ if r["query"] == r["target"] == "arm_h1" and r["strand"] == "-" and int(r["length"]) >= 2000])
    homologous = [r for r in rows if r["query"] == "arm_h1" and r["target"] == "arm_h2" and r["strand"] == "+" and
                  abs((int(r["target_start"]) - int(r["query_start"]))) <= 500 and int(r["same"]) > 20000]
    gap = [g for g in table(files["self/self.gaps.tsv"]) if g["query"] == "arm_h1" and g["target"] == "arm_h2" and
           g["kind"] == "query_only" and g["length"] == "500" and near(g["query_start"], 40000, 60)]
    ends = [r for r in homologous if near(r["query_end"], 40000, 60)]
    check("self: the 500 bases that arm_h2 lacks are a listed gap, or the end of an alignment, at 40,000 of arm_h1",
          bool(gap) or bool(ends), str([(r["query_start"], r["query_end"]) for r in homologous]))
    covered = sum(int(r["query_end"]) - int(r["query_start"]) for r in homologous)
    check("self: the haplotypes are aligned to each other over at least 75 kb", covered >= 75000, str(covered))
    totals = {}
    for b in table(files["self/self.bins.tsv"]):
        cell = totals.setdefault(b["alignment"], [0] * 6)
        for k, c in enumerate(("same", "different", "n_both", "n_one", "query_only_bases", "target_only_bases")):
            cell[k] += int(b[c])
    check("self: the stretches of each alignment add up to its line in the table of alignments",
          all(totals.get(r["alignment"]) == [int(r[c]) for c in ("same", "different", "n_both", "n_one", "query_only_bases",
                                                                 "target_only_bases")] for r in rows) and len(rows) > 0)
    check("self: no column of these alignments aligns a base to itself", all(r["diagonal_columns"] == "0" for r in rows))
    check("self: no alignment under 1,000 columns",
          all(int(r["same"]) + int(r["different"]) + int(r["n_both"]) + int(r["n_one"]) >= 1000 for r in rows))

    # C. logs
    logs = table(files["logs/runA/logs.tsv"])
    seeds = dict((row["seed"], row) for row in logs)
    check("three logs read, the member that is no log left out",
          [row["seed"] for row in logs] == ["10a1a1", "10a1a1b", "99a9a1"], str([row["member"] for row in logs]))
    check("both logs of the first contig go with 10a1a1b, the third with no contig",
          [seeds[s]["contig"] for s in ("10a1a1", "10a1a1b", "99a9a1")] == ["10a1a1b", "10a1a1b", "NA"] and
          seeds["10a1a1"]["contig_length"] == str(expected["c1_length"]))
    check("steps, located steps and strands of each log",
          [[seeds[s][c] for c in ("steps", "lines_before_first_step", "first_read_length", "last_read_length", "steps_with_extension",
                                  "located_full", "located_probe", "not_located", "plus", "minus")] for s in ("10a1a1", "10a1a1b", "99a9a1")] ==
          [["7", "5", "3000", "14000", "7", "5", "1", "0", "0", "6"], ["10", "5", "14000", "29820", "10", "8", "0", "1", "8", "0"],
           ["2", "2", "2500", "4000", "2", "0", "0", "0", "0", "0"]],
          str([[seeds[s][c] for c in ("steps", "lines_before_first_step", "first_read_length", "last_read_length", "steps_with_extension",
                                      "located_full", "located_probe", "not_located", "plus", "minus")] for s in ("10a1a1", "10a1a1b", "99a9a1")]))
    steps = table(files["logs/runA/steps.tsv"])
    if show:
        for row in steps:
            print("\t".join(row[c] for c in ("log", "step", "first_line", "lines", "read_length", "ext_tag", "ext_length", "contig_start",
                                             "contig_end", "strand", "match", "probe_offset", "search", "shift")))
    number = dict((row["seed"], row["log"]) for row in logs)
    got = [[row[c] for c in ("log", "step", "read_length", "ext_length", "contig_start", "contig_end", "strand", "match", "search", "shift")]
           for row in steps]
    want = [[number[row[0]]] + [str(v) for v in row[1:]] for row in expected["steps"]]
    check("every step: length, extension, place in the contig, strand, kind of match, search and shift", got == want,
          "\n got %s\nwant %s" % ([g for g, w in zip(got, want) if g != w][:3], [w for g, w in zip(got, want) if g != w][:3]))
    first = steps[0]
    check("values of a step",
          [first[c] for c in ("LAST_1000_matches_EXTRA", "LAST_1000_matches", "HIGH_SCORE_matches", "AVERAGE_HIGH_SCORE_matches_NP",
                              "AVERAGE_HIGH_SCORE_matches_NP_2", "AVERAGE_LENGTH", "EXT_COUNT", "REF_END_REJECTION",
                              "READ_START_POS_REJECTION", "EXT_TOO_SHORT", "SKIPPED_MATCHES", "SHORTEST_EXT", "LENGTH_EXTENSION",
                              "LENGTH_EXTENSION_PART")] ==
          ["20", "70", "30", "25.50", "3", "12000.46", "0", "18", "9", "2", "0", "2200", "7000", "900"], str(first))
    check("sums of a step",
          [first[c] for c in ("sum_TIME0", "sum_TIME1", "sum_TIME_BLAST2", "sum_TIME_MAFFT", "sum_TIME_pre_CONS", "sum_TIME_CONS",
                              "sum_TIME_CONSENSUS", "sum_TIME_ITERATION", "sum_SNR_READ_AHEAD")] ==
          ["0.00", "0.30", "0.70", "0.75", "NA", "NA", "7.60", "8.70", "6.00"])
    check("columns of the consensus in a step: 3 lines, 52 reads in all, 10 at least, gap on top once, top under 70 % once",
          [first[c] for c in ("sep_hap_lines", "sep_hap_total_sum", "sep_hap_total_min", "sep_hap_gap_top", "sep_hap_top_under_70",
                              "resolve_lines", "resolve_with_base", "resolve_n")] == ["3", "52", "10", "1", "1", "3", "2", "1"])
    check("counts of a step",
          [first[c] for c in ("n_READ_TRIM", "n_REVERSE", "n_LIST", "n_MERGE1", "n_SEP_HAP", "n_SNR_READ_AHEAD", "n_RANK2", "n_TIME_MAFFT",
                              "n_LENGTH_EXTENSION", "n_EXT0", "n_COUNT", "n_NO_MATCH")] == ["1", "1", "1", "1", "3", "1", "1", "2", "1", "1", "0", "0"])
    check("first line and number of lines of the steps of the first log",
          [(row["first_line"], row["lines"]) for row in steps[:3]] == [("6", "65"), ("71", "68"), ("139", "65")],
          str([(row["first_line"], row["lines"]) for row in steps[:3]]))
    tags = [tuple(line.split("\t")) for line in files["logs/runA/step_tags.tsv"].splitlines()[1:]]
    check("the other tags of each step, and those before the first step",
          tags == [("1", "0", "SEED_exists", "1"), ("1", "2", "FULL_RESET", "1"), ("1", "2", "LONG_REP_TEST", "2"),
                   ("1", "7", "BEST_EXT_END", "1"), ("1", "7", "END_TRIGGER", "1"), ("2", "0", "SEED_exists", "1"),
                   ("2", "10", "BEST_EXT_END", "1"), ("3", "0", "SEED_exists", "1")], str(tags))

    # windows
    asked = table(files["logs/windows.tsv"])
    check("windows asked: A1, A2.1, A2.2, A9, and the first region of each type",
          [(w["id"], w["run"], w["contig"], w["start"], w["end"], w["flank"]) for w in asked] ==
          [("A1", "runA", "10a1a1b", "20000", "21000", "1000"), ("A2.1", "runA", "10a1a1b", "100", "200", "1000"),
           ("A2.2", "runA", "10a2a1b", "300", "300", "1000"), ("A9", "runZ", "5a5a5b", "10", "10", "1000"),
           ("R003", "runA", "10a1a1b", "26000", "27000", "500"), ("R001", "runA", "10a1a1b", "5000", "6000", "500")], str(asked))
    check("the artefact without position is named in windows.log", "artefact A3 left out" in files["logs/windows.log"])
    written = {}
    for name in names:
        if name.startswith("logs/runA/windows/"):
            window, seed = name[len("logs/runA/windows/"):-len(".txt")].rsplit(".", 1)
            written.setdefault(window, {})[seed] = [int(line.split()[2].rstrip(",")) for line in files[name].splitlines()
                                                    if line.startswith("# step ")]
    check("whole lines kept for the steps of each window", written == expected["windows"], str(written))
    report = dict(((row["window"], row["member"].rsplit("_", 1)[-1][:-4]), row) for row in table(files["logs/runA/windows.tsv"]))
    check("windows.tsv of the run: steps and lines of each window",
          sorted(report) == [("A1", "10a1a1b"), ("A2.1", "10a1a1"), ("R001", "10a1a1"), ("R003", "10a1a1b")] and
          [report[k]["steps"] for k in sorted(report)] == ["3", "3", "2", "2"] and
          all(row["stopped_at_line_limit"] == "no" for row in report.values()), str(report))
    text = files["logs/runA/windows/A1.10a1a1b.txt"]
    numbered = [line for line in text.splitlines() if not line.startswith("#")]
    step3 = [row for row in steps if row["log"] == number["10a1a1b"] and row["step"] == "3"][0]
    check("a window holds the lines of its steps with their numbers in the log, the extension whole",
          numbered[0] == "%s\t19000 READ_LENGTH" % step3["first_line"] and
          len([line for line in numbered if line.endswith(" EXT0")]) == 3 and
          max(len(line) for line in numbered) > 2500 and "characters left out" not in text, numbered[0])
    print("%d of %d checks passed" % (sum(results), len(results)))
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
