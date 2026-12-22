# Scripts for the diagnosis of NOVOLoci 1.0 runs

This branch has no history in common with the NOVOLoci source. It holds the scripts of a
diagnosis of NOVOLoci 1.0 whole-genome runs on one diploid genome: requests to run on OIST's
Deigo cluster, each as one command that ends with one archive to send back. Paths and job IDs
are given on the command line, not stored here. The analysis and its results are kept elsewhere.

## On Deigo, once

```
git clone --single-branch --branch ama15-diagnosis https://github.com/charles-plessy/NOVOLoci.git NOVOLoci_ama15-diagnosis
```

Later updates: `git -C NOVOLoci_ama15-diagnosis pull`.

## Rules that the scripts follow

- Inputs are read in place and never changed. Results go to a new directory,
  `<V2>/diagnosis/<NAME>/`, and to `<V2>/diagnosis/<NAME>.tar.gz`; a script stops if they exist.
- Anything that reads large files runs in a Slurm job, in its own directory on `/flash`, which the
  job deletes after copying its results back through the login node (`start_scratch` and
  `finish_scratch` of `scripts/wp1/config.sh` in the assembly repository).
- No `find`, `du` or `ls -R`: only `ls -l` of named directories, at most three levels below `WP2/`
  and two below `WP3/`.
- No FASTA, BAM or MAF file is copied: only tables, logs and extracts of logs.
- What is expected and absent is written to `MISSING.txt`, and the job goes on.

## Batch 1: listings, Slurm records, contig tables, log extracts

On a Deigo login node, on one line (`V2`: the folder that holds `WP2/` and `WP3/`; `REPO`: the
clone of the assembly repository that the jobs use; `JOBS`: the Slurm job IDs of the NOVOLoci
runs):

```
V2=/path/to/AMA-15_v2 REPO=/path/to/assembly-repository-clone JOBS=ID,ID,... bash NOVOLoci_ama15-diagnosis/batch1/submit.sh
```

A second argument names the results directory (default `batch1`), for a later run of the same
request. If a line break gets into the command, a variable is missing or malformed and the script
stops before doing anything.

| Part | Where | What it writes | Time |
|---|---|---|---|
| `submit.sh` | login node | `login/listings.txt` (`ls -l` of the run, snapshot, merge-only and WP3 directories), `login/sacct.txt` (one `sacct` call for `JOBS`), `login/slurm_logs/` (job logs `AMA15_WP2_*.out` and `AMA15_WP3_*.out` of the home directory, under 5 MB each) | seconds |
| `collect.sbatch` | one job: `compute`, 2 cores, 8 GB, limit 3 h | see below | minutes for the tables; the per-seed logs are read at about 1 million lines per second |

`collect.sbatch` writes:

- `contigs/files.tsv` and `contigs/contigs.tsv` (`fasta_table.py`): every contig file of `WP2/`
  (raw contig files of `raw_snapshots/`, contig files of the run and merge-only directories) with
  its size, modification time, MD5 and whether it ends with a line break; every contig in file
  order, which is the order in which NOVOLoci finished them, with its length, its N bases, the
  length of its last line and the telomeric repeats at its ends;
- `runs/<label>/`: configuration, versions, `summary.txt`, read statistics, NOVOLoci's main log,
  standard output and standard error, whole when under 20 MB, otherwise as an extract
  (`log_summary.py`: first 300 and last 3,000 lines, counts of the tags that end the log lines,
  the lines with a stop or decision tag, progress of the contig length);
- `runs/<label>/log_extended/` and `runs/<label>/contigs_tmp/`: for the archives of per-seed
  files, the list of members with size and modification time, the same extracts for each
  per-seed log, and the length of each per-seed contig; the archives are read as streams and
  nothing is unpacked;
- `merge_only/<label>/`: the same for the merge-only runs;
- `wp3/`: the small tables, logs and PAF alignments of the contig classes, read tests, assemblies
  of each iteration and placements;
- `MISSING.txt`, `versions.txt`.

To send back: `<V2>/diagnosis/batch1.tar.gz`. The job log,
`~/AMA15_DIAG_batch1_<job ID>.out`, ends with its size and with the content of `MISSING.txt`.

## Batch 1b: the merging step alone, with three patches, at several bars

NOVOLoci's final merging step alone (option `--merge-only` of the fork's branch `merge-only`,
commit `2ea2ebb`) on the raw assembly of one run, once for each bar, with the three patches of
`batch1b/patches/`. The patches are diffs against the tag `NOVOLoci1.0` and apply to the fork's
commit with line offsets; `patches/SHA256SUMS` holds the checksum of the script before and after.

| Patch | Change |
|---|---|
| `prepass_reverse_containment.patch` | The first pass (PRE-PASS) tests whether a contig is contained in another with a chain of BLAST hits of the forward strand only. The hits of each strand are now chained apart and the better chain is kept, so that a contig contained on the other strand is seen. |
| `windowed_join_cut.patch` | Three lines. In a join that the windowed passes find with the probe at the start of a contig, the other contig is cut at the end of the probe's hit, and the first contig is written whole after it, although it starts 2,500 bases before that point (the 1,000 bases of the probe and the 1,500 before it): 2,500 bases are written twice. The cut is moved to where the first contig starts. |
| `merge_bars_from_environment.patch` | For this experiment only. The largest share of differences at which two contigs count as one sequence (0.006 % in NOVOLoci 1.0, in the first pass and in the windowed passes) and the identity asked of BLAST in the windowed passes (99.9 %) are read from the environment variables `NOVOLOCI_MERGE_BAR` and `NOVOLOCI_MERGE_PID`, and printed. |

On a Deigo login node, on one line (`V2` and `REPO` as in batch 1; `RAW`: the raw assembly of one
run; `MERGED`: the results directory of an earlier `--merge-only` run on `RAW`, with one `*.config`
and one `assembly_final_*.fasta`):

```
V2=/path/to/AMA-15_v2 REPO=/path/to/assembly-repository-clone RAW=/path/to/assembly_raw.fasta MERGED=/path/to/merge-only-results bash NOVOLoci_ama15-diagnosis/batch1b/submit.sh
```

A second argument names the results directory (default `batch1b`). Optional variables:
`BARS="BAR:IDENTITY ..."` (default `0.006:99.9 0.03:99.9 0.15:99.5 0.3:99.5`; for the two higher
bars the identity is 99.5, a threshold that the first pass already has: BLAST's identity counts
gaps too, so with 99.9 a pair with 0.15 % of differences would not reach the test of the bar),
`MAX_SECONDS` (limit of each bar, default 2700), `KEEP_FASTA=yes` (keeps the final contigs of each
bar in the results directory; they are never in the archive).

| Part | Where | What it does | Time |
|---|---|---|---|
| `submit.sh` | login node | checks every input; checks that the script of the fork (`NOVOLOCI_FORK` and `NOVOLOCI_MERGE_ONLY_COMMIT` of the assembly repository's `config.sh`) and the three patches give the tested script (SHA-256); submits the job | seconds |
| `merge_bars.sbatch` | one job: `compute`, 40 cores, 64 GB, limit 4 h | the bars one after the other, each with all the cores, then the reports | one merging step for each bar |

The job writes:

- `bar_<BAR>/`: the configuration (that of `MERGED`, with the project name, the threads and the
  paths replaced), NOVOLoci's standard output and error, its log (`log_*.txt`: the decisions of
  the first pass and of the windowed passes), `summary.txt` (status, duration, contigs, bases and
  N50 before and after), `contigs.tsv` (the final contigs, as in batch 1);
- `bar_<BAR>/joins/` and `earlier_<name of MERGED>/joins/` (`join_report.sh`), for the contigs
  that the run joined (names with `_m_`): `joined.tsv`; `joined_vs_parents.paf` (each joined
  contig aligned to each of the contigs it was made of, one at a time, minimap2 `-cx asm5 --eqx`
  with `cg` tags, to see which part of which contig it holds, and what it holds twice or leaves
  out) and `joined_vs_parents.columns.tsv` (the aligned columns of these alignments by class:
  same base, different bases, N in both, N in one, gaps); `parents.paf` and
  `parents.columns.tsv` (the same for the two contigs aligned to each other); `probes.tsv` (BLAST
  hits of the two 1,000-base windows that the merging step takes as probes, 1,500 bases from each
  end, against the other contig);
- `input_files.tsv`, `input_contigs.tsv`, `versions.txt`, `MISSING.txt`.

A bar that fails or reaches its limit is named in `MISSING.txt`; its logs are kept and the job
goes on. To send back: `<V2>/diagnosis/batch1b.tar.gz` (no FASTA file). The job log is
`~/AMA15_DIAG_batch1b_<job ID>.out`.

## Tests

`bash tests/run_batch1_test.sh OUTDIR` (bash, GNU tar, python3): a small stand-in tree
(`tests/make_tree.py`), stand-ins for `ssh`, `scp`, `sbatch` and `sacct` (`tests/bin/`) and for the
assembly repository's `config.sh` (`tests/stub_repo/`). Run on 2026-12-17 with bash 5.2, GNU tar
1.35 and Python 3.12: 25 of 25 checks of the archive passed; the scratch directory was deleted; a
second run with the same name, malformed job IDs and a missing `V2` were refused. The same run
with the scratch functions of the real `config.sh` gave the same archive checks. Run again on
2026-12-22 with Python 3.13, after the stand-in `config.sh` was extended for batch 1b: 25 of 25.
The Python scripts use the standard library only and need Python 3.2 or later (`vermin`); `shellcheck`
reports nothing on the shell scripts. On a 150-Mb contig file, `fasta_table.py` took under 1 s; on
a per-seed log of 20 million lines (319 MB) inside a `.tar.gz`, `log_summary.py` took 19 s.

`NOVOLOCI_FORK=/path/to/NOVOLoci bash tests/run_batch1b_test.sh OUTDIR` (also on the PATH: git,
Perl with the modules that NOVOLoci 1.0 loads, `blastn`, `makeblastdb`, `kalign` and `minimap2`;
`NOVOLOCI_FORK`: a clone of the fork that holds commit `2ea2ebb`): 16 contigs with known relations
(`tests/make_contigs.py`: a copy of a stretch of another contig on the same strand and on the
other one; copies with 0.008, 0.010, 0.05 and 1 % of substitutions, the first with N at the same
places as its holder; two sequences 2.5 % apart; two contigs that overlap by 50 kb), an earlier
run made there with the unchanged script, and a stand-in for `singularity` that runs the programs
of the PATH. NOVOLoci's merging step itself runs, about 30 s for each bar on two cores. Run on
2026-12-22 with bash 5.2, git 2.43, GNU tar 1.35, Python 3.13, Perl 5.32, BLAST 2.17.0, Kalign
3.6.0 and minimap2 2.31: 30 of 30 checks of the archive passed. At each bar the contigs dropped,
kept and joined were the expected ones: both identical copies dropped at every bar, the copies
with substitutions dropped only at the bars above their share of differences, the two sequences
2.5 % apart and the copy 1 % apart kept at every bar. At 0.006 the copy with N was refused as a
copy and then joined with its holder, by the unchanged script too: the contig joined by the
unchanged script held 2,500 bases twice, and the one joined by the patched script did not. A bar
given 2 s was stopped, named in `MISSING.txt`, and the job went on; the scratch directory was
deleted; a second run with the same name, malformed `BARS`, a missing `MERGED` and a script of the
fork with another checksum were refused before any job. The same run with the scratch functions of
the real `config.sh` gave the same checks. Not tested: Slurm, Singularity and the NOVOLoci image
themselves.
