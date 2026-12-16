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

## Tests

`bash tests/run_batch1_test.sh OUTDIR` (bash, GNU tar, python3): a small stand-in tree
(`tests/make_tree.py`), stand-ins for `ssh`, `scp`, `sbatch` and `sacct` (`tests/bin/`) and for the
assembly repository's `config.sh` (`tests/stub_repo/`). Run on 2026-12-17 with bash 5.2, GNU tar
1.35 and Python 3.12: 25 of 25 checks of the archive passed; the scratch directory was deleted; a
second run with the same name, malformed job IDs and a missing `V2` were refused. The same run
with the scratch functions of the real `config.sh` gave the same archive checks. The Python
scripts use the standard library only and need Python 3.2 or later (`vermin`); `shellcheck`
reports nothing on the shell scripts. On a 150-Mb contig file, `fasta_table.py` took under 1 s; on
a per-seed log of 20 million lines (319 MB) inside a `.tar.gz`, `log_summary.py` took 19 s.
