# NOVOLoci and NANOPlasty on one index of the reads: jobs for Deigo

This branch has no history in common with the source of NOVOLoci. It holds jobs for OIST's Deigo cluster that make one index of a set of Nanopore reads, then run NANOPlasty and NOVOLoci on it at the same time. The index is one BLAST database that both programs only read. It holds the sequences of the reads, so there is no file per read.

| Program | Origin | Where |
|---|---|---|
| NOVOLoci 1.0 | [ndierckx/NOVOLoci](https://github.com/ndierckx/NOVOLoci), tag `NOVOLoci1.0`, with the changes of the branches `extra-window-loop` and `reads-from-blastdb` of this repository | commit `4723d11` of the branch `reads-from-blastdb`; `submit.sh` takes the script from there |
| NANOPlasty 0.7 | [ndierckx/NANOPlasty](https://github.com/ndierckx/NANOPlasty), commit `3774d4a`, changed on 2026-12-25 and 2026-12-26 to read the same index | `nanoplasty/NANOPlasty0.7.pl`; the change alone is `nanoplasty/reads_from_blastdb.patch`; only the seeds for animals are here |

Both programs are by Nicolas Dierckxsens and under the AGPL-3.0, like everything on this branch (`LICENSE`). `PROGRAMS.sha256` holds the checksums of the two scripts that were tested.

## Use

From a login node, on one line, with full paths:

```
cd ~ && git clone -b index-jobs https://github.com/charles-plessy/NOVOLoci.git NOVOLoci_index-jobs && SAMPLE=NAME READS=/path/to/reads.fastq.gz GENOME_SIZE=0.1 IMAGE=/path/to/NOVOLoci1.0.sif bash NOVOLoci_index-jobs/submit.sh /bucket/UNIT/path/to/RESULTS index nanoplasty novoloci=4
```

This submits the job of the index, then, after it, one job of NANOPlasty and a chain of four jobs of up to 4 days that continue one NOVOLoci run. If the index fails, Slurm cancels the others. `submit.sh` without arguments explains the steps and the settings. The settings are given once: they are kept in `RESULTS/settings.sh`. Later, for example:

- `bash NOVOLoci_index-jobs/submit.sh RESULTS novoloci=2` adds two jobs to the chain;
- `bash NOVOLoci_index-jobs/submit.sh RESULTS novoloci:rep2=4` starts another run on the same index;
- `bash NOVOLoci_index-jobs/submit.sh RESULTS nanoplasty` runs NANOPlasty again, for example with another `SEED_FASTA` in `settings.sh`.

The seed of NANOPlasty (`SEED_FASTA`, `SEED_RANGE`) needs 500 bases or more, of the mitochondrial genome of the species or of a close one: NANOPlasty starts from a read that aligns with it over 350 bases or more. Without `SEED_FASTA`, it takes its own panel of *cox1* sequences.

| Job | Asks for | What it does |
|---|---|---|
| `index.sbatch` | 4 cores, 16 GB, 4 h | makes the index on `/flash`, compares each read in it with the read file, copies it to Bucket, compares the checksums there, deletes the copy on `/flash` |
| `nanoplasty.sbatch` | 40 cores, 160 GB, 12 h | counts the reads that match the seed; if there are some, assembles the mitochondrial genome from all reads (`Use full dataset = yes`) |
| `assembly.sbatch` | 40 cores, 160 GB, 4 days | one part of a NOVOLoci run. Three hours before the limit, NOVOLoci is asked to start no new contig and to merge what it has; the next part goes on from the last checkpoint |
| `report.sbatch` | 2 cores, 8 GB, 2 h | collects settings, checks, summaries, memory, lengths of contigs and times of the steps in one small archive in the home directory, without any sequence |

At its end NANOPlasty compares the assembly with itself to make statistics. For a mitochondrial genome with hundreds of long runs of A or T this can take longer than the assembly; the contigs are already written then.

For each search in the index, both programs start `CORES` - 1 `blastn`, each on a range of the reads. Each `blastn` has one thread, because with two it can wait without end when it is that of BLAST+ 2.16.0, the version in the image of NOVOLoci 1.0. This happened in 18 of 400 searches of a test, and in none of 1,000 with one thread. (The commit `273d145` of `reads-from-blastdb` had two threads.)

The jobs read the index where it is, on Bucket. With `INDEX_ON_FLASH=yes` in `settings.sh`, those that start later use a copy on `/flash`, `SCRATCH_DIR/index_min<LEN>/`, which has to be deleted by hand when no job needs it any more.

## Files

| Place | Content |
|---|---|
| `RESULTS/settings.sh`, `RESULTS/code_<commit>/` | settings; the scripts and programs that the jobs run |
| `RESULTS/index_min<LEN>/` | `BLAST_DB_NP/`, the index; `SHA256SUMS`; `check.txt`, the comparison with the reads; versions, memory, logs |
| `RESULTS/nanoplasty/job_<ID>/` | contigs, `summary.txt`, `matching_reads.tsv`, seed, logs, versions, memory |
| `RESULTS/novoloci/min<LEN>[_<NAME>]/job_<ID>/` | for each part: raw, merged and final contigs, `summary.txt`, `versions.txt`, `memory.txt`, logs, one archive per kind of per-seed file |
| `SCRATCH_DIR/novoloci_min<LEN>[_<NAME>]/` | the run itself, which stays on `/flash` until it is deleted by hand |
| the home directory | logs of the jobs |

`SCRATCH_DIR` is `/flash/UNIT/USER/<SAMPLE>_index_jobs` unless it is set. The other jobs delete what they write there; a job that Slurm kills cannot, and leaves `index.<ID>`, `nanoplasty.<ID>` or `report.<ID>`.

## Is the run progressing?

The log of a NOVOLoci job has a line after 10 minutes, then every hour: finished contigs, length of the contig in progress, times of its last 100 steps, age of the newest file. After 3 hours without a new file it says so. NOVOLoci can also repeat one step without end: then the log `log_extended_*` in `SCRATCH_DIR/novoloci_*/run/` grows, while the contig in progress does not change. Keep the end of that log before the job is stopped.

In whole-genome mode NOVOLoci goes round a circular genome several times: in a simulation it stopped extending in one direction after 6 rounds of a 17-kb circle.

To stop a part early, but with its merging step: `scancel --batch --signal=USR1 <job ID>`. To delete the run from `/flash` when it is complete and its final contigs have been looked at, from a login node:

```
cd SCRATCH_DIR && grep -qx complete novoloci_min1000/state && ls RESULTS/novoloci/min1000/job_*/assembly_final_* && sbatch -p short -t 0-02:00:00 -c 1 --mem=1G -o "$HOME/rm_novoloci_%j.out" --wrap "rm -rf $PWD/novoloci_min1000"
```

## Report

```
cd ~ && sbatch RESULTS/code_<commit>/report.sbatch RESULTS [FOLDER_OF_ANOTHER_RUN]
```

`steps.tsv` in the archive has the times of the steps of each run: `step`, the whole step; `search`, the search of the contig end in all reads; `align`, the alignment of the matching reads to the contig. The folder of another run (the one with its `log_extended_*` files) gives the same table for it, also for a run of NOVOLoci 1.0 without these changes.

## Tests

`test/test.sh` runs all jobs with the real programs on simulated reads, with stand-ins for Slurm, Singularity, `ssh` and `scp`; the jobs see the folder that stands for Bucket read-only. It needs root on a virtual machine and takes about 10 minutes on 2 cores. On 2026-12-26, with bash 4.4 and BLAST+ 2.16.0, all 44 checks passed, among them:

- a NOVOLoci run that is stopped by USR1, then killed, then completed by a third job gives the raw and final contigs of a run without the jobs;
- NANOPlasty with 40 threads gives the simulated circle, whole and once. (Its first base and the length of a few runs of A or T vary between runs of the same program.)
- an index or a copy of it that changed by one byte, an incomplete read file, a file with two copies of the reads and a wrong copy on Bucket are refused.

With 15.2 Gb of simulated reads (2.56 million) on 2 cores, the index job made an index of 3.9 GB in 156 s and compared it with the reads in 260 s. NANOPlasty with 40 threads then gave the mitochondrial genome that was mixed in at 100 times (PP146516, 39 kb, half of it in runs of 7 or more equal bases) as one circle, after 3 minutes; its statistics took 20 more. The search that counts the reads of the seed gave a depth of 91 on the seed.

With BLAST+ 2.16.0, the two programs give the same contigs as the unchanged ones when these have a single database too: on simulated reads, NOVOLoci with 4, 6 and 40 threads and NANOPlasty with 2 and 4; NOVOLoci also on the demo of its repository.

Not tested: a real network file system, more than 2 cores, real reads.
