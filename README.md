# Benchmark of the setting "Random seed" of NOVOLoci and NANOPlasty

Jobs for Deigo, the cluster of OIST, that compare NOVOLoci 1.0 and NANOPlasty 0.7 as published with the same programs and one patch each
(`patches/`). This branch has no history in common with the source of NOVOLoci.

The patches make runs repeatable (setting `Random seed` in the configuration file). They also change how the programs wait for the alignments of
the reads: the published versions wait by steps of half a second, the patched ones look every few milliseconds, and read the results in the order
in which the alignments were started. In NANOPlasty, the random seed also decides which start read is tried first. The benchmark measures the run
times, and whether runs with the same random seed give the same contigs and logs.

| Part | Runs |
|---|---|
| `demo` | NOVOLoci on the demo of its repository (targeted assembly, 400 kb, two haplotypes): both versions, 10 and 40 threads, 3 runs each |
| `nanoplasty` | NANOPlasty (`mito`, all reads) on a Nanopore run: both versions, 5 and 40 threads, 3 runs each |
| `genome` | NOVOLoci on a whole genome with 40 threads, stopped after 3 hours of assembly: published version once, patched version twice with the same random seed |

Each part is a job (`genome`: three jobs) on a node of 40 processors that no other job shares. The runs of a job follow each other, and the order of
the versions changes from one repeat to the next.

## Running

From a Deigo login node, in this folder:

```
bash submit.sh /bucket/UNIT/FOLDER/determinism_benchmark IMAGE.sif MITO_READS.fastq.gz GENOME_READS.fastq.gz 0.11
```

`IMAGE.sif` is a Singularity image with Perl and the programs that NOVOLoci needs. The seed of NANOPlasty is `seed_PP146516_cox1.fasta` (bases 1230 to
2529 of [PP146516](https://www.ebi.ac.uk/ena/browser/view/PP146516)), or `SEED=FILE`. The other settings, such as the numbers of threads and of
repeats, are at the top of `submit.sh`: `REPEATS=1 DEMO_THREADS="10 20 40" bash submit.sh ...`.

`submit.sh` takes both programs from the repositories of their author, at fixed commits, and applies the patches. The last job prints the tables and
makes an archive in the home folder, without reads and contigs. The logs and the contigs stay in the folder on Bucket.

## Files

| File | Content |
|---|---|
| `submit.sh` | gets the programs, submits the jobs |
| `bench.sbatch` | one job: a series of runs |
| `one_run.sh` | one run in the container: time, contigs, logs |
| `steps.pl`, `plain_logs.pl` | times of the steps, and logs without times and paths |
| `report.sbatch`, `summary.pl`, `compare_logs.pl` | tables, comparison of the two stopped runs, archive |
| `patches/` | the patches, as commits for `git am` |

Columns of the tables: `alignment` is the time that a step spends on the alignment of the reads to the end of the contig, with the waiting
(`TIME_BLAST2` in the logs); `consensus` is `TIME_CONSENSUS`, `search` is `TIME1`, `step` is `TIME_ITERATION`.

Licence: AGPL-3.0, as NOVOLoci and NANOPlasty ([ndierckx](https://github.com/ndierckx)).
