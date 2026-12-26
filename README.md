# Index the reads with makeblastdb, then run NANOPlasty: two jobs for Deigo

This branch has no history in common with the source of NOVOLoci.

| File | Content |
|---|---|
| `index.sbatch` | makes one BLAST database of a FASTQ file with `makeblastdb`, on `/flash`; compares the numbers of reads and bases; copies it to Bucket (4 cores, 16 GB) |
| `nanoplasty.sbatch` | runs NANOPlasty on this database, which it only reads (40 cores, 160 GB, 12 h at most) |
| `nanoplasty/` | NANOPlasty 0.7 ([ndierckx/NANOPlasty](https://github.com/ndierckx/NANOPlasty), `3774d4a`), changed on 2026-12-26 to work on any BLAST database of the reads, and on 2026-12-27 to accept seeds with spaces in their names, with its seeds for animals |
| `seed_PP146516_cox1.fasta` | bases 1230 to 2529 of [PP146516](https://www.ebi.ac.uk/ena/browser/view/PP146516), in *cox1* of an *Oikopleura* mitochondrial genome |

NOVOLoci can use the same database: branch `makeblastdb-index`, section "Index the reads" of its README.

```
job=$(sbatch --parsable index.sbatch READS.fastq.gz /bucket/UNIT/FOLDER/index/NAME IMAGE.sif)
sbatch --dependency=afterok:$job --kill-on-invalid-dep=yes nanoplasty.sbatch /bucket/UNIT/FOLDER/index SEED.fasta /bucket/UNIT/FOLDER IMAGE.sif
```

Submit from this folder. The jobs delete their files on `/flash` when they end, unless Slurm kills them. Licence: AGPL-3.0, as NANOPlasty.
