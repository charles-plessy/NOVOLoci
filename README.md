# NOVOLoci - Haplotype-aware assembly of long-sequencing reads

## Contents

- [Overview](#Overview)
- [Getting help](#Getting-help)
- [Installation guide](#Installation-guide)
- [How to run](#How-to-run)
- [Demo](#Demo)
- [Citation](#Citation)


## Overview

NOVOLoci is a haplotype aware assembler for targeted assembly or whole genome assembly of small genomes.

We currently recommend limiting the assembly size to regions <20 Mb in targeted-mode and diploid genomes that are <250 Mb in WG-mode, with a minimum sequencing depth of 10x per haplotype.

If you do need to phase accuratly and you have HiFi or R10 ONT data, it is adviced to use Hifiasm, as it is has a much shorter runtime.

Currently it is only available for Nanopore, PacBio and hybrid options will be available soon.


## Getting help

Any issues/requests/problems/comments that are not yet addressed on this page can be posted on [Github issues](https://github.com/ndierckx/NOVOLoci/issues) and I will try to reply the same day.

Or you can contact me directly through the following email address:

nicolasdierckxsens at hotmail dot com 

If your assembly was unsuccessful, you could already add the log file and the configuration file to the mail, this could help me to identify the problem!

<a href="https://gbiomed.kuleuven.be/english/cme/research/laboratories/laboratory-for-cytogenetics-and-genome-research/laboratory-for-cytogenetics-and-genome-research" target="_blank"><img border="0" src="https://upload.wikimedia.org/wikipedia/commons/thumb/4/49/KU_Leuven_logo.svg/960px-KU_Leuven_logo.svg.png?_=20170712072519" width=auto height="70"></a><a href="https://www.oist.jp/research/research-units/grsu" target="_blank"><img border="0" src="https://upload.wikimedia.org/wikipedia/commons/thumb/9/95/OIST_logo.svg/960px-OIST_logo.svg.png?_=20230327070123" width=auto height="70"></a>


## Installation guide

### With Docker:

<code>docker pull ndierckx/novoloci:latest</code>

<code>docker run --rm ndierckx/novoloci  -c config.txt</code>

### OR

### With Singularity:

<code>singularity pull docker://ndierckx/novoloci:latest</code>

<code>singularity exec novoloci_latest.sif NOVOLoci1.0.pl -c config.txt</code>

OR 

<code>git clone https://github.com/ndierckx/NOVOLoci.git</code>

<code>cd NOVOLoci</code>

<code>singularity build novoloci.sif singularity.def</code>

<code>singularity run novoloci.sif -c config.txt</code> 

### OR

### With conda:

<code>conda create -n novoloci -c conda-forge -c bioconda novoloci</code>

<code>conda activate novoloci</code>

<code>novoloci -c config.txt</code>


### OR

### Install dependencies locally

- Install BLAST
- Install kalign
- Install Perl modules: MCE::Child and MCE::Channel
  
  <code>cpan install MCE</code>
  
  <code>perl NOVOLoci1.0.pl -c config.txt</code>

## How to run

### 1. Find a suitable seed (only Targeted approach)

- Sequence from a reference genome or from a previous assembly
- Length should be at least 500 bp
- Make sure you take a sequence before the complex region that you target, DO NOT start in repetitive or duplicated region!
- The format should be like a standard fasta file (first line: >Id_sequence)

### 2. Index the reads (optional)

NOVOLoci works on a BLAST database of the reads. It makes one by itself when you give the files with the reads in the configuration file (<code>Nanopore reads</code>, <code>PacBio reads</code>).
You can also make the database yourself, once for all runs on these reads. For a FASTQ file:

```
mkdir my_index
zcat reads.fastq.gz | awk 'NR%4==1 {print ">" substr($1,2)} NR%4==2' | makeblastdb -in - -dbtype nucl -title my_reads -out my_index/my_reads
```

`makeblastdb` reads FASTA, which `awk` makes here from FASTQ. For a FASTA file: `makeblastdb -in reads.fasta -dbtype nucl -title my_reads -out my_index/my_reads`

Then write the path of the folder in the configuration file, and leave <code>Nanopore reads</code> (or <code>PacBio reads</code>) empty:

```
Local DB and NP reads = /path/to/my_index/
```

- Each read needs its own name, the first word of its header line.
- Put all reads in the database: <code>Min read length</code> takes effect when NOVOLoci runs. The number of threads can also change between runs.
- If the folder has several databases, give the path of one, without the extension of its files: <code>/path/to/my_index/my_reads</code>
- NOVOLoci does not write in the database, so several runs can use it at the same time.
- The database that NOVOLoci makes is of the same kind: <code>BLAST_DB_NP/&lt;project name&gt;.*</code> (<code>BLAST_DB_PB</code> for PacBio) in the output folder. Give this folder to later runs.
- In whole-genome mode, the name of a contig begins with the number of the read that it was started from: <code>n25</code> is the 25th read of the Nanopore database, <code>p25</code> the 25th of the PacBio database.
  This command prints the header line of the read: `blastdbcmd -db my_index/my_reads -entry all -outfmt %t | sed -n 25p`

### 3. Create configuration file

You can download the example file (config.txt) and adjust the settings to your liking.  
Every parameter of the configuration file is explained below. 


### 4. Run NOVOLoci

conda       : <code>novoloci -c config.txt</code>

Docker      : <code>docker run --rm ndierckx/novoloci  -c config.txt</code>

Singularity : <code>singularity exec novoloci_latest.sif NOVOLoci1.0.pl -c config.txt</code>

Local       : <code>perl NOVOLoci1.0.pl -c config.txt</code>


## Demo

The demo contains a config file, seed sequence and ONT dataset for the targeted assembly of a 400 kbp region of 16p13 in the Human genome.
After installing NOVOLoci, you can try to run the demo, the assembly should be complete within 20 minutes on a standard laptop.


## Citation

https://www.biorxiv.org/content/10.1101/2025.08.08.669243v1.abstract

----------------------------------------------------------------------------------------------------------

## Configuration file

This is an example of a configuration file for the assembly of a chloroplast.
To make the assembler work, your configuration file has to have the exact same structure.
(Make sure there is always a space after the equals sign and every parameter is captured in one single line)

**1. Example of configuration file:**

<pre>

Project:
-----------------------
Project name          = projectname
Assembly length       = 1000000
Save assembled reads  = 
Seed Input            = /path/to/seed_file/Seed.fasta
Genome size           =
Ploidy                = 2
Circular              =
Threads               = 30
Output path           = /path/to/output_folder/
TMP path              = /path/to/temporary_folder/

Nanopore reads:
-----------------------
Nanopore reads        = /path/to/reads/
Local DB and NP reads = /path/to/database/
Sequencing depth NP   = 
R10                   =
Min read length NP    =

PacBio reads:
-----------------------
PacBio reads          = /path/to/reads/
Local DB and PB reads = /path/to/database/
Sequencing depth PB   = 
Min read length PB    =

</pre>

**2. Explanation parameters:**
<pre>

Project:
-----------------------
Project name          = Choose a name for your project, it will be used for the output files.
Assembly length       = If you want the assembly to terminate after a certain length, you can give the desired length; 
                        If you want to assemble the complete dataset write: "WG"
Save assembled reads  = All the reads used for the assembly will be stored in seperate files (yes/no)
Seed Input            = The path to the file that contains the seed sequence.
Genome size           = Either you give the genome size (in Gbp) or you give the sequencing depth below.
Ploidy                = Give the ploidy of the sample. If it is a very heterozygous diploid species (>2%), you can give ploidy 1
Circular              = "yes" for when the targeted sequence is circular, make sure to give an assembly length, it will try to circularize after reaching that length
Threads               = It is strongly adviced to use multiple cores for the assembly, give here the available cores
Output path           = /path/to/output_folder/
TMP path              = /path/to/temporary_folder/

Nanopore reads:
-----------------------
Nanopore reads        = The file with the reads, or a folder of such files: FASTA or FASTQ, also compressed with gzip or bzip2.
                        NOVOLoci makes a BLAST database of them in the output folder. Leave this empty when you give a database
Local DB and NP reads = A BLAST database of the reads, or the folder that holds it: one that you made with makeblastdb (see "Index the reads"),
                        or the folder BLAST_DB_NP of a previous run
Sequencing depth NP   = Give an estimation of the sequencing depth
R10                   = If you are using R10 data, please write "yes" here
Min read length NP    = Give the minimum read length to be used in the assembly, (default: 1000)

PacBio reads:
-----------------------
PacBio reads          = The file with the reads, or a folder of such files: FASTA or FASTQ, also compressed with gzip or bzip2.
                        NOVOLoci makes a BLAST database of them in the output folder. Leave this empty when you give a database
Local DB and PB reads = A BLAST database of the reads, or the folder that holds it: one that you made with makeblastdb (see "Index the reads"),
                        or the folder BLAST_DB_PB of a previous run
Sequencing depth PB   = 
Min read length PB    = Give the minimum read length to be used in the assembly, (default: 500)

</pre>
