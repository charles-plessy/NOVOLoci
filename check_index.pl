#!/usr/bin/env perl
# Compares an index, one BLAST database made by the patched NOVOLoci with --db-only, with the reads that it was made from.
#   check_index.pl SCRIPT BLAST_DB_NP READS MIN_LEN RANGES TMP [PROCESSES]
# SCRIPT: the patched NOVOLoci1.0.pl or NANOPlasty0.7.pl, whose functions that take the reads from the database are used here. READS: FASTQ or
# FASTA file, one line per sequence, compressed or not. RANGES: number of ranges of reads that the program searches at the same time (Threads - 1).
# TMP: folder for small files. The exit status is 0 when nothing differs. Needs BLAST+ and Perl, no other module.
use strict;
use warnings;
use Time::HiRes qw(time);
my ($script, $folder, $reads, $min_length, $ranges, $tmp, $processes) = @ARGV;
die "Usage: check_index.pl SCRIPT BLAST_DB_NP READS MIN_LEN RANGES TMP [PROCESSES]\n" unless (defined($tmp));
$processes ||= 1;
my $db = "$folder/1a/1a";
my $failures = 0;
sub result { my ($ok, $text) = @_; $failures++ unless ($ok); printf "%-8s%s\n", $ok ? "ok" : "WRONG", $text; }

# The functions of the program itself, taken from its text
{
    open(my $in, "<", $script) or die "Can't open $script, $!\n";
    my $text = do { local $/; <$in> };
    my ($functions) = ($text =~ m/^(#Reads taken from the BLAST databases-+\n.*?)^my \$bdb_NP;/ms) or die "$script does not read BLAST databases\n";
    no strict;
    no warnings;
    eval $functions."\n1;" or die $@;
}
my $start = time;
my $bdb = bdb_open($db);
printf "%d reads in %d volumes, opened in %.0f s\n", $bdb->{'reads'}, scalar(@{$bdb->{'volumes'}}), time-$start;

# Each read of the file, beside the same read as blastdbcmd gives it and as the program takes it
$start = time;
my $fq;
if ($reads =~ m/\.gz$/) { open($fq, "-|", "gzip", "-dc", $reads) or die "gzip: $!\n"; }
elsif ($reads =~ m/\.bz2$/) { open($fq, "-|", "bzip2", "-dc", $reads) or die "bzip2: $!\n"; }
else { open($fq, "<", $reads) or die "Can't open $reads, $!\n"; }
open(my $blast, "-|", "blastdbcmd", "-db", $db, "-entry", "all", "-outfmt", "%t %s") or die "blastdbcmd: $!\n";
my ($n, $bases, $short, $short_bases, $kept_bases, $wrong_id, $wrong_blast, $wrong_program, $repeated) = (0) x 9;
my (%names, @first_repeated, $cut);
while (defined(my $name = <$fq>))
{
    my $seq = <$fq>;
    my $end = substr($name, 0, 1) eq "@" ? do { <$fq>; scalar(<$fq>) } : $seq;
    if (!defined($seq) || !defined($end)) { $cut = 1; last; }
    chomp($seq);
    if (substr($name, 0, 1) eq "@") { chomp($end); $cut = 1 if (length($end) != length($seq)); }
    $n++;
    $bases += length($seq);
    ($name) = ($name =~ m/^.(\S*)/);
    # Names such as 0d1e2f3a-4b5c-6d7e-8f90-a1b2c3d4e5f6 take 16 bytes in memory
    my $key = ($name =~ m/^[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}$/) ? pack("H*", $name =~ tr/-//dr) : $name;
    if (exists($names{$key})) { $repeated++; push @first_repeated, $name if (@first_repeated < 5); }
    $names{$key} = undef;
    if (length($seq) < $min_length) { $short++; $short_bases += length($seq); next; }
    $kept_bases += length($seq);
    $seq = uc($seq);
    my $line = <$blast>;
    if (!defined($line)) { $wrong_id++; next; }
    chomp($line);
    my ($id, $from_blast) = split / /, $line, 2;
    $wrong_id++ unless ($id =~ m/^1a${n}a\d+$/);
    $wrong_blast++ unless ($from_blast eq $seq);
    my $from_program = bdb_read($bdb, $id);
    $wrong_program++ unless (defined($from_program) && $from_program eq $seq);
}
$cut = 1 unless (close($fq));
my $left = 0;
$left++ while (<$blast>);
close($blast) or $left++;
%names = ();
printf "%d reads, %.0f bases in the file, %d reads (%.0f bases) shorter than %d; compared in %.0f s\n", $n, $bases, $short, $short_bases, $min_length, time-$start;
result(!$cut, "the read file is complete");
my %statistics;
open(my $in, "<", "$folder/statistics.txt") or die "Can't open $folder/statistics.txt, $!\n";
while (<$in>) { $statistics{$1} = $2 if (m/^(.*?)\s*: (\d+)/); }
result(($statistics{'Total count'} // -1) == $n && ($statistics{'Total length'} // -1) == $bases && ($statistics{'Reads below min length'} // -1) == $short,
    "NOVOLoci counted the same reads, bases and short reads");
result($bdb->{'reads'} == $n-$short && $left == 0 && $wrong_id == 0, "each read of $min_length bases or more is in the index, in the order of the file ($wrong_id of ".($n-$short)." missing or out of order)");
result($wrong_blast == 0, "$wrong_blast sequences differ, as given by blastdbcmd");
result($wrong_program == 0, "$wrong_program sequences differ, as read by ".($script =~ s/.*\///r));
printf "%-8s%d read names occur more than once%s\n", $repeated ? "LOOK" : "ok", $repeated, $repeated ? ": ".join(", ", @first_repeated)."..." : "";
if ($repeated > 0.01*$n && !$ENV{'ALLOW_REPEATED'}) { $failures++; print "WRONG   more than 1 % of the read names are repeated: is the file made of two copies?\n"; }

# The ranges: together, all reads once
$start = time;
my %parts = bdb_ranges($bdb, $ranges, "$tmp/range_", '1' => $db);
my ($listed, $listed_bases, $next, $gaps) = (0, 0, 0, 0);
my @order;
foreach my $k (sort { $a <=> $b } keys %parts)
{
    open(my $list, "-|", "blastdbcmd", "-db", $parts{$k}, "-entry", "all", "-outfmt", "%t %l") or die "blastdbcmd: $!\n";
    my $count = 0;
    while (<$list>)
    {
        my ($id, $length) = split;
        $listed++;
        $listed_bases += $length;
        $count++;
        my ($number) = ($id =~ m/^1a(\d+)a/);
        $gaps++ if ($number <= $next);
        $next = $number;
        push @order, $id if ($count == 1);
    }
    close($list) or $gaps++;
}
result($listed == $bdb->{'reads'} && $listed_bases == $kept_bases && $gaps == 0, sprintf("the %d ranges hold each read once: %d reads, %.0f bases (%.0f s)", scalar(keys %parts), $listed, $listed_bases, time-$start));

# Three reads searched as the programs search a contig end: the first 1,000 bases of the first read of three ranges
$start = time;
foreach my $id (@order[0, int(@order/2), $#order])
{
    my $query = "$tmp/query.fasta";
    open(my $out, ">", $query) or die "Can't write $query, $!\n";
    print $out ">query\n".substr(bdb_read($bdb, $id), 0, 1000)."\n";
    close($out);
    my ($found, $itself) = (0, 0);
    my @waiting = sort { $a <=> $b } keys %parts;
    my @running;
    while (@waiting || @running)
    {
        while (@waiting && @running < $processes)
        {
            open(my $search, "-|", "blastn", "-query", $query, "-db", $parts{shift @waiting}, "-outfmt", "6 sseqid", "-qcov_hsp_perc", "90", "-dust", "no", "-max_hsps", "1") or die "blastn: $!\n";
            push @running, $search;
        }
        my $search = shift @running;
        while (<$search>) { chomp; $found++; $itself++ if ($_ eq $id); }
        close($search) or result(0, "blastn failed");
    }
    result($itself == 1, "read $id finds itself $itself time in the ranges, and ".($found-$itself)." other reads");
}
printf "searches: %.0f s\n%s\n", time-$start, $failures ? "$failures checks failed" : "The index holds the reads of the file";
exit($failures > 0);
