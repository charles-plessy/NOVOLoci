#!/usr/bin/env perl
# Table of the reads that match one sequence, from the output of one blastn search on standard input
# (-outfmt "6 sseqid slen length pident qstart qend", the sequence as query, the reads as database).
#   matching_reads.pl LENGTH_OF_THE_SEQUENCE SHORTEST LOWEST_IDENTITY < blast.tsv > table.tsv
# Alignments shorter than SHORTEST bases or below LOWEST_IDENTITY (%) are left out. The alignments of a read can overlap, above all in repeats:
# "covered" counts each base of the sequence once per read. The last line, on standard error, sums the table up.
use strict;
use warnings;
my ($length, $shortest, $lowest) = @ARGV;
die "Usage: matching_reads.pl LENGTH SHORTEST LOWEST_IDENTITY < blast.tsv > table.tsv\n" unless (defined($lowest));
my (%reads, @order);
while (<STDIN>)
{
    chomp;
    my ($read, $read_length, $aligned, $identity, $from, $to) = split /\t/;
    next if ($aligned < $shortest || $identity < $lowest);
    push @order, $read unless (exists($reads{$read}));
    $reads{$read}{'length'} = $read_length;
    push @{$reads{$read}{'parts'}}, [$from, $to];
}
print join("\t", "read", "read_length", "alignments", "covered", "from", "to")."\n";
my ($bases, $sum) = (0, 0);
foreach my $read (@order)
{
    my @parts = sort { $a->[0] <=> $b->[0] } @{$reads{$read}{'parts'}};
    my ($covered, $end) = (0, 0);
    foreach my $part (@parts)
    {
        my ($from, $to) = @$part;
        $from = $end+1 if ($from <= $end);
        if ($to >= $from) { $covered += $to-$from+1; $end = $to; }
    }
    print join("\t", $read, $reads{$read}{'length'}, scalar(@parts), $covered, $parts[0][0], $end)."\n";
    $bases += $reads{$read}{'length'};
    $sum += $covered;
}
printf STDERR "Reads of the index that match the sequence of the seed: %d (%d bases); they cover its %d bases %.1f times on average\n", scalar(@order), $bases, $length, $sum/$length;
