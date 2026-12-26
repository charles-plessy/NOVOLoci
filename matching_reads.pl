#!/usr/bin/env perl
# Table of the reads that match one sequence, from the output of one blastn search on standard input
# (-outfmt "6 sseqid slen length pident qstart qend", the sequence as query, the reads as database).
#   matching_reads.pl SHORTEST LOWEST_IDENTITY SEED_FROM SEED_TO < blast.tsv > table.tsv
# Alignments shorter than SHORTEST bases or below LOWEST_IDENTITY (%) are left out. The alignments of a read can overlap, above all in repeats:
# "covered" counts each base of the sequence once per read, and "seed_covered" each base of its part SEED_FROM to SEED_TO. The last line, on
# standard error, sums the table up. Its depth is that of the seed, a part without repeats: where the sequence is repeated, a read covers it several times.
use strict;
use warnings;
my ($shortest, $lowest, $seed_from, $seed_to) = @ARGV;
die "Usage: matching_reads.pl SHORTEST LOWEST_IDENTITY SEED_FROM SEED_TO < blast.tsv > table.tsv\n" unless (defined($seed_to));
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
print join("\t", "read", "read_length", "alignments", "covered", "from", "to", "seed_covered")."\n";
my ($bases, $sum) = (0, 0);
foreach my $read (@order)
{
    my @parts = sort { $a->[0] <=> $b->[0] } @{$reads{$read}{'parts'}};
    my ($covered, $end, $on_seed) = (0, 0, 0);
    foreach my $part (@parts)
    {
        my ($from, $to) = @$part;
        $from = $end+1 if ($from <= $end);
        next if ($to < $from);
        $covered += $to-$from+1;
        $end = $to;
        $from = $seed_from if ($from < $seed_from);
        $to = $seed_to if ($to > $seed_to);
        $on_seed += $to-$from+1 if ($to >= $from);
    }
    print join("\t", $read, $reads{$read}{'length'}, scalar(@parts), $covered, $parts[0][0], $end, $on_seed)."\n";
    $bases += $reads{$read}{'length'};
    $sum += $on_seed;
}
printf STDERR "Reads of the index that match the sequence of the seed: %d (%d bases); depth on the seed itself: %.1f\n", scalar(@order), $bases, $sum/($seed_to-$seed_from+1);
