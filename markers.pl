#!/usr/bin/env perl
# Order and distances of markers on reads.
#   markers.pl MARKERS.fasta TABLE.tsv < ALIGNMENTS > SUMMARY
# MARKERS.fasta: headers ">NAME CONTIG LENGTH FROM TO", with the place of the marker in its contig (FROM > TO: across the end of a circle).
# ALIGNMENTS: blastn with the markers as queries and the reads as subjects, -outfmt "6 qseqid qlen qstart qend sseqid slen sstart send pident bitscore".
# A marker is counted on a read when at least half of it is aligned, with an identity of 80 % or more.
# TABLE.tsv has one line per read. Reads are turned so that the first of their markers, in the order of MARKERS.fasta, is on the + strand.
use strict;
use warnings;
my ($min_identity, $min_part) = (80, 0.5);
my ($marker_file, $table_file) = @ARGV;
my (@names, %rank, %place);
open(my $fh, "<", $marker_file) or die "$marker_file: $!\n";
while (<$fh>) {
    next unless /^>(\S+) (\S+) (\d+) (\d+) (\d+)/;
    $rank{$1} = @names; push @names, $1; $place{$1} = [$2, $3, $4, $5];
}
close $fh;

my (%hits, %read_length, %marker_length);
while (<STDIN>) {
    chomp;
    my ($m, $ml, $qs, $qe, $read, $rl, $ss, $se, $identity, $score) = split /\t/;
    next if $identity < $min_identity;
    ($read_length{$read}, $marker_length{$m}) = ($rl, $ml);
    my $strand = $ss <= $se ? "+" : "-";
    my ($lo, $hi) = $strand eq "+" ? ($ss, $se) : ($se, $ss);
    # where the marker would start and end on the read if all of it were aligned
    my ($left, $right) = $strand eq "+" ? ($lo - ($qs - 1), $hi + ($ml - $qe)) : ($lo - ($ml - $qe), $hi + ($qs - 1));
    push @{$hits{$read}}, {m => $m, strand => $strand, qs => $qs, qe => $qe, lo => $lo, hi => $hi, left => $left, right => $right, score => $score};
}

sub aligned { # bases of the marker in at least one alignment
    my ($sum, $end) = (0, 0);
    foreach my $h (sort { $a->{qs} <=> $b->{qs} } @_) {
        my $from = $h->{qs} > $end ? $h->{qs} : $end + 1;
        if ($h->{qe} >= $from) { $sum += $h->{qe} - $from + 1; $end = $h->{qe}; }
    }
    return $sum;
}
sub median { my @s = sort { $a <=> $b } @_; return $s[int($#s / 2)]; }

my (%copies, %reads_with, %depth, %pairs, %patterns);
open(my $out, ">", $table_file) or die "$table_file: $!\n";
print $out join("\t", qw(read length pattern before_first after_last markers)), "\n";
foreach my $read (sort keys %hits) {
    my $length = $read_length{$read};
    # alignments of the same marker at about the same place are parts of one copy
    my @groups;
    foreach my $h (sort { $b->{score} <=> $a->{score} } @{$hits{$read}}) {
        my ($g) = grep { $_->{m} eq $h->{m} && $_->{strand} eq $h->{strand} && abs($_->{left} - $h->{left}) < $marker_length{$h->{m}} / 2 } @groups;
        if ($g) { push @{$g->{parts}}, $h; $g->{score} += $h->{score}; }
        else { push @groups, {m => $h->{m}, strand => $h->{strand}, left => $h->{left}, score => $h->{score}, parts => [$h]}; }
    }
    my @found;
    foreach my $g (sort { $b->{score} <=> $a->{score} } @groups) {
        $g->{aligned} = aligned(@{$g->{parts}});
        next if $g->{aligned} < $min_part * $marker_length{$g->{m}};
        my ($first) = sort { $a->{lo} <=> $b->{lo} } @{$g->{parts}};
        my ($last) = sort { $b->{hi} <=> $a->{hi} } @{$g->{parts}};
        ($g->{left}, $g->{right}, $g->{lo}, $g->{hi}) = ($first->{left}, $last->{right}, $first->{lo}, $last->{hi});
        # two markers that resemble each other: the better one is kept
        next if grep { my $o = ($_->{hi} < $g->{hi} ? $_->{hi} : $g->{hi}) - ($_->{lo} > $g->{lo} ? $_->{lo} : $g->{lo}) + 1; $o > 0.5 * ($g->{hi} - $g->{lo} + 1) } @found;
        push @found, $g;
    }
    next unless @found;
    my ($guide) = sort { $rank{$a->{m}} <=> $rank{$b->{m}} || $b->{score} <=> $a->{score} } @found;
    if ($guide->{strand} eq "-") {
        foreach my $g (@found) {
            ($g->{left}, $g->{right}) = ($length + 1 - $g->{right}, $length + 1 - $g->{left});
            $g->{strand} = $g->{strand} eq "+" ? "-" : "+";
        }
    }
    @found = sort { $a->{left} <=> $b->{left} } @found;
    my %seen;
    foreach my $g (@found) { $copies{$g->{m}}++; $reads_with{$g->{m}}++ unless $seen{$g->{m}}++; $depth{$g->{m}} += $g->{aligned} / $marker_length{$g->{m}}; }
    foreach my $i (1 .. $#found) {
        my ($x, $y) = @found[$i - 1, $i];
        my @pair = ($x->{m} . $x->{strand}, $y->{m} . $y->{strand});
        # the same pair read on the other strand
        if ($rank{$x->{m}} > $rank{$y->{m}} ? $y->{strand} eq "-" : $x->{strand} eq "-") {
            @pair = map { tr/+-/-+/; $_ } reverse @pair;
        }
        push @{$pairs{"@pair"}}, $y->{left} - $x->{right} - 1;
    }
    my $pattern = join(" ", map { $_->{m} . $_->{strand} } @found);
    my $before = $found[0]{left} > 1 ? $found[0]{left} - 1 : 0;
    my $after = $found[-1]{right} < $length ? $length - $found[-1]{right} : 0;
    push @{$patterns{$pattern}}, [$length, $before, $after];
    print $out join("\t", $read, $length, $pattern, $before, $after, join(" ", map { "$_->{m}$_->{strand}:$_->{left}..$_->{right}" } @found)), "\n";
}
close $out;

print "Markers\nmarker\tlength\tin_contig\treads\tcopies\tdepth\n";
foreach my $m (@names) {
    my ($contig, $contig_length, $from, $to) = @{$place{$m}};
    printf "%s\t%d\t%s:%d-%d\t%d\t%d\t%.1f\n", $m, $from <= $to ? $to - $from + 1 : $contig_length - $from + 1 + $to, $contig, $from, $to, $reads_with{$m} // 0, $copies{$m} // 0, $depth{$m} // 0;
}
print "\nNeighbouring markers on the reads: bases between them\n", join("\t", qw(first second reads minimum median maximum in_contig)), "\n";
foreach my $pair (sort { @{$pairs{$b}} <=> @{$pairs{$a}} || $a cmp $b } keys %pairs) {
    my @d = sort { $a <=> $b } @{$pairs{$pair}};
    my ($x, $sx, $y, $sy) = $pair =~ /^(\S+)([+-]) (\S+)([+-])$/;
    my $known = "";
    if ($x ne $y && $sx eq $sy && $place{$x}[0] eq $place{$y}[0]) { # both in the same contig: along it, or around it if it is a circle
        my ($first, $second) = $sx eq "+" ? ($place{$x}, $place{$y}) : ($place{$y}, $place{$x});
        $known = $second->[2] - $first->[3] - 1;
        $known .= " (around: " . ($known + $first->[1]) . ")" if $known < 0;
    }
    print join("\t", split(/ /, $pair), scalar(@d), $d[0], median(@d), $d[-1], $known), "\n";
}
print "\nOrder of the markers on the reads (the 25 most frequent)\n", join("\t", qw(reads median_length longest most_bases_before most_bases_after markers)), "\n";
my @patterns = sort { @{$patterns{$b}} <=> @{$patterns{$a}} || $a cmp $b } keys %patterns;
foreach my $p (grep { defined } @patterns[0 .. 24]) {
    my @r = @{$patterns{$p}};
    my ($longest) = sort { $b <=> $a } map { $_->[0] } @r;
    my ($before) = sort { $b <=> $a } map { $_->[1] } @r;
    my ($after) = sort { $b <=> $a } map { $_->[2] } @r;
    print join("\t", scalar(@r), median(map { $_->[0] } @r), $longest, $before, $after, $p), "\n";
}
