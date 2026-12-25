#!/usr/bin/env perl
# Times of the steps of a NOVOLoci run, from its extended logs (log_extended_<project>_<seed>.txt), which only are read.
#   steps.pl RUN_FOLDER [SKIP]     prints a table, one line per log and one for all of them
# Works with NOVOLoci 1.0, patched or not. SKIP: a log whose name contains this text is left out.
# A step ends with the line "<seconds> TIME_ITERATION". Before it come "<seconds> TIME1", the search of the contig end in all reads, with the
# reading of the reads that match, and "<seconds> TIME_BLAST2", the alignment of these reads to the contig.
use strict;
use warnings;
my ($folder, $skip) = @ARGV;
die "Usage: steps.pl RUN_FOLDER [SKIP]\n" unless (defined($folder) && -d $folder);
my %of = ("TIME1" => "search", "TIME_BLAST2" => "align", "TIME_ITERATION" => "step");
my (%all, @rows);
opendir(my $dh, $folder) or die "$folder: $!\n";
my @logs = sort { (stat("$folder/$a"))[9] <=> (stat("$folder/$b"))[9] } grep { m/^log_extended_/ && !(defined($skip) && index($_, $skip) >= 0) } readdir($dh);
$ENV{'LC_ALL'} = "C";
foreach my $log (@logs)
{
    my (%t, $length, $longest);
    open(my $in, "-|", "grep", "-a", "-E", ' (TIME1|TIME_BLAST2|TIME_ITERATION|READ_LENGTH)$', "$folder/$log") or die "grep: $!\n";
    while (<$in>)
    {
        my ($value, $tag) = m/(\S+) (\S+)$/ or next;
        next unless ($value =~ m/^[0-9.eE+-]+$/);
        if ($tag eq "READ_LENGTH") { $length = $value; $longest = $value if (!defined($longest) || $value > $longest); next; }
        push @{$t{$of{$tag}}}, $value;
        push @{$all{$of{$tag}}}, $value;
    }
    close($in);
    push @rows, [$log =~ s/^log_extended_|\.txt$//gr, -s "$folder/$log", $longest // "NA", summary(\%t)];
}
push @rows, ["all", scalar(@logs)." logs", "NA", summary(\%all)];
print join("\t", "log", "bytes", "longest_contig", "steps", "hours", map { my $what = $_; map { $what."_".$_ } ("median_s", "p90_s", "max_s", "total_h") } ("step", "search", "align"))."\n";
print join("\t", @$_)."\n" foreach (@rows);

sub summary
{
    my ($t) = @_;
    my $steps = @{$t->{'step'} // []};
    my @values = ($steps, sprintf("%.2f", total($t->{'step'})/3600));
    foreach my $what ("step", "search", "align")
    {
        my @sorted = sort { $a <=> $b } @{$t->{$what} // []};
        if (@sorted) { push @values, (map { sprintf("%.2f", $_) } ($sorted[int(@sorted/2)], $sorted[int(0.9*$#sorted)], $sorted[-1])), sprintf("%.2f", total(\@sorted)/3600); }
        else { push @values, ("NA") x 4; }
    }
    return @values;
}

sub total { my $sum = 0; $sum += $_ foreach (@{$_[0] // []}); return $sum; }
