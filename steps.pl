#!/usr/bin/env perl
# steps.pl RUN_FOLDER: times of each step, from the extended logs of a run of NOVOLoci or NANOPlasty (seconds).
# reads: aligned to the end of the contig in this step; search: of the end of the contig in the databases (TIME1); alignment: of these reads,
# with the waiting for the results (TIME_BLAST2); kalign (TIME_MAFFT, a part of the consensus); consensus (TIME_CONSENSUS); step (TIME_ITERATION).
# When the table is written to a file NAME.steps.tsv, the logs are copied to the folder NAME.logs beside it, compressed, with the configuration file.
use strict;
use warnings;
my %column = (LAST_1000_matches => 0, TIME1 => 1, TIME_BLAST2 => 2, TIME_MAFFT => 3, TIME_CONSENSUS => 4, TIME_ITERATION => 5);
my $run = shift @ARGV;
my $copy = (readlink("/proc/self/fd/1") // "") =~ m/^(.*)\.steps\.tsv$/ ? "$1.logs" : "";
if ($copy ne "" && !-d $copy && !mkdir($copy)) { warn "$copy: $!\n"; $copy = ""; }
sub compressed { # file handle that writes a compressed file in the folder of the copies
    my ($name) = @_;
    open(my $out, "|-", "sh", "-c", 'exec gzip -c > "$1"', "sh", "$copy/$name.gz") or die "gzip: $!\n";
    return $out;
}
if ($copy ne "" && open(my $in, "<", "$run/config.txt")) { my $out = compressed("config.txt"); print $out $_ while (<$in>); close($out); close($in); }
print join("\t", qw(log step reads search alignment kalign consensus step_total)), "\n";
foreach my $log (sort { (stat($a))[9] <=> (stat($b))[9] || $a cmp $b } glob("$run/log_extended_* $run/logs/log_extended_*"))
{
    open(my $in, "<", $log) or die "$log: $!\n";
    my ($name) = $log =~ m/log_extended_(.*)\.txt$/;
    my ($step, @v) = (0, (0) x 6);
    my $out = $copy ne "" ? compressed($log =~ s/^.*\///r) : undef;
    while (<$in>)
    {
        print $out $_ if ($out);
        next unless (m/^([0-9.]+(?:e-?[0-9]+)?) (LAST_1000_matches|TIME1|TIME_BLAST2|TIME_MAFFT|TIME_CONSENSUS|TIME_ITERATION)\s*$/);
        $v[$column{$2}] += $1;
        next if ($2 ne "TIME_ITERATION");
        $step++;
        printf "%s\t%d\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\n", $name, $step, @v;
        @v = (0) x 6;
    }
    close($in);
    close($out) if ($out);
}
