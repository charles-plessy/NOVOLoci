#!/usr/bin/env perl
# compare_logs.pl RUN_A RUN_B: how far two runs that were stopped did the same. The logs of each contig are compared line by line, without times and
# paths (plain_logs.pl), up to the end of the shorter one, less its last line, which may be cut. If the two folders hold no logs, the copies that
# steps.pl made of the first two patched runs on the whole genome are compared (../runs/genome_patched_*/*.logs).
use strict;
use warnings;
use File::Basename;
die "Usage: compare_logs.pl RUN_A RUN_B\n" unless (@ARGV == 2);
my $here = dirname(__FILE__);
if (!grep { glob("$_/log_extended_* $_/logs/log_extended_*") } @ARGV)
{
    my @copies = sort(glob(dirname($here)."/runs/genome_patched_*/*.logs"));
    @ARGV = @copies[0, 1] if (@copies >= 2);
}
print "$ARGV[0]\n$ARGV[1]\n";
my %logs;
foreach my $i (0, 1) { foreach my $f (glob("$ARGV[$i]/log_extended_* $ARGV[$i]/logs/log_extended_*")) { $logs{substr($f, length($ARGV[$i]) + 1)}[$i] = 1; } }
print join("\t", qw(log lines_1 lines_2 steps_compared result)), "\n";
my ($same, $different, $steps) = (0, 0, 0);
foreach my $log (sort keys %logs)
{
    if (!$logs{$log}[0] || !$logs{$log}[1]) { print join("\t", $log, "", "", "", "only in run ".($logs{$log}[0] ? 1 : 2)), "\n"; next; }
    my @text;
    foreach my $i (0, 1) { open(my $in, "-|", "perl", "$here/plain_logs.pl", $ARGV[$i], $log) or die "plain_logs.pl: $!\n"; $text[$i] = [<$in>]; close($in); }
    my ($shorter) = sort { $a <=> $b } (scalar(@{$text[0]}), scalar(@{$text[1]}));
    my $end = @{$text[0]} == @{$text[1]} ? $shorter : $shorter - 1;
    my ($line, $count) = (0, 0);
    while ($line < $end && $text[0][$line] eq $text[1][$line]) { $count++ if ($text[0][$line] =~ m/ LAST_1000_matches$/); $line++; }
    my $result = $line >= $end ? "the same" : "different from line ".($line + 1);
    if ($line >= $end) { $same++; } else { $different++; }
    $steps += $count;
    print join("\t", $log, scalar(@{$text[0]}), scalar(@{$text[1]}), $count, $result), "\n";
}
print "Logs in both runs: ", $same + $different, "; the same: $same; different: $different; steps before a difference or the end: $steps\n";
