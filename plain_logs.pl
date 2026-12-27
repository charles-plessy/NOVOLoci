#!/usr/bin/env perl
# plain_logs.pl RUN_FOLDER [LOG]: the logs of a run (or one of them) without what differs between runs that did the same: lines with times or
# process IDs, and the path of the folder. RUN_FOLDER is the folder that the program wrote to, or a copy of its logs with config.txt in it.
use strict;
use warnings;
my ($run, $only) = @ARGV;
my @folders = ($run);
if (open(my $in, "<", "$run/config.txt")) { while (<$in>) { push @folders, $1 if (m/^Output path\s+=\s+(\S+?)\/?\s*$/); } }
foreach my $log (defined($only) ? "$run/$only" : sort(glob("$run/log*.txt $run/logs/log*.txt")))
{
    open(my $in, "<", $log) or die "$log: $!\n";
    print "== ", substr($log, length($run) + 1), "\n";
    while (my $line = <$in>)
    {
        next if ($line =~ m/^Process ID: |TIME|SECONDS|seconds|^Total time|Date|time:/i);
        foreach my $folder (@folders) { $line =~ s/\Q$folder\E/<run>/g; }
        print $line;
    }
    close($in);
}
