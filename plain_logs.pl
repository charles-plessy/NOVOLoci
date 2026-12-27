#!/usr/bin/env perl
# plain_logs.pl RUN_FOLDER [LOG]: the logs of a run (or one of them) without what differs between runs that did the same: lines with times or
# process IDs, and the path of the folder. RUN_FOLDER is the folder that the program wrote to, or the compressed copy that steps.pl makes.
use strict;
use warnings;
my ($run, $only) = @ARGV;
my @folders = ($run);
sub reader { my ($file) = @_; my $in; return (-e $file && ($file =~ m/\.gz$/ ? open($in, "-|", "gzip", "-dc", $file) : open($in, "<", $file))) ? $in : undef; }
my $config = reader("$run/config.txt") // reader("$run/config.txt.gz");
if ($config) { while (<$config>) { push @folders, $1 if (m/^Output path\s+=\s+(\S+?)\/?\s*$/); } }
foreach my $log (defined($only) ? "$run/$only" : sort(glob("$run/log*.txt $run/logs/log*.txt $run/log*.txt.gz")))
{
    my $in = reader($log) or die "$log: $!\n";
    print "== ", substr($log, length($run) + 1), "\n";
    while (my $line = <$in>)
    {
        next if ($line =~ m/^Process ID: |TIME|SECONDS|seconds|^Total time|Date|time:/i);
        foreach my $folder (@folders) { $line =~ s/\Q$folder\E/<run>/g; }
        print $line;
    }
    close($in);
}
