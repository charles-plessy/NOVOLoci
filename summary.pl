#!/usr/bin/env perl
# summary.pl RUNS_FOLDER: tables of the benchmark, from runs.tsv and the tables of the steps (*.steps.tsv.gz) of all jobs.
use strict;
use warnings;
my $folder = shift @ARGV;
my (%group, @order, @genome);
foreach my $file (glob("$folder/*/runs.tsv"))
{
    open(my $in, "<", $file) or die "$file: $!\n";
    chomp(my $header = <$in>);
    my @names = split /\t/, $header;
    while (my $line = <$in>)
    {
        chomp $line;
        my %r; @r{@names} = split /\t/, $line, -1;
        $r{folder} = $file =~ s/\/runs\.tsv$//r;
        if ($r{part} eq "genome") { push @genome, \%r; next; }
        my $key = join("\t", $r{part}, $r{threads}, $r{version});
        push @order, $key unless $group{$key};
        push @{$group{$key}}, \%r;
    }
    close($in);
}
sub median { my @s = sort { $a <=> $b } grep { $_ =~ m/^[0-9.]+$/ } @_; return @s ? ($s[int($#s/2)] + $s[int(@s/2)])/2 : undef; }
sub show { my ($format, $value) = @_; return defined($value) ? sprintf($format, $value) : "NA"; }
sub distinct { my %s; $s{$_}++ foreach (@_); return scalar(keys %s); }

print "Complete runs. Times in seconds: median of the runs. alignment, consensus, step: means of the steps of a run.\n";
print "assembly: from the end of the databases to the end of the run. results, logs: number of different sets of contigs (names, order, sequences) and of logs.\n";
print join("\t", qw(part threads version runs failed total minimum maximum assembly steps reads_per_step alignment consensus step results logs)), "\n";
my %median;
foreach my $key (sort { my @x = split /\t/, $a; my @y = split /\t/, $b; $x[0] cmp $y[0] || $x[1] <=> $y[1] || $y[2] cmp $x[2] } @order)
{
    my @all = @{$group{$key}};
    my @r = grep { $_->{status} eq "0" && $_->{stopped} eq "no" } @all;
    my @total = sort { $a <=> $b } map { $_->{seconds} } @r;
    my @assembly = map { $_->{seconds} - $_->{seconds_before_assembly} } grep { $_->{seconds_before_assembly} ne "NA" } @r;
    $median{$key} = [median(@total), median(@assembly)];
    print join("\t", $key, scalar(@r), @all - @r, show("%.0f", median(@total)), show("%.0f", $total[0]), show("%.0f", $total[-1]), show("%.0f", median(@assembly)),
        show("%.0f", median(map { $_->{steps} } @r)), show("%.0f", median(map { $_->{reads_per_step} } @r)),
        (map { my $c = $_; show("%.2f", median(map { $_->{$c} } @r)) } qw(alignment consensus step_total)), distinct(map { $_->{md5_file} } @r), distinct(map { $_->{md5_logs} } @r)), "\n";
}
print "\nPatched against published: time of the whole run and of the assembly alone, in % of the published version\n", join("\t", qw(part threads total assembly)), "\n";
foreach my $key (sort grep { m/\tpublished$/ } @order)
{
    (my $other = $key) =~ s/published$/patched/;
    next unless ($median{$other} && defined($median{$key}[0]) && defined($median{$other}[0]));
    print join("\t", $key =~ s/\tpublished$//r, map { defined($median{$key}[$_]) && defined($median{$other}[$_]) && $median{$key}[$_] > 0 ? sprintf("%.0f", 100*$median{$other}[$_]/$median{$key}[$_]) : "NA" } (0, 1)), "\n";
}

if (@genome)
{
    print "\nRuns on a whole genome, stopped after the same time. Means and medians of the steps, in seconds; steps_per_hour: 3600 / mean time of a step.\n";
    print join("\t", qw(version repeat threads steps reads_per_step search alignment alignment_median consensus step step_median steps_per_hour)), "\n";
    foreach my $r (sort { $b->{version} cmp $a->{version} || $a->{repeat} <=> $b->{repeat} } @genome)
    {
        my %v;
        foreach my $file (glob("$r->{folder}/*.steps.tsv.gz"))
        {
            open(my $in, "-|", "gzip", "-dc", $file) or die "gzip: $!\n";
            <$in>;
            while (<$in>) { chomp; my @f = split /\t/; push @{$v{reads}}, $f[2]; push @{$v{search}}, $f[3]; push @{$v{alignment}}, $f[4]; push @{$v{consensus}}, $f[6]; push @{$v{step}}, $f[7]; }
            close($in);
        }
        my $n = @{$v{step} // []};
        if (!$n) { print join("\t", $r->{version}, $r->{repeat}, $r->{threads}, 0), "\n"; next; }
        my %mean = map { my $c = $_; my $s = 0; $s += $_ foreach (@{$v{$c}}); $c => $s/$n } keys %v;
        print join("\t", $r->{version}, $r->{repeat}, $r->{threads}, $n, show("%.0f", $mean{reads}), show("%.2f", $mean{search}), show("%.2f", $mean{alignment}), show("%.2f", median(@{$v{alignment}})),
            show("%.2f", $mean{consensus}), show("%.2f", $mean{step}), show("%.2f", median(@{$v{step}})), show("%.0f", 3600/$mean{step})), "\n";
    }
}
