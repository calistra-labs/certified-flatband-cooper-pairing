#!/usr/bin/env perl
# Cross-check the supplement against the deposited receipts, without floating point.
use strict;
use warnings;
use FindBin qw($Bin);
use Math::BigRat;
my $paper = -d "$Bin/../paper" ? "$Bin/../paper" : "$Bin/..";
sub read_all {
    open my $fh, '<', $_[0] or die "$_[0]: $!";
    local $/;
    return scalar <$fh>;
}
sub rat { return Math::BigRat->new("$_[0]") }
@ARGV <= 1 or die "Usage: $0 [reflected-charge-output]\n";
my $receipt = read_all($ARGV[0] // "$Bin/results/reflected-removal.txt");
my $summary = read_all("$paper/charge-dressings.tex");
my $detail = read_all("$paper/Reflected-removal.tex");
my (@actual, @table, @note);
while ($receipt =~ /^REFLECTED_ENDPOINT spin=([01]) gradient=(\d) first=(\d) second=(\d) sign=(-?1)\s*$/mg) {
    push @actual, join ' ', ($1 ? 'Down' : 'Up'), $2, $3, $4, ($5 < 0 ? '-' : '+');
}
for my $row (split /\n/, $summary) {
    next unless $row =~ /^(Up|Down)\s*&/;
    my $spin = $1;
    while ($row =~ /\$([+-])\((\d),(\d),(\d)\)\$/g) {
        push @table, join ' ', $spin, $2, $3, $4, $1;
    }
}
while ($detail =~ /^(Up|Down)\s*&\s*(\d)\s*&\s*(\d)\s*&\s*(\d)\s*&\s*\$([+-])\$/mg) {
    push @note, join ' ', $1, $2, $3, $4, $5;
}
my %seen;
for (@actual) {
    my ($spin, $label) = split;
    die "Unexpected or duplicate gradient $_\n" if $label > 3 ||
        $label == ($spin eq 'Up' ? 0 : 2) || $seen{"$spin $label"}++;
}
die "Expected six endpoint identities\n" unless @actual == 6;
for my $rows (\@table, \@note) {
    die "Signed endpoint mismatch\n" unless join("\n",sort @$rows) eq join("\n",sort @actual);
}
print "All six signed gradient identities agree in both TeX tables and the verifier output.\n";

my $proof = read_all("$paper/bound-pair-proof.tex");
my $article = read_all("$paper/bound-pair-results.tex");
my ($strong) = $proof =~ /stronger within-block cutoff is \$(-\d+\/\d+)\$/;
die "Missing 12-site within-block cutoff\n" unless defined $strong;
my $eps = rat("1/1000");
for my $m (8,12) {
    my $name = $m == 8 ? 'eight' : 'twelve';
    my $energies = read_all("$Bin/results/$name-pole-bounds.txt");
    my ($half,$pair) = $proof =~ /^\h*$m\s*&\s*(-\d+\/\d+)\s*&\s*-\d+\/\d+\s*&\s*(-\d+\/\d+)/m;
    die "Missing exclusion thresholds for $m sites\n" unless defined $pair;
    my @cutoff = ($half, $m == 12 ? $strong : $pair);
    my ($row) = $proof =~ /^\h*$m\s*&\s*(\$-.*?)(?=\\\\)/m;
    my ($pole) = $article =~ /^\h*$m\s*&\s*\$\[([0-9.]+),/m;
    die "Missing pole data for $m sites\n" unless defined $row and defined $pole;
    my @v = map { rat($_) } ($row =~ /\$(-?\d+\.\d+)\$/g);
    die "Expected two energies, two gaps and one weight\n" unless @v == 5;
    my $h = rat(0);
    for my $k (0,1) {
        my $n = $m - 2*$k;
        my ($upper) = $energies =~ /^N=$n ground_energy\/t=\[[^,]+,(-?[\d.]+)\]/m;
        die "Invalid upper energy at M=$m N=$n\n" unless defined $upper && rat($upper) <= $v[$k];
        my $g = $v[2+$k];
        die "Invalid gap at M=$m N=$n\n" unless $eps < $g && $g <= rat($cutoff[$k]) - $v[$k];
        $h += $eps / ($g - $eps);
    }
    my $z = rat($pole);
    my @measured = $energies =~ /^ring\d+ pole_weight=\[([\d.]+),/mg;
    die "Invalid unperturbed pole at M=$m\n" unless @measured == $m/4 &&
        !grep { rat($_) < $z } @measured;
    # Prove sqrt(z) - sqrt(2)*h > sqrt(target) by two sign-checked squarings.
    my $target = $v[4];
    my $d = $z - $target - 2*$h*$h;
    die "Invalid perturbed pole at M=$m\n" unless $target > rat("7/10") &&
        $d > 0 && $d*$d > 8*$target*$h*$h;
    print "M=$m: Z > ",$target->as_float(5)," for epsilon <= 1/1000.\n";
}
