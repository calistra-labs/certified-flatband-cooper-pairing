#!/usr/bin/env perl
# Independent exact-rational cross-check of the published weak-hopping tables.
# Uses the core Perl Math::BigInt and Math::BigRat modules.
use strict;
use warnings;
no warnings 'portable';
use Math::BigInt;
use Math::BigRat;
sub rat { Math::BigRat->new("$_[0]") }
sub power2 { rat(2)->bpow($_[0]) }
sub wordval {
 my $w=shift;
 my $base=Math::BigInt->new(2)->bpow(52);
 my $exp=$w->copy->bdiv($base)->numify;
 die "expected a positive normal binary64" unless $exp>0 && $exp<2047;
 return rat($base+$w->copy->bmod($base))->bmul(power2($exp-1075));
}
sub hexval {
 my $s=shift; $s =~ /^0x([01])\.([0-9a-f]+)p([+-]?\d+)\z/ or die "bad hex $s";
 my ($iv,$fr,$e)=($1,$2,$3);
 return rat(Math::BigInt->from_hex("0x$iv$fr"))->bmul(power2($e-4*length($fr)));
}
sub filetext {open my $h,'<',$_[0] or die $!;local $/;<$h>}
@ARGV == 2 || @ARGV == 3 or die "Usage: $0 verification-log theorem.tex [unpacked-archives]\n";
my ($receipt,$tex)=map {filetext($_)} @ARGV[0,1];
my @p=(166,208,240,264,281,295,186,242,290,331,366,396,219,322,416,399,327,202,5,60,10,194,10,246,5,80);
my @q=((100000)x18,(10000,100000)x4);
my ($n,$bump,$rows,$rects,$npack,$i)=(0)x6;
for my $s (split /\n/,$receipt) {
 if($s =~ /(?:td\*|dU)\s+(\d+)\/(\d+)\s+(0x\S+)\s+([<>=])\s+(0x\S+)\s+(0x[0-9a-f]{16})\s+>\s+(\+?1|0)ulp\s+PASS/) {
   my($p,$q,$nh,$rel,$ch,$bits,$b)=($1,$2,$3,$4,$5,$6,$7);
   die "domain mismatch $n\n" unless $p==$p[$n] && $q==$q[$n];
   my $target=rat("$p/$q"); my $w=Math::BigInt->from_hex($bits);my $hi=wordval($w);my $lo=wordval($w-1);
   die "containment $n" unless $lo<$target && $target<$hi && hexval($ch)==$hi;
   my $nearest=($target-$lo < $hi-$target)?$lo:$hi;
   die "nearest $n" unless hexval($nh)==$nearest && (($nearest<$target) eq ($rel eq '<')) && (($nearest==$lo)?1:0)==$b;
   my @tr=grep {index($_,"{$bits}")>=0 && index($_,"{$nh}")>=0 && index($_,"{$ch}")>=0 && index($_,"\$$p/$q\$")>=0} split /\n/,$tex;
   die "missing tex $n" unless @tr;
   $n++;$bump+=$b;
 }
 if($s =~ /^(?:paper-4bond|sym-2bond|bridge-1bond)\s+\d+\/2\s+\dring-QDI/) {
   my @w=split /\s+/,$s; my ($radius,$mu,$two,$du,$di,$gap)=@w[3,8..12];
   my $dif=rat($two)-2*rat($mu);
   $s=~/\[dec a2-2mu1=([-\d.]+)\]/ or die "no delta";
   die "row $rows" unless rat($1)==$dif && $dif<0 && rat($du)<0 && rat($di)<0 && rat($gap)>0 && rat($radius)==rat("$p[$rows]/100000");$rows++;
 }
 if($s =~ /\[CLOSED RECT.*U\/t in \[([\d.]+), ([\d.]+)\] x t_d\/t in \[(-[\d.]+), \+([\d.]+)\].*mu1>=([\d.]+) \| a2<=([\d.]+) \| Delta_unif<=([-\d.]+) \| Delta_inf<=([-\d.]+) \| gap>=([\d.]+)/) {
   my($ulo,$uhi,$lo,$hi,$mu,$two,$du,$di,$g)=map{rat($_)}($1,$2,$3,$4,$5,$6,$7,$8,$9);
   my $j=18+2*$rects;my $ctr=rat(($rects==0||$rects==3)?'3/2':'3');
   die "rectangle $rects" unless ($ulo+$uhi)/2==$ctr && ($uhi-$ulo)/2==rat("$p[$j]/10000") && $lo==-$hi && $hi==rat("$p[$j+1]/100000") && $two-2*$mu<0 && $du<0 && $di<0 && $g>0;
   $rects++;
 }
 if ($s =~ /(?:a1|mu1)_lo_hex=(0x[0-9a-f.p+-]+), (?:a1|mu1)_lo_12dn=([\d.]+)/) {
   my ($v,$printed)=(hexval($1),rat($2));die "constOffset" unless $printed <= $v && $v < $printed+rat('1/1000000000000');$npack++;
 }
}
die "incomplete: $n $bump $rows $rects $npack" unless $n==26 && $bump==13 && $rows==18 && $rects==4 && $npack==5;
print "Verified exactly $n dyadic ceilings including their predecessors, nearest representations, paper encodings and prescribed rational domains. $bump required one increment.\nVerified $rows finite-parameter rows and $rects closed rectangles have a strictly negative printed two-hole difference, negative bounds and a positive gap. All $npack payload-offset strings are the floors of the exported offsets to 12 decimals.\n";

# Compare every displayed data cell to the prover's typesetting output.
my %table;
while ($tex =~ /\\begin\{table\}(.*?)\\end\{table\}/sg) {
    my $body=$1;
    $table{$1}=$body if $body =~ /\\label\{tab:thermo-([\w-]+)\}/;
}
sub cells {
    my ($line)=@_; $line =~ s/\\\\.*$//; $line =~ s/\s+//g;
    return [split /&/, $line];
}
sub collect_rows {
    my ($key,$pattern)=@_;
    exists $table{$key} or die "missing table $key";
    return map {cells($_)} grep { /$pattern/ && /&/ } split /\n/, $table{$key};
}
my @single=collect_rows('1r', qr/^\s*\$\d/);
my @strip=collect_rows('18', qr/^\s*[PSB]\s*&/);
my @rect=collect_rows('rect', qr/^\s*\\texttt/);
my @ceil=collect_rows('endpoints', qr/^\s*(?:\\texttt|Rect\.)/);
my @archive=collect_rows('archive', qr/^\s*(?:Single ring|\\texttt)/);
die "unexpected table sizes" unless @single==12 && @strip==18 && @rect==4 && @ceil==26 && @archive==5;
my @whole;
for my $i (0..5) {
    die "mismatched single-ring panels" unless $single[$i][0] eq $single[$i+6][0];
    push @whole, [@{$single[$i]}, @{$single[$i+6]}[1..5]];
}
my %family=(P=>'paper-4bond',S=>'sym-2bond',B=>'bridge-1bond');
$_->[0]="\\texttt{".$family{$_->[0]}."}" for @strip;
$_->[3]=~s/\^(?:\*|\\dagger)// for @rect;
my @tables=(\@whole,\@strip,\@rect);
for my $k (1..3) {
    my $marker="TEX_TABLE_".$k;
    $receipt =~ /^\Q$marker\E_BEGIN\n(.*?)^\Q$marker\E_END$/ms or die "no emitted table $k";
    my @out=map {cells($_)} grep {length} split /\n/,$1;
    my @paper=@{$tables[$k-1]};
    die "row count $k" unless @out==@paper;
    for my $i (0..$#out) {
        die "table $k row ".($i+1)." differs" unless join('|',@{$out[$i]}) eq join('|',@{$paper[$i]});
    }
}
my @records=grep {/ (?:td\*|dU)\s+\d+\/\d+\s+0x.*ulp\s+PASS$/} split /\n/,$receipt;
die "expected 26 endpoint records" unless @records==@ceil;
for my $i (0..$#ceil) {
    $records[$i] =~ /^(.*?)\s+(td\*|dU)\s+(\d+\/\d+)\s+(\S+)\s+([<>=])\s+(\S+)\s+(0x[0-9a-f]{16})\s+>\s+(\+?[01])ulp\s+PASS$/ or die;
    my ($label,$kind,$fraction,$nearest,$rel,$ceiling,$bits,$bump)=($1,$2,$3,$4,$5,$6,$7,$8);
    my $paper=$ceil[$i][0];
    $paper =~ s/\\texttt\{([^}]+)\}/$1/g; $paper =~ s/Rect\.~/rect/g;
    $paper =~ s/U_0/U0/g; $paper =~ tr/$//d; $label =~ s/\s+//g;
    die "endpoint label $i ($paper, $label)" unless $paper eq $label;
    my @expected=($ceil[$i][0], $kind eq 'td*' ? '$t_d^*$' : '$\delta_U$', '$'.$fraction.'$',
                  "\\texttt{$nearest}", '$'.$rel.'$', "\\texttt{$ceiling}", "\\texttt{$bits}", '$>$',
                  '$'.$bump.'\,\mathrm{ulp}$');
    die "endpoint fields $i" unless join('|',@expected) eq join('|',@{$ceil[$i]});
}
print "Every printed cell of Tables 1-4 agrees with the matching generated row, including tuning weights and endpoint labels.\n";
my @names=qw(ring_u15 ring_u30 2r_u15 2r_u30 2r_sym2b);
my @models=('Singlering','Singlering','\texttt{paper-4bond}','\texttt{paper-4bond}','\texttt{sym-2bond}');
for my $i (0..$#archive) {
    my ($model,$u,$blocks,$printed,$decimal)=@{$archive[$i]};
    $blocks =~ tr/,//d;
    die "archive row identity $i" unless $model eq $models[$i] && $u eq ($i==0||$i==2?'$3/2$':'$3$') && $blocks==($i<2?85:1072);
    $printed =~ /\\texttt\{(0x[^}]+)\}/ or die; my $ell=hexval($1);
    $receipt =~ /^=== \Q$names[$i]\E ===\n(?:(?!^===).*?)^PASS \[C11 CSDP1-2RDM\]:[^\n]* verifiedLo=(\S+) claimed=(\S+)/ms
      or die "missing original C11 replay for $names[$i]";
    my ($verified,$claim) = ($1,$2);
    die "archive claim or decimal $i" unless hexval($verified)==$ell && hexval($claim)==$ell &&
      rat($decimal) <= $ell && $ell < rat($decimal)+rat('1/1000000000000');
    next unless defined $ARGV[2];
    open my $f, '<:raw', "$ARGV[2]/$names[$i].csdp1" or die $!;
    read($f,my $header,104)==104 or die "truncated archive";
    die "unexpected archive header" unless substr($header,0,8) eq "CSDP1\0\0\0" &&
        unpack('V',substr($header,12,4))==2 && unpack('V',substr($header,60,4))==$blocks;
    my ($word,$offset)=map { Math::BigInt->from_hex('0x'.unpack('H*',scalar reverse substr($header,$_,8))) } (40,72);
    die "archive wire values $i" unless wordval($word)==$ell && $offset==$word+1 && substr($header,80,24) eq ("\0"x24);
}
print "Table 5 agrees with the five original C11 replays, including the exact hexadecimal endpoints and all twelve decimal places rounded downward.\n";
print "The five archive header claims and payload constants have the stated one-step separation.\n" if defined $ARGV[2];
