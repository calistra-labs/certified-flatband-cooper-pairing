#!/usr/bin/env perl
# Replay the compact end-of-batch section of --parity-obc-eight --sweep-block 0.
# The full worker log also contains OBC_Q, usable with analyze_open_strip.pl.
use strict;
use warnings;
use List::Util qw(sum max min);
use Scalar::Util qw(looks_like_number);
use POSIX qw(isfinite);
die "usage: replay_continuous_strip.pl middle.out long.out\n" unless @ARGV;
my %groups;
sub num {
    my $v=shift;
    die "invalid number\n" unless defined($v) && looks_like_number($v) && isfinite($v);
    return 0+$v;
}
sub close_to {
    my ($a,$b,$tol,$what)=@_;
    die "$what mismatch $a vs $b\n" unless abs($a-$b)<=$tol;
}
for my $file (@ARGV){
    open my $f,'<',$file or die "$file $!";
    my (%lanes,$done);
    while(<$f>){
        if(/^OBC_FINAL /){
            my %r=/\b(\w+)=(\S+)/g;
            $r{$_}=num($r{$_}) for qw(lane L h seed chi V E leak norm sweeps converged);
            die "wrong protocol or duplicate lane\n" if exists $lanes{$r{lane}} ||
                $r{V} || $r{chi}!=1024 || $r{sweeps}<10 || $r{sweeps}>12 ||
                $r{h}<0 || $r{h}>2 || $r{leak} < -1e-7;
            close_to($r{norm},1,1e-6,"norm");
            $lanes{$r{lane}}=\%r;
        }elsif(/^OBC_(PASS|PROFILE|BINS) /){
            my ($kind,$id,@x)=split;
            my $r=$lanes{$id} or die "missing lane $id\n";
            @x=map {num($_)} @x;
            if($kind eq "OBC_PASS"){
                my ($i,$e,$dw,$total,$rank,$mv)=@x;
                die "bad sweep at $id $i\n" if @x!=6 || $i!=@{$r->{obj}//[]} || $rank!=1024 ||
                    $mv<=0 || $dw<0 || $total<$dw;
                push @{$r->{obj}},$e;
                push @{$r->{discard}},$dw;
            }else{
                die "bad $kind length or duplicate\n" if @x!=$r->{L} || exists $r->{$kind};
                $r->{$kind}=\@x;
            }
        }elsif(/^OBC_SIGNED /){
            my %r=/\b(\w+)=(\S+)/g;
            $r{$_}=num($r{$_}) for qw(lane h0_seed h1_seed mass distance negative negative_offdiag);
            die "duplicate signed statistics\n" if exists $lanes{$r{lane}}{signed};
            $lanes{$r{lane}}{signed}=\%r;
        }elsif(/^DMRG_GPU_BATCH physical_lanes=8 finished=8/){++$done}
    }
    close $f;
    die "incomplete batch $file\n" unless $done && $done==1 && keys(%lanes)==8;
    for my $id(0..7){
        my $r=$lanes{$id} or die "missing lane $id\n";
        my ($L,$h,$seed,$n)=@$r{qw(L h seed sweeps)};
        die "missing sweep or charge data\n" unless @{$r->{obj}}==$n && $r->{OBC_PROFILE} && $r->{OBC_BINS};
        my @x=@{$r->{obj}};
        close_to($x[-1],$r->{E}+6*$r->{leak},2e-7,"penalty at $L $h $seed");
        my @p=@{$r->{OBC_PROFILE}};
        my @b=@{$r->{OBC_BINS}};
        close_to(sum(@p),$h,0.001,"charge at $L $h $seed");
        close_to(2*sum(@b),$h*$h,0.002,"charge square at $L $h $seed");
        $r->{D}=sum(map {$_*$b[$_]} 0..$#b);
        $r->{step}=$x[-1]-$x[-2];
        $r->{up}=max(0,map {$x[$_]-$x[$_-1]} 1..$#x);
        my $width=$h>0?$h*$h/sum(map {$_*$_} @p):0;
        my $edge=$p[0]+$p[-1];
        printf "sector %d %d %d %d E=%.12f step=%.8g up=%.8g leak=%.8g discard=%.8g width=%.6f edge=%.6g conv=%d\n",
            $L,$h,$seed,$n,$r->{E},$r->{step},$r->{up},$r->{leak},$r->{discard}[-1],$width,$edge,$r->{converged};
        die "duplicate sector\n" if exists $groups{$L}{$h}{$seed};
        $groups{$L}{$h}{$seed}=$r;
    }
}
my (%delta,%previous,%matched);
for my $L(sort {$a<=>$b} keys %groups){
    my $g=$groups{$L};
    for my $s(sort {$a<=>$b} keys %{$g->{2}}){
        my $t=$g->{2}{$s};
        my $a=$t->{signed} or die "missing signed check\n";
        my $u=$g->{1}{$a->{h1_seed}} or die "missing h=1\n";
        my $v=$g->{0}{$a->{h0_seed}} or die "missing h=0\n";
        die "unmatched sweeps\n" unless $v->{sweeps}==$u->{sweeps} && $t->{sweeps}==$u->{sweeps};
        my $d=$t->{E}+$v->{E}-2*$u->{E};
        my $dist=$t->{D}-2*$u->{D}+$v->{D};
        close_to($dist,$a->{distance},1e-7,"signed distance");
        close_to($a->{mass},1,0.002,"signed mass");
        my @y=map {$t->{obj}[$_]+$v->{obj}[$_]-2*$u->{obj}[$_]} (0..$u->{sweeps}-1);
        printf "pair %d %d/%d physical=%.10f penalized=%.10f change=%.9g max_step=%.9g D20=%.6f signed=%.6f neg=%.6f off=%.6f\n",
            $L,$u->{seed},$s,$d,$y[-1],$y[-1]-$y[-2],max(map {abs($_->{step})} ($v,$u,$t)),
            $t->{D}-$v->{D},$dist,$a->{negative},$a->{negative_offdiag};
        print "penalty_series $L $s ",join(' ',map {sprintf "%.9f",$_} @y),"\n";
        $delta{$s}{$L}=$d;
        $previous{$s}{$L}=$y[-2];
        $matched{$s}{$L}=$y[9];
    }
}
# Three equally spaced lengths give exactly zero residual degrees of freedom
# for a free exponential. These are sensitivity checks, never error bars.
sub fits {
    my ($series,$tag)=@_;
    my @L=(32,48,64);
    return if grep {!exists $series->{$_}} @L;
    my @y=@$series{@L};
    my @x=map {1/($_*$_)} @L;
    my $mx=sum(@x)/3;my $my=sum(@y)/3;
    my $slope=sum(map {($x[$_]-$mx)*($y[$_]-$my)} 0..2)/sum(map {($_-$mx)**2} @x);
    my $tail=$y[2]-$x[2]*($y[2]-$y[1])/($x[2]-$x[1]);
    my $r=$y[1]!=$y[0]?($y[2]-$y[1])/($y[1]-$y[0]):-1;
    printf "sensitivity %s inv_sq=%.9f last_two=%.9f ",$tag,$my-$mx*$slope,$tail;
    if($r>0 && $r<1){printf "exp=%.9f xi=%.6f\n",($y[2]-$r*$y[1])/(1-$r),-16/log($r)}
    else{print "no_decaying_exponential\n"}
}
for my $s(sort keys %delta){
    fits($delta{$s},"physical_$s");
    fits($previous{$s},"penultimate_objective_$s");
    fits($matched{$s},"tenth_objective_$s");
}
