#!/usr/bin/env perl
# Replay native OBC_Q records. Only exact controls use chi=0.
use strict;
use warnings;
use List::Util qw(min max sum);
use Scalar::Util qw(looks_like_number);
use POSIX qw(isfinite);
my $mode=shift // '';
my $pass=@ARGV && $ARGV[0] =~ /^--pass=(\d+)$/ ? $1 : 0;
shift @ARGV if $pass;
my $best=@ARGV && $ARGV[0] eq '--best';
shift @ARGV if $best;
my $history=@ARGV && $ARGV[0] eq '--history';
shift @ARGV if $history;
die "select one sweep mode\n" if (($best?1:0)+($history?1:0)+($pass?1:0))>1 || ($history && $mode ne '--sectors');
my $partial=@ARGV && $ARGV[0] eq '--partial';
shift @ARGV if $partial;
die "usage: analyze_open_strip.pl --sectors|--profiles|--correlations|--distances|--localization|--joint|--summary|--fits|--raw-fits|--audit [--pass=N|--best|--history] [--partial] LOG...\n"
    unless @ARGV && $mode =~ /^--(sectors|profiles|correlations|distances|localization|joint|summary|fits|raw-fits|audit)$/;
my (@all,%group,%ref,%series);
sub row {print join(",",@_),"\n"}
sub num {my ($v)=@_;die "invalid number\n" unless defined($v) && looks_like_number($v) && isfinite($v);return 0+$v}
sub key {return join('/',map {num($_)} @_)}
for my $file (@ARGV){
    open my $in,'<',$file or die "$file $!";
    my (%data,%seen);
    while(<$in>){
        my $frame=0;
        if(s/^PASS(\d+) //){$frame=$1;next if $frame!=$pass && !$best && !$history}
        elsif($pass && (/^OBC_Q \d+ \d+ 1024 / || /^(?:OPEN_ENERGY|OBC_SUM) .*?chi=1024 /)){next}
        if(/^(OPEN_ED|OPEN_ENERGY) /){
            my $ed=$1 eq "OPEN_ED";
            my %r=/\b(\w+)=(\S+)/g;
            if($ed){
                die "bad ED residual" if num($r{residual})>1e-8;
                @r{qw(chi seed V delta discard leak converged)}=(0,0,0,0,0,0,1);
            }
            for(qw(L h chi seed V E delta discard leak converged)){$r{$_}=num($r{$_})}
            my $k=key(@r{qw(L h chi seed V)},$frame);
            die "duplicate energy $k in $file\n" if exists $data{$k};
            $r{file}=$file;
            $r{sweeps}//='NA';$r{residual}//='NA';$r{block}//=0;
            $data{$k}=\%r;
        }elsif(/^OBC_Q /){
            my (undef,$L,$h,$chi,$seed,$V,$i,$q,$odd,@values)=split;
            my $k=key($L,$h,$chi,$seed,$V,$frame);
            my $r=$data{$k} or die "missing energy $k\n";
            die "bad row $k at $i\n" if $i!~/^\d+$/ || $i>=$L || @values != $L-$i ||
                defined $r->{q}[$i];
            $r->{q}[$i]=num($q);$r->{odd}[$i]=num($odd);
            for my $j ($i..$L-1){$r->{C}[$i][$j]=$r->{C}[$j][$i]=num($values[$j-$i])}
        }elsif(/^OBC_SUM /){
            my %r=/\b(\w+)=(\S+)/g;
            my $k=key(@r{qw(L h chi seed V)},$frame);
            $seen{$k}=num($r{raw_distance});
        }
    }
    close $in;
    for my $k (sort keys %data){
        my $r=$data{$k};my ($L,$h,$chi,$V)=@$r{qw(L h chi V)};
        next if $chi>0 && $chi<512 && !$r->{q} && !exists $seen{$k};
        unless(exists $seen{$k} && $r->{q} && @{$r->{q}}==$L){
            if($partial){warn "skipping incomplete sector $k in $file\n";next}
            die "incomplete charge data $k\n";
        }
        my ($err,$mirror,$distance,$odd,$sum,$square)=(0)x6;
        for my $i (0..$L-1){
            die "missing ring $i\n" unless defined $r->{q}[$i];
            my $line=sum(@{$r->{C}[$i]});
            $err=max($err,abs($line-$h*$r->{q}[$i]));
            $mirror+=abs($r->{q}[$i]-$r->{q}[$L-1-$i]);
            $sum+=$r->{q}[$i];$square+=$line;
            $odd+=$r->{odd}[$i] if $i<$L-1;
            for my $j ($i+1..$L-1){$distance+=($j-$i)*$r->{C}[$i][$j]}
        }
        die "distance mismatch $k\n" if abs($distance-$seen{$k})>1e-8;
        @$r{qw(sum sum2 row_defect mirror distance odd_sum)}=($sum,$square,$err,$mirror,$distance,$odd);
        $r->{edge1}=($r->{q}[0]+$r->{q}[-1]);
        $r->{edge2}=$L>=4 ? $r->{edge1}+$r->{q}[1]+$r->{q}[-2] : $sum;
        # The physical open hopping has spectrum +/- (2+2 cos(k)) per spin.
        # The absolute kinetic many-body bound is 4L. Repulsion is in [0,6L].
        # The squared spin-count violation bounds the out-of-sector mass.
        my $p=max(0,$r->{leak});die "invalid spin leakage $k\n" if $p>=1;
        $r->{proj_lo}=($r->{E}-$p*(10*$L+4*abs($V)))/(1-$p);
        $r->{proj_hi}=($r->{E}+$p*(4*$L+4*abs($V)))/(1-$p);
        $r->{number_ok}=int(abs($sum-$h)<1e-6 && abs($square-$h*$h)<1e-5 && $err<1e-5 &&
                              abs($r->{leak})<1e-7 && abs($r->{odd}[-1]-($h%2))<1e-6);
        $r->{objective}=$r->{E}+6*$r->{leak};
        push @all,$r;
        $ref{key($L,$h)}=$r if !$chi;
    }
}
die "no complete open-chain states\n" unless @all;
if($best){
    my %keep;
    for my $r (@all){
        my $k=key(@$r{qw(L h chi seed V)});
        $keep{$k}=$r if !$keep{$k} || $r->{objective}<$keep{$k}{objective};
    }
    @all=values %keep;
}
for my $r (@all){push @{$group{key(@$r{qw(V chi L)})}[$r->{h}]},$r}
@all=sort {$a->{V}<=>$b->{V} || $a->{chi}<=>$b->{chi} || $a->{L}<=>$b->{L} ||
    $a->{h}<=>$b->{h} || $a->{seed}<=>$b->{seed} || $a->{file} cmp $b->{file} || ($a->{chi} && $a->{sweeps}<=>$b->{sweeps})} @all;
my @idx=qw(L h chi seed V);
if($mode eq '--sectors'){
    my @fields=(@idx,qw(E sweeps block delta discard leak converged residual proj_lo proj_hi sum sum2 row_defect mirror edge1 edge2 distance odd_sum number_ok objective file));
    row(@fields);row(@$_{@fields}) for @all;
    exit;
}
if($mode eq '--profiles' || $mode eq '--correlations'){
    my $d=$mode eq '--profiles';
    if($d){row(@idx,qw(r q odd_prefix file))}else{row(@idx,qw(r s qq file))}
    for my $r (@all){
        for my $i (0..$r->{L}-1){
            if($d){row(@$r{@idx},$i,$r->{q}[$i],$r->{odd}[$i],$r->{file})}
            else{for my $j ($i..$r->{L}-1){row(@$r{@idx},$i,$j,$r->{C}[$i][$j],$r->{file})}}
        }
    }
    exit;
}
if($mode eq '--audit'){
    my $n=0;
    row(@idx,qw(energy_diff max_density_error max_odd_error max_correlation_error));
    for my $r (@all){
        next unless $r->{chi} && $r->{V}==0;
        my $s=$ref{key($r->{L},$r->{h})} or next;
        my ($q,$p,$c)=(0,0,0);
        for my $i (0..$r->{L}-1){
            $q=max($q,abs($r->{q}[$i]-$s->{q}[$i]));
            $p=max($p,abs($r->{odd}[$i]-$s->{odd}[$i]));
            for my $j ($i..$r->{L}-1){$c=max($c,abs($r->{C}[$i][$j]-$s->{C}[$i][$j]))}
        }
        row(@$r{@idx},$r->{E}-$s->{E},$q,$p,$c);$n++;
    }
    die "need both ED and GPU records of the same length\n" unless $n;
    exit;
}
if($mode eq '--distances'){
    row(qw(L chi V trim d terms seed0 seed1 seed2 C0 C1 C2 pair_minus_neutral pair_second_difference));
}
sub diagonal {
    my ($s,$trim,$L,$d)=@_;
    my @ix=$trim..$L-$trim-$d-1;
    my @x=map {my $r=$_;sum(map {$r->{C}[$_][$_+$d]} @ix)} @$s;
    my $diag=$d?0:sum(map {$s->[2]{q}[$_]-$s->[0]{q}[$_]} @ix);
    my $w=$d?1:.5;
    return (@x,$w*($x[2]-$x[0]-$diag),$w*($x[2]-2*$x[1]+$x[0]));
}
if($mode eq '--localization'){
    row(qw(L chi V seed0 seed1 seed2 sweeps0 sweeps1 sweeps2 Delta
        length1 length2 edge2_h1 edge2_h2 D_minus_neutral D_second_difference odd_minus_neutral
        trim sum_neutral_sub sum_second D_trim_neutral_sub D_trim_second
        tail_neutral_sub tail_second negative_neutral_sub negative_second all_converged number_ok));
}
row(qw(L chi V seed0 seed1 seed2 sweeps0 sweeps1 sweeps2 mass negative_joint negative_bins
    min_L1_to_probability max_row_defect D_second_difference negative_distance
    D_profile_product negative_profile_weight all_converged number_ok)) if $mode eq '--joint';
# Report charge moments, never turn negative entries into counts by clipping.
# The first distance removes the neutral background. The second finite
# difference also removes a term linear in the number of excess holes.
row(qw(L chi V E0 E1 E2 Delta seed0 seed1 seed2 spread0 spread1 spread2 abs_last_changes
    D_raw D_minus_neutral D_second_difference D_over_L odd_raw odd_minus_neutral
    edge2_h1 edge2_h2 mirror_h1 mirror_h2 all_converged number_ok projection_low projection_high sweeps0 sweeps1 sweeps2)) if $mode eq '--summary';
for my $k (sort {my @a=split('/',$a);my @b=split('/',$b);
    $a[0]<=>$b[0] || $a[1]<=>$b[1] || $a[2]<=>$b[2]} keys %group){
    my ($V,$chi,$L)=split('/',$k);
    if($partial && grep {!$group{$k}[$_]} (0..2)){warn "skipping incomplete triplet $k\n";next}
    if($mode eq '--localization' || $mode eq '--joint'){
        # Keep starts separate, including the competing separated pair.
        # For the latter the matching one-hole run uses the previous seed.
        for my $c (sort {$a->{seed}<=>$b->{seed}} @{$group{$k}[2]}){
            my $seed=$c->{seed};
            my ($b)=grep {$_->{seed}==$seed} @{$group{$k}[1]};
            ($b)=grep {$_->{seed}==$seed-1} @{$group{$k}[1]} if !$b && ($seed==5 || $seed==7 || $seed==15);
            my ($a)=grep {$_->{seed}==($seed==8?4:$b->{seed})} @{$group{$k}[0]} if $b;
            if(!$a || !$b){next if $partial;die "unmatched start for $k seed=$seed\n"}
            my @s=($a,$b,$c);
            if($mode eq '--joint'){
                # The signed joint matrix K has row sums rho_2 - rho_1
                # in the exact number sectors. Inspect it before summing over r.
                my ($mass,$negative,$negdist,$D,$rowerr,$prod,$rhoNeg,$negBins)=(0)x8;
                my @bins=(0)x$L;
                die "vanishing two-hole charge" if abs($c->{sum})<1e-9;
                for my $i (0..$L-1){
                    my $m=0;
                    my $p=$c->{q}[$i]/$c->{sum};
                    $rhoNeg-=$p if $p<0;
                    for my $j (0..$L-1){
                        my $w=($c->{C}[$i][$j]-2*$b->{C}[$i][$j]+$a->{C}[$i][$j])/2;
                        my $d=abs($j-$i);
                        $m+=$w;$mass+=$w;$D+=$d*$w;$bins[$d]+=$w;
                        if($w<0){$negative-=$w;$negdist-=$d*$w}
                        $prod+=$d*$p*$c->{q}[$j]/$c->{sum};
                    }
                    $rowerr=max($rowerr,abs($m-($c->{q}[$i]-$b->{q}[$i])));
                }
                for(@bins){$negBins-=$_ if $_<0}
                die "joint matrix check" if abs($D-($c->{distance}-2*$b->{distance}+$a->{distance}))>1e-8 ||
                    abs($mass-($c->{sum2}-2*$b->{sum2}+$a->{sum2})/2)>1e-8 || $negBins>$negative+1e-9;
                row($L,$chi,$V,(map {$_->{seed}} @s),(map {$_->{sweeps}} @s),
                    $mass,$negative,$negBins,$negative+abs($mass+$negative-1),
                    $rowerr,$D,$negdist,$prod,$rhoNeg,min(map {$_->{converged}} @s),min(map {$_->{number_ok}} @s));
                next;
            }
            my @len=map {my $u=$_; my $ss=sum(map {$_*$_} @{$u->{q}});$ss>0?$u->{sum}**2/$ss:'NA'} ($b,$c);
            for my $trim ($L>=8?(0,2):(0)){
                my @acc=(0)x8;
                for my $d (0..$L-1-2*$trim){
                    my @v=(diagonal(\@s,$trim,$L,$d))[3,4];
                    for my $j (0,1){
                        my $w=$v[$j];
                        $acc[$j]+=$w;$acc[$j+2]+=$d*$w;
                        $acc[$j+4]+=$w if 3*$d>$L;
                        $acc[$j+6]-=$w if $w<0;
                    }
                }
                row($L,$chi,$V,(map {$_->{seed}} @s),(map {$_->{sweeps}} @s),
                    $a->{E}+$c->{E}-2*$b->{E},@len,$b->{edge2},$c->{edge2},
                    $c->{distance}-$a->{distance},$c->{distance}-2*$b->{distance}+$a->{distance},
                    $c->{odd_sum}-$a->{odd_sum},$trim,@acc,
                    min(map {$_->{converged}} @s),min(map {$_->{number_ok}} @s));
            }
        }
        next;
    }
    my (@states,@spread);
    for my $h (0..2){
        my @v=sort {$best ? ($a->{objective}<=>$b->{objective}) : ($b->{number_ok}<=>$a->{number_ok} || $a->{E}<=>$b->{E})} @{$group{$k}[$h]//[]};
        die "no sector h=$h for $k\n" unless @v;
        push @states,$v[0];
        push @spread,@v==1 ? 'NA' : max(map {$_->{E}} @v)-min(map {$_->{E}} @v);
    }
    my ($a,$b,$c)=@states;
    if($mode eq '--distances'){
        for my $trim ($L>=8 ? (0,2) : (0)){
            for my $d (0..$L-1-2*$trim){
                my $terms=$L-2*$trim-$d;
                row($L,$chi,$V,$trim,$d,$terms,(map {$_->{seed}} @states),diagonal(\@states,$trim,$L,$d));
            }
        }
        next;
    }
    my $delta=$c->{E}+$a->{E}-2*$b->{E};
    my $drift=abs($a->{delta})+2*abs($b->{delta})+abs($c->{delta});
    my $d=$c->{distance}-$a->{distance};
    my $d2=$c->{distance}-2*$b->{distance}+$a->{distance};
    my $ok=min(map {$_->{number_ok}} @states);
    my $conv=min(map {$_->{converged}} @states);
    row($L,$chi,$V,(map {$_->{E}} @states),$delta,(map {$_->{seed}} @states),@spread,$drift,
        $c->{distance},$d,$d2,$d/$L,$c->{odd_sum},$c->{odd_sum}-$a->{odd_sum},
        $b->{edge2},$c->{edge2},$b->{mirror},$c->{mirror},$conv,$ok,
        $a->{proj_lo}+$c->{proj_lo}-2*$b->{proj_hi},
        $a->{proj_hi}+$c->{proj_hi}-2*$b->{proj_lo},(map {$_->{sweeps}} @states)) if $mode eq '--summary';
    $series{key($V,$chi)}{$L}=[$delta,$conv,$ok] if (($ok && $conv) || $mode eq '--raw-fits') && ($chi==512 || $chi==1024);
}
exit if $mode eq '--summary' || $mode eq '--distances' || $mode eq '--localization' || $mode eq '--joint';
sub line_fit {
    my ($x,$y)=@_;my $n=@$x;my $u=sum(@$x)/$n;my $v=sum(@$y)/$n;
    my $xx=sum(map {($_-$u)**2} @$x);die "singular fit\n" if $xx==0;
    my $b=sum(map {($x->[$_]-$u)*($y->[$_]-$v)} 0..$n-1)/$xx;
    my $a=$v-$b*$u;
    my $r=sqrt(sum(map {($y->[$_]-$a-$b*$x->[$_])**2} 0..$n-1)/$n);
    return ($a,$b,$r);
}
row(qw(chi V Lmin model intercept coefficient xi rms all_converged number_ok));
my $fitted=0;
for my $k (sort keys %series){
    my ($V,$chi)=split('/',$k);my $r=$series{$k};
    next if grep {!exists $r->{$_}} (20,32,48,64);
    for my $start (20,32){
        my @l=grep {$_>=$start} (20,32,48,64);
        my @d=map {$r->{$_}[0]} @l;my $conv=min(map {$r->{$_}[1]} @l);my $ok=min(map {$r->{$_}[2]} @l);
        my ($a,$b,$rms)=line_fit([map {1/($_*$_)} @l],\@d);
        row($chi,$V,$start,'inverse_square',$a,$b,'NA',$rms,$conv,$ok);
        $fitted++;
        next if $start!=20; # avoid a three-parameter fit to three data
        my ($best,$opt,$ix);
        for my $i (0..4096){
            my $xi=exp(log(.25)+$i/4096*log(4096));
            my @x=map {exp(-($_-$start)/$xi)} @l;
            my @trial=line_fit(\@x,\@d);
            if(!defined($best) || $trial[2]<$best->[2]){($best,$opt,$ix)=(\@trial,$xi,$i)}
        }
        row($chi,$V,$start,$ix==0||$ix==4096?'exp_boundary':'exp_shifted',
            $best->[0],$best->[1],$opt,$best->[2],$conv,$ok);
    }
}
die "no four-length set passed the requested selection\n" unless $fitted;
