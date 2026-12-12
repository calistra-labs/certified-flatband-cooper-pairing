# What a soft one-hole excitation would have to contain

Take $U/t=3/2,\ t_d/t=1/2$ and measure energy from the exact half-filled
ground state in units of $t$. Work in the unmarked sector. Use the notation,
reflection, history synthesis and certificates of
[Reflected removal](../Reflected-removal.tex). Set $s=3/4$.

## Three uniform lower bounds

Let $X$ be a finite sum of charge-minus-one operators on the A copy, each
supported within $R$ consecutive twins, where $R\ge1$ is fixed. Allow all
bright and dark-spin matrices on these intervals, arbitrary overlaps and
arbitrary spatial coefficients. Their union can be the whole chain.
Write $\theta$ for the linear order reversal of Reflected removal.

There exists $c_R>0$, independent of length and of the coefficients, such
that for any of the three choices
\[
 F=X_A,\qquad F=\theta(X)_B,\qquad F=X_A+\theta(X)_B
\]
one has
\[
  \langle F\Omega,H F\Omega\rangle\ge c_R\|F\Omega\|^2 .
\]
In addition one may take $c=2^{-56}$ in the same inequality for
**every physical linear removal**. First consider bright fields $F=b_A(f)+b_B(g)$, with independent
complex orbitals, either or both spins, both interference signs and no
restriction on spatial support. The estimates apply to periodic chains of
length at least $4R+8$ and to the stated ground-state limits. The second
result uses only length at least 12. Marks already have a positive
sector bound as proved in [Low-energy charge](../low-energy-charge.tex).

## A local estimate that can be summed

Use the normalized Hilbert--Schmidt norm $\|Y\|_\tau^2=\tau(Y^\dagger Y)$ on the
one-copy matrix algebra, where $\tau(1)=1$. The weighted history norm is
$\|Y\|_S^2=\mathrm{tr}(S Y^\dagger S Y)$. On an interval of $n$ twins,
\[
 \|Y\|_S^2\ge \nu_n\|Y\|_\tau^2,\qquad \nu_n>0 .
\]
Indeed use the two-history matrix-element extraction in the faithfulness
proof of Reflected removal with the exact matrix itself. Enlarge by one
twin on each side. The internal jump and interaction-derivative words
generate every matrix unit on the original interval, using three jumps
for a bright field and the spin-ladder identity for the dark matrices.
Ordered disjoint time bins give square-integrable weights via the two
independent functions $\exp(\pm sr)$. At time one let $C_n$ bound the
matrix-element extraction cost over unit bra and ket, finite by the finite
matrix-unit basis. At most $n+3$ bonds meet the box, so Jensen gives
$\nu_n=e^{-8(n+3)}/C_n^2$ using $\|Y\|\ge\|Y\|_\tau$.
This is where the interacting history isometry enters. No reduced-density
eigenvalue for the whole chain is assumed.

In fact the matrix cost grows at most **exponentially** with $n$. Use
three colors for consecutive centers of triples $i-1,i,i+1$ and three
ordered time windows in $(0,1)$, one per color. Fix once and for all
on each such triple weights synthesizing each one-twin matrix unit in
the interaction picture, supported entirely in its assigned time window.
This is possible by the ordered-bin construction within any open window.
The on-site interaction-picture conjugations are already included in the
frequency integrals. Let $K\ge1$ bound their $L^2$ norms over the three
windows and the finitely many units. Use an occupation and dark-spin
basis, so each matrix unit is homogeneous in fermion parity. Keep only
words of that parity, which does not increase the cost.

For a string of these units, records on disjoint triples of one color
can be merged in chronological order, including the sign of the sorting
permutation of odd jumps. There is no combinatorial volume loss. Summing
over interleavings partitions the Cartesian product of the separate time
simplexes, and the bonds uniquely identify the factors within that color.
Across colors the time windows fix the order even when triples overlap.
The resulting interaction-picture product has weight norm at most $K^n$.
An occupation-basis matrix unit on the whole interval is such a product
up to sign. Indeed in a fixed order each local unit imposes its own initial
and final local labels, and any parity strings act by fixed signs on those
labels. Permute the factors into color order by graded commutation.
The final factor $e^{-V_J}$ for the enlarged box $J$ occurs only once.

The two-history extraction map
$\sum_l |e_l\rangle\langle v|Y|w\rangle\langle e_l|$ thus costs at
most $8^{3n}K^{2n}$ by expanding the two unit vectors in the $8^n$
element basis and using the triangle inequality. It follows that one may
use
\[
 \nu_n=e^{-8(n+3)}8^{-6n}K^{-4n}.
\]

In the matrix picture the two removal vectors are $PXS$ and $PSX$,
where $P=(-1)^N$. Denote their energy seminorms by $e_A,e_B$.
The exact cross energy is
\[
 D(X)=2\operatorname{Re}\langle PXS,H(PSX)\rangle
   =\sum_{u\in{\cal U}}\|\{u,X\}\|_S^2\le2e_Ae_B .
\]
Here $H$ on matrices means the shifted reflected Hamiltonian. Indeed
$[u,PX]=-P\{u,X\}$ and $P$ commutes with $S$. Write $X=b(f)+Z$ by
orthogonal projection in normalized trace onto the single bright
annihilators, including both spins. I claim
\[
 D(X)\ \ge\ \lambda_R\|Z\|_\tau^2,\qquad
 \lambda_R=2\nu_{2R+2}/(2R+1)^2 .
\]

Use the orthonormal strings of distinct bright Majoranas times dark Pauli
matrices, with a fixed ordering. For each of the four Majorana labels $a$,
expand $\{\gamma_{i,a},X\}$ in those strings. On an odd string this
operation deletes the matching Majorana with coefficient of modulus two
and otherwise gives zero. For a fixed output string $T\ne1$ and label
$a$, call the resulting coefficient $z_i$. It can be nonzero only when
$i$ lies within distance $R-1$ of a fixed site of $T$. In particular
\[
 \sum_i |z_i|^2\le (2R+1)^2\sum_i |z_i+z_{i+1}|^2 .
\]
Start with the zero just outside that arc and telescope with alternating
signs, then apply Cauchy--Schwarz. Every input string of $Z$ has at least
one bright Majorana, and every deletion leaves a nonidentity string.
The single-Majorana subspace in charge minus one is precisely $b(f)$.
For each deletion label and output there is at most one input. Thus the
sum of the left sides over nonidentity strings and labels is at least
$4\|Z\|_\tau^2$. Each bond anticommutator is local on at most $2R+2$
twins by graded locality, even when $X$ fills the chain. Replacing the
two Majoranas of each spin by annihilation and creation divides the
sum of squares by two. The history estimate gives the claim.
The identity output was deliberately omitted, so the nodal orbital
requires a separate argument.

## Volume-independent upper estimates and the bare mode

Here is a convenient finite constant for the reverse estimates. Group the
strings of a field $Y$ of range $R$ by a chosen initial site of a supporting
$R$-interval. For each group the operator norm is at most $8^{R/2}$
times its normalized Hilbert--Schmidt norm by the local dimension. The same holds
after applying $\theta$, which preserves that norm and support.
If odd summands $Y_i$ are supported in intervals of length $l$ at these
positions, disjoint intervals have zero anticommutator with the adjoint.
Consequently
\[
 \Big\|\sum_i Y_i\Big\|^2
 \le\Big\|\Big\{\sum_i Y_i,\sum_j Y_j^\dagger\Big\}\Big\|
 \le 2(2l-1)\sum_i\|Y_i\|^2 .
\]
The shifted Hamiltonian acts on the vacuum vector of a field by commuting
with that field. In the unmarked sector the sum of onsite terms assigned
to a ring has norm at most three, the internal bright hopping at most
four and each inter-ring seam at most four. On $l$ consecutive rings the
commutator therefore costs at most $32(l+1)$ in operator norm and enlarges
the support by at most one ring on either side. In particular, with empty
product one, set
\[
 M_{R,p}=\sqrt{2(2R+4p-1)}\,8^{R/2}
            \prod_{j=0}^{p-1}32(R+2j+1).
\]
Then $\|H^pY_A\Omega\|,\|H^p\theta(Y)_B\Omega\|\le M_{R,p}\|Y\|_\tau$
for $p=0,1,2$. This argument uses the physical odd fields before
reflection. It also applies to dark-spin factors. Write
$M=\sqrt{M_{R,0}M_{R,1}}$, so either energy seminorm is at most
$M\|Y\|_\tau$.

For the bare removal the second-moment estimate of Reflected removal gives
$\|H^{1/2}b_A(f)\Omega\|\ge 2^{-11/2}\|f\|_2$, also on B, including
both spins by spin orthogonality. In normalized trace
$\|b(f)\|_\tau=\|f\|_2/\sqrt2$. Put $d=2^{-5}$, normalize
$\|X\|_\tau=1$ and set $\rho=\min(1/2,d/(4M))$.
For $\|Z\|_\tau\le\rho$, the triangle inequality gives
$e_A,e_B\ge d\sqrt{1-\rho^2}-M\rho\ge d/2$.
Otherwise the cross estimate and the upper bound $M$ on each give
$e_A,e_B\ge\lambda_R\rho^2/(2M)$. For the reflected sum the squared
energy seminorm is $e_A^2+e_B^2+D(X)$. Thus a common choice is
\[
 c_R=\frac{\min(d/2,\lambda_R\rho^2/(2M))^2}{4M_{R,0}^2}.
\]
This applies to arbitrarily long wave packets of arbitrary matrices of
fixed range. It bounds the energy relative to the norm of the resulting
vector even if its norm is very small.

In particular there is a finite length-independent $C_0>0$ such that
$c_R\ge e^{-C_0 R}$ for every $R\ge1$, since the other factors are
polynomial or exponential in $R$. A family of these trial vectors with
Rayleigh quotients $\epsilon\downarrow0$ requires
$R\ge C_0^{-1}\log(1/\epsilon)$, regardless of the diameter of the wave
packet. This is a restriction on the length of the individual many-body
terms. It applies even when the packet diameter is much larger than
$1/\epsilon$.

## Both signs for independent linear removals

Resolve into unit orbitals of fixed momentum and spin. The two exchange
combinations $B_\pm=b_\pm\Omega$ and $D_\pm=d_\pm\Omega$ use the
$1/\sqrt2$ convention. For $B_+$ the cross energy of the bright field
is nonnegative, so its energy is at least $2^{-11}$. For $B_-$ use
the dressed field. Order reversal sends $d$ to $-d$.
The two-jump gradient estimate of Reflected removal gives
\[
 \langle D_-,H D_-\rangle
 =\tfrac12\big(e_A(d)^2+e_B(d)^2+\mathcal I(f)\big)
 \ge\gamma_*,\qquad \gamma_*=3\cdot2^{-21}.
\]
Here $2e_A(d)e_B(d)\ge\mathcal I(f)$ by Cauchy--Schwarz in the
energy form, so the two squared seminorms sum to at least $\mathcal I(f)$.
This sign is important. A lower bound on the occupation of $B_-$ alone
would not imply an energy bound. The exact hopping equation is
$s D_-=(H+j)B_-$, $0\le j=2+2\cos k\le4$. Hence
\[
 s\gamma_*
 \le|\langle H^{1/2}B_-,(H+j)H^{1/2} D_-\rangle|
 \le\|H^{1/2}B_-\|\,(\|H^{3/2}D_-\|+4\|H^{1/2}D_-\|).
\]
The identity holds including $j=0$. The local $d$ fields are a common onsite unitary
conjugate of the $b$ fields up to phase. Thus $\|D_-\|\le1$. The
matching estimate in Reflected removal gives $\|H D_-\|\le12+s<13$
for a unit orbital, also for a removal confined to one ring on the
two legs. In the latter case the first commutator is an odd operator
of norm below 13 on three rings. Commuting once more costs at most
$2(3\cdot3+3\cdot4+4\cdot4)=74$ times that norm. Sum the five-ring
results with the Fourier coefficients, whose squares sum to one.
The disjoint-anticommutator estimate above gives
$\|H^2D_-\|\le\sqrt{18}\cdot74\cdot13<4810$.
By Cauchy--Schwarz the second factor is at most
\[
 \sqrt{13\cdot4810}+4\sqrt{13}<288 .
\]
Since $s\gamma_*/288=2^{-28}$, the minus channel costs at least
$2^{-56}$ for a unit orbital.
Translation, spin and sublattice exchange make the channels orthogonal
in both norm and energy. A normalized canonical fermion has operator
norm one. Adding the channel bounds therefore proves, for independent
coefficients,
\[
 \langle F\Omega,H F\Omega\rangle\ge
 2^{-56}
       (\|f\|_2^2+\|g\|_2^2)
 \ge c\|F\Omega\|^2
\]
with $c=2^{-56}$.

An arbitrary physical orbital also has two dark components per ring.
Each dark removal creates precisely one mark, with different positions
or twins in orthogonal reducing sectors. Spin invariance and single
occupation give squared norm $1/2$ for each unit dark spinor.
The marked-sector lower bound $35/512$ therefore contributes at least
$35/1024$ per squared dark coefficient. The bright and dark changes of
basis are unitary, so for a general orbital $c(v)$ the bound is
\[
  \langle c(v)\Omega,Hc(v)\Omega\rangle\ge
  2^{-56}\|v\|_2^2\ge 2^{-56}\|c(v)\Omega\|^2 .
\]
For a fixed finite-support field the norm
and energy are local expectations, the latter by a single commutator.
Pass to the limit first at fixed coefficients. The upper estimates give
continuity in the coefficient norm, so the bounds also hold on the
corresponding form closures.

## Replay of local inputs

On 2026-12-12 the native `calistra-hubbard-flatband-landmark` run on
`zen5-1` with `--passivity-bootstrap reflected-charge` exited zero.
It verified 1,024 local columns for the interior algebra and the two
dark-spin ladders. The outward endpoint result was
$5.1065515776097\times10^{-7}>2^{-21}$ on each of three bond channels.
The altered dark-spin sign and corrupted Gram test were rejected.
See the [underlying local checks](results/reflected-removal.txt).
The estimates for linear combinations, spatial ranges and the passage to
infinite length above are analytic.

## Remaining obstruction

These are lower bounds on Rayleigh quotients of specified vector spaces.
They do not impose a lower edge on the spectral measure of a vector with
a high-energy component. The constants for matrix dressings deteriorate
with $R$. The reflected **difference** with general many-body dressing
has a negative cross term, and products with factors on both sublattices
are outside the single-copy argument. A proof of the unrestricted
one-hole gap would have to control those cancellations and the growth
of the dressing range, or bound the entire charged sector directly.
