# End charge in the thermodynamic binding proof

This supplement concerns the four-bond chain at $U/t=3/2$. Energies use $t=1$.
For $|t_d|/t\le37/2000$ it yields $m_2-2m_1\le-0.001752959169\,t$.
It replaces the norm induction in Step 3 of
[the thermodynamic theorem](../thermodynamic-limit-theorem.tex).
The local rotations, the exact flow identity, the lifted two-ring test, and
the dressed one-ring trial in the rotated representation are unchanged.
The improvement comes from the high energy of an odd number of electrons
on an unmarked ring and from summing all interior commutators by unitarity.

## Two different inverse bounds

Use $q_i=1-|\phi_i\rangle\langle\phi_i|$, with $\phi$ the isolated ring ground
vector. On an interval $I$ use $Q_I=1-|\phi_I\rangle\langle\phi_I|$ for the
complement of the product. The particle number and the two twin parities of
each ring are simultaneous labels for the diagonal penalties. Unmarked means
both twin parities are odd. Use the original two-ring test with neutral
penalty $\gamma(q_i 1_{N_i=4}+P_{S=0,\mathrm{ex},i})$ and penalty $\mu$
for $N_i\ne4$. On a bond **with both rings unmarked**, replace the latter
penalty by $o>\mu$ for each odd $N_i$. These are block conditions, so
dropping the extra penalty recovers the original test everywhere. Within an
entirely unmarked interval it applies at every bond, including the endpoint
half-weights obtained by averaging the two signs of the hopping and taking a
vacuum neighbor. The vacuum lift, reflection in ring parity and convex interpolation
are exactly as in Step 4. Denote the per-site allowance in this test by $\eta$.

Suppose earlier rotated remainders cost at most $\eta\sum q_i$ in absolute
quadratic form. On the unmarked, neutral, spin-singlet space perpendicular to
$\phi_I$, the internal Hamiltonian $G$ before the current rotation then
satisfies $G\ge g=2\gamma$ by the same count as in Step 3. If $P$ projects
onto odd charge at a specified end, a second ring must also be odd, so
$PGP\ge hP$ with $h=2o$. Both projections reduce the symmetry constraints.
Write $b$ for an upper bound on $\|PG(1-P)\|$. If $h>b^2/g$, then
\[
 \|G^{-1}P\|\le\alpha=\frac{\sqrt{1+(b/g)^2}}{h-b^2/g}.
\]
Indeed, for a source in $P$, eliminate the complementary component using
its inverse bound $1/g$. Its norm is at most $b/g$ times the first component,
whose Schur complement has the displayed lower bound. This estimate needs
only the one bond and the previously processed intervals touching this end.

For each unprocessed interval keep a sum of self-adjoint terms. A term
**designated by an end** in this accounting, called type A below, anticommutes
with $(-1)^{N_i}$ at its specified end. This designation has no relation
to a physical twin-parity defect. All other terms are type B. For an interval
of bond length $k$ about to be processed, let $a_k,b_k$ majorize the sums
of their norms and $v_k=a_k+b_k$. An A term sends the vacuum into $P$,
and has zero vacuum expectation. At $k\ge2$, for $2v_k<g$, the lowest
eigenvalue $\delta$ in the symmetry space lies in $[-v_k,v_k]$ and the
second is at least $g-v_k$. The eigenvector has nonzero vacuum overlap.
Write it as $\phi_I+w$ before normalization. Moving the perturbation on
$Q_I$ and $\delta w$ to the right of $Gw$, then using the two inverse
bounds, gives
\[
 s_k:=\|w\|\le
 \frac{\alpha a_k+b_k/g}{1-2v_k/g},\qquad
 |\delta|\le b_k+s_k v_k .
\]
The Kato generator has norm at most $s_k$. These arguments include the
case of zero vacuum source.

## Exact propagation on the interior

Set $x=1025/1024$, $W_m=(m+1)x^m$. Count norms per translate, assigning a
formal length to each wrapped contribution as in Step 3. At scale $k$, for
a term supported on a proper interval of length $m\ge k$ in bonds, sum
**all** generators contained in that interval in the homogeneous part
of the Duhamel equation. They give conjugation by a unitary on that interval.
The remaining generators that meet the interval have at most two placements
for each increment $1\le j\le k$. Use the cyclic injection of Step 3 for
wrapping and stop at the first wrap. The weighted rate of growth is bounded by
\[
 4s_k\sum_{j=1}^k W_{m+j}/W_m
 \le 4s_k x^k\left(k+\frac{k(k+1)}{2(m+1)}\right)
 \le 6W_k s_k .
\]
For A keep only interiors **avoiding** its specified end in the homogeneous
part. They commute with end parity. An extension on the opposite side
preserves the designation. One contained generator meets the specified end
and there is one extension per increment on that side. Transfer their
commutators to B, at weighted rate at most
$2s_k(1+\sum_j W_{m+j}/W_m)\le3W_k s_k$.
For clarity, in bounding the A-to-A rate one counts **only** opposite-side
extensions. The A-to-B rate includes the one interior term. Wrapped terms
can keep either designation assigned by the injection since they are never
processed again. In particular no claim about a physical end is made after
wrapping. The same rates apply when the source is already wrapped, since
its evolution is isometric.

Iteration is rigorous in each finite volume. Between insertions the
homogeneous propagators are isometries. Ordered time simplexes contribute
$1/n!$ at unit time, so the weighted series converges, also for a transfer
without growth of support. Equivalently the two norm sums are dominated by
a triangular exponential with the stated growth on both diagonal entries
and the transfer rate below the diagonal. At $k=1$ the sources have $m=2$.
The two rates can there be replaced by $16xr/3$ and $(2+8x/3)r$ where $r$
bounds $s_1$, since throughout this evolution $m\ge2$.

## The source across a single bond

Write $u$ for the positive hopping endpoint, $F=t_d V$ on a bond,
$v=8u$ and $v_0=u v_0^{(0)}$. Across a cut the four bright spin modes hop
with amplitude $2t_d$ after permuting the two orbital labels. For a unit
product vector with fixed charge on the inside,
\[
 \|F(\xi\otimes\zeta)\|^2 =
 4t_d^2\,\mathrm{tr}\big[\rho(1-\sigma)+(1-\rho)\sigma\big]\le16u^2 .
\]
Here $\rho,\sigma$ are the corresponding four-mode one-body density matrices,
with the outside labels permuted. This follows by the CAR, since equal-direction
two-hop expectations vanish on the inside. In an eigenbasis of $\rho$ each
summand is at most one because $0\le\rho,\sigma\le1$.
The Kato plane $\Pi$ lies in a fixed total charge on its interval $I$.
A vector on this plane tensored with the exterior is the sum of at most two
such products in an orthonormal inside basis. Thus $\|F\Pi\|\le f=4\sqrt2 u$.

For a bond crossing $I$ put $F'=Q_{\rm bond}FQ_{\rm bond}$. The removed
vacuum column and row together have norm at most $v_0$ since the vacuum
diagonal vanishes. Both $F,F'$ change $N_I$ by one in either direction,
so $\Pi F\Pi=\Pi F'\Pi=0$. Their commutators with the generator
$S_I=\Pi S_I\Pi$ have only opposite off-diagonal blocks relative to $\Pi$.
They are self-adjoint, hence their norms are at most $s_k f$ and
$s_k(f+v_0)$, respectively. Both commutators are type A at the exterior
site. For $j=1$ this remains true at the last proper source before a wrap,
which also adds just one site.

For the first rotation take $r=\sqrt{r_o^2+r_e^2}$ from the two-face and
two-Jacobian-row test in Step 2. Set
\[
 d=v_0r_o,\quad z=v_0+r(v+d),\quad
 R=d+r(1+r^2/4)z+r^2v+2rv_0,\qquad X=(1+r^2)z+2rv .
\]
The rotated interaction equals $F'+R_1$, with $R_1=Q R_1 Q$ and
$\|R_1\|\le R$. Indeed Step 2 bounds the rotated free part on $Q$ by
$r(1+r^2/4)z$. In the perturbation part, $Q e^S Q$ is a contraction at
distance at most $r^2/2$ from $Q$. Replacing it on both sides costs at most
$r^2v$. The two vacuum cross terms cost at most $2rv_0$ and the scalar
shift costs at most $d$. For
$Z(t)=e^{tS}(H_0+F)e^{-tS}-H_0$ the first derivative is bounded by $X$
from Step 2 since $\theta/\sin\theta\le1+r^2$ for $r<0.02$.
The second derivative is bounded by $2rX$. Linear interpolation between
$Z(0)=F$ and $Z(1)=F'+R_1+\delta$ therefore gives
\[
 \|Z(t)-[(1-t)F+t F']\|\le t(R+d)+t(1-t)rX .
\]
This follows by integrating the scalar Dirichlet Green kernel in norm.
In the exact flow identity there are two placements for the source of
length two. Integrating the interpolant using the off-diagonal estimate
and the error using the ordinary commutator estimate gives initial costs
\[
 A_0=2W_2r(f+v_0/2),\qquad B_0=2W_2r(R+d+rX/3).
\]
In particular the entire linear interpolant contributes to A.

## Closing the induction

Use budgets $A,B,S$ for $\sum_{k\ge2} W_k a_k,\sum W_k b_k,\sum W_k s_k$
respectively. Put
\[
 V=A+B,\quad C=1+5S/3,\quad D=CV+B,\quad
 \eta=2R+D,\qquad b=v+R+D/3 .
\]
For the last expression only one previously processed interval of each
length can meet a specified end *from inside*. The local Kato estimate at
$k\ge2$ is
\[
 \|D_k\|\le C v_k+b_k,\qquad \int_0^1\|Z_k(t)\|\,dt\le C v_k.
\]
To see this, $s_k\le S/3<0.01$ and $|\delta|\le v_k$ imply
$\|\zeta_k\|\le(1+2s_k)v_k$ in Step 2. On the complement of the vacuum
the rotated free part costs at most
$s_k(1+s_k^2/4)(1+2s_k)v_k$ and the rotated perturbation costs at most
$v_k$. Allow $|\delta|\le b_k+s_k v_k$ as an absolute error for the first inequality. Before the scalar subtraction at $t=1$
the vacuum block is bounded by $v_k$ and there is no cross term. Interpolate
as above, using $\|Z_k'\|\le[(1+s_k^2)(1+2s_k)+2s_k]v_k$.
This proves both estimates with slack. The form error at any site sums to
at most $2R+\sum_{k\ge2}(k+1)\|D_k\|\le\eta$ since every $D_k=Q_I D_k Q_I$.
It also proves the end coupling estimate $b$ used in the inverse.

For $k\ge2$, $W_{k+1}/W_k\le4x/3$. The single-bond straddling sources
$[S_I,F']$ and $[S_I,R_1]$ consequently cost at most
$(8x/3)(f+v_0)W_k s_k$ and $(16x/3)R W_k s_k$.
For $2\le j\le k$ use the ordinary norm bound and
\[
 \sum_{\ell=1}^j W_{k+\ell}/W_k
 \le x^j\big(j+j(j+1)/(2(k+1))\big)\le 3 W_j/2 .
\]
There are at most two placements per increment. For $j<k$ use $D_j$,
and for $j=k$ use the integrated $Z_k$ bound. Together these cost at
most $6W_k s_k D$ of type B. This includes all wrapped placements.

In total set
\[
 A_c=A_0+(8x/3)(f+v_0)S,\qquad
 B_c=B_0+(16x/3)RS+6SD,\qquad
 E=\exp(16xr/3+6S),\quad J=(2+8x/3)r+3S .
\]
The verifier requires $A+B<0.04$, $S<0.03$, $2V/3<g$, $b^2<gh$, and
\[
 EA_c<A,\quad E(B_c+JA_c)<B,\qquad
 \frac{\alpha A+B/g}{1-2V/(3g)}<S .
\]
Start at scale two. If the processed budgets hold up to $k-1$, sum all
norms already consumed **and** the entire pending mass including wraps.
This sum is bounded componentwise by the first two left sides. Indeed, each
source is inserted once. Augment the propagation by two frozen counters
to receive consumed masses. Moving mass into a counter preserves its sum,
and each triangular propagation bounds the running totals since all rates
are nonnegative. For a source inserted during a slice use at most its full
propagation time. This proves the first two budgets including the next
interval before choosing its rotation. The two inverse bounds now prove
the third including that rotation. This order avoids assuming convergence
of a future step. Starting with no earlier tail, the form and end coupling
bounds used at each stage follow inductively as well.

## Infinite chain

At the end the periodic error has norm at most
$L(A+B)/W_{L-1}=(A+B)x^{1-L}$ for $L\ge3$. In particular it tends to
zero. The coefficients of each fixed proper interval stabilize exactly.
A term reaching it has never left it, because support labels only grow.
All placements contained in that interval agree on a line and a cycle.
This remains true with interior conjugations resummed. Thus the same
bounds on the series of nonnegative weights hold on the line by taking
finite partial sums, including
$\sum (k+1)x^k(\|S_k\|+\|D_k\|)<\infty$.

Here are details replacing the decreasing-exponent argument for convergence
of the dressing. Fix $1<y<x$. For a local observable of bond length $m$
use the sum of operator norms weighted by $y^m$ over a chosen decomposition
into intervals, with wrap weight $y^{L-1}$. This sum is for one observable,
without a translation multiplicity. Resum interiors as above. At most
$2k$ non-interior placements can meet the interval, also when $k>m$
because then there are at most $m+k$ placements. The growth factor is at
most $\exp(4k s_k y^k)$ per slice in either direction. Their product
converges. The change in ordinary norm of the observable on that slice is
at most $2s_k\sup_{m\ge0}(m+k)y^{-m}$ times its input weighted sum, by
integrating the full commutator. This also covers wrapped inputs. Hence
tails of the forward products vanish uniformly. For inverse products use
the same bound on the initial reversed tail, followed by isometries.
For a fixed finite set of scales the extension series converges termwise
on local observables. At every fixed insertion count a large enough cycle
agrees with the line, and the exponential estimates dominate the remainder.
This proves convergence on the local algebra in both directions, and
norm density yields mutually inverse charge-preserving automorphisms.

The summable rotated interaction annihilates the product vacuum term by
term. On a finite excitation the form bound is obtained on any sufficiently
large cycle and then passed to the line by absolute summability.
For the generator identification in the thermodynamic theorem, the same
weighted estimate makes local approximations converge also in the graph
norm of the derivation. In detail, the commutator with a length-$m$ term
of the observable costs at most a constant times $m+1$ times its norm
by the summable interaction bound. Beyond length $M$ the weighted sum
therefore loses at most a factor $\sup_{m>M}(m+1)y^{-m}\to0$.
For bounded lengths the converging products give the same conclusion
by first truncating the scale and insertion count with a smaller exponential
weight. Indeed the ordinary-norm tail estimate above applies in that
smaller weight by including the factor $y'^{m+k}$ for each commutator,
$1<y'<y$, and $\sum(k+1)y'^k s_k<\infty$. This works also for the inverse
tail since the remaining slices are bounded in the smaller weight.
Equivalently one can use the finite-volume dynamics comparison in the
thermodynamic theorem with the new vanishing wrap bound. The neutral
ground vector is stable because the rotated product has gap at least
$\gamma$ and the wrap tends to zero. These estimates supply the exponential
summability and convergence hypotheses of the infinite-volume and
threshold arguments there.

Every one-hole excitation costs at least $\mu$ in the rotated
representation. For the two-hole trial replace one vacuum ring by the
certified isolated two-hole vector. The $F'$ terms have zero expectation
by ring charge, and the remaining form cost is at most $\eta$.
Pulling this vector back through the dressing gives the physical trial.
Consequently
\[
 m_1\ge\mu,\qquad m_2\le a_2^{\rm hi}+\eta,\qquad
 m_2-2m_1\le a_2^{\rm hi}+\eta-2\mu .
\]
The same upper bound applies to the limit superior of the periodic
energy differences. For an individual cycle of length $L\ge3$ add
$4(A+B)x^{1-L}$ to the last bound. No extension of the previous
all-length claim is needed for the infinite-chain conclusion.

## Reproduction and witness

Run `calistra-ship run --on zen5 calistra-hubbard-thermo-binding -- --end-charge`
in a built checkout. The mode reconstructs the one-ring data and all
1,072 two-ring blocks. No numerical eigenvalue from DMRG is an input.
The endpoint routine checks the decimal spelling, rational equality and
least enclosing binary64 ceiling. The trial iterates are proposals only.
Every accepted face, denominator, budget and sign is checked outward.
The extra odd penalty is confined to the unmarked blocks. The original
18-row mode retains its original penalties.

On 2026-12-12 the native CPU run on `zen5-1` exited zero. Here are the
witness and bounds as printed. The decimal witness entries are round-trip
representations of binary64 values. The test margin is internal to the
positive-definiteness algorithm. It has no interpretation as a physical eigenvalue bound.

```text
U/t=3/2  paper-4bond  x=1025/1024  gamma=0.08203125  odd=1.625  mu=0.439453125
a1_sym>=1.8190653021615464  g_s1>=0.09329019590403316  v0<=0.8031034046458686  a2<=0.8687335738403732
Endpoint 37/2000  binary64=0.018500000000000003
ro=0.0042243191720260486 re=0.0033620025775842164 r<=0.0053988826435504038 rot<=0.00031203297557980554 alpha<=0.43671818359001435 eta<=0.0084197169898577815
A=0.0063504212581273175<-0.00634999523993571 B=0.00068085427671111262<-0.00068085278611499322 S=0.0071271188336845944<-0.0071269409864181312
Control with uniform inverse gap rejected
2-ring QDI PASS  blocks=1072 states=65536 min_test_margin>=0.15163660123751568 direct_v0<=0.80310340464576846
Infinite chain PASS  m1>=0.439453125  m2<=0.877153290831  m2-2m1<=-0.001752959169
```

The negative control substitutes the uniform inverse bound $1/g$ for
$\alpha$ and reruns the same proposal iteration. Its rejection diagnoses
that iteration only. A failed budget test cannot rule out physical pairing.
The enlarged interval is still far below $0.1$. No conclusion at $1/2$
is drawn from this certificate.
