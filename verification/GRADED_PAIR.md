# Infinite-chain binding from the charge at a cut

For the four-bond chain at $U/t=3/2$ and every $|t_d|/t\le 73/1000=0.073$,
\[
 m_1/t\ge 0.436279296875,\qquad m_2/t\le 0.870678470743,\qquad
 (m_2-2m_1)/t\le -0.001880123007 .
\]
In particular, removing a second electron costs at least
$0.001880123007\,t$ less than removing the first. The upper bound on the
difference also holds for the limit superior
of the periodic energy differences. The comparison holds in the
physical ground-state representation after pulling back the local
rotations.

The proof controls the first three-ring vacuum column directly,
keeps charge information when two intervals share one ring and
counts lengths through 64 before summing the infinite tail. The
trial includes a two-ring response on each side of the marked
center. An independent calculation below excludes $|t_d|/t\ge3/32$
for this particular system of estimates. It leaves the physical
question at $1/10$ open.

## Model and notation

This is an extension of the [end-charge proof](END_CHARGE_BINDING.md)
and the [two-ring response proof](VACUUM_RESPONSE.md). We keep the
Hamiltonian, Kato flow, singlet symmetry space and convention for formal
wrapped intervals of the [thermodynamic theorem](../thermodynamic-limit-theorem.tex).
Take $t=1$, $U=3/2$ and four bonds. Here $u$ denotes the positive endpoint
and $t_d=\lambda u$, $|\lambda|\le1$. A length $k$ interval has $k+1$
rings. In the formulas for upper bounds we suppress factors of
$|\lambda|$ until the trial estimate.

Write $\phi$ for the isolated vacuum or its product on the indicated
interval, $P=|\phi\rangle\langle\phi|$, $Q=1-P$, $q_i=1-P_i$.
A mark means a twin-parity sector other than $11$. Let $p_i$ project onto
odd charge on an unmarked ring. The hopping $F=uV$ has norm at most
$v=8u$, vacuum column at most $v_0$, and norm at most $4u$ on a unit
product across a cut with fixed charge on one side, by the four-mode
density matrix calculation of the end-charge proof.

We keep the ordinary lifted bond test there with allowance $\bar\eta$.
The odd penalty on unmarked bonds is $o$. On a mixed bond the penalty
on the unmarked odd site is $\mu+\sigma$. Use the squared-hop test
of the response proof with its own reserve $\sigma_i$ and cost $c$.
All other ordinary penalties are unchanged. These tests apply on the
closed interval by sign reflection and convexity for the first test,
and quadratic scaling for the second.
The subscript on $\sigma_i$ stands for the internal reserve.
Both reserves are constant across sites.

## First rotation and the three-ring source

Use the definitions in the response proof. For clarity, $G_0$ is the
sum of the centered free ring energies and
\[
 X=(G_0+P)^{-1}F\phi,\quad Y=(G_0+P)^{-1}QFX,\quad
 g_o=2a_{1,\mathrm{sym}}^{\rm lo},\quad g_e=2g_{s1}^{\rm lo}.
\]
The code solves for both columns in the 346-dimensional block, including both residual
allowances. It also applies the signed hopping on the next bond to
compute an enclosure of
\[
 C=\|V_{12}(X_{01}\otimes\phi_2)\|.
\]
The third ring is an unmarked vacuum. Group the output by occupation
on ring zero, sum amplitudes with the same final occupation **before**
squaring, then add the squared norms. The error in $X$ contributes at
most eight times its norm error. In this formula $X$ already includes
one factor of $u$.

On the vacuum complement the square test implies $F'^2\le G_0/(2c)$,
where $F'=QFQ$. The off-diagonal inverse factors between the even
and odd ring-charge blocks of the free singlet problem therefore obey
\[
 f_e=(2c g_e)^{-1/2},\quad f_o=v/g_o,\quad
 \|G_{0,e}^{-1}F'_{eo}\|\le f_e,\qquad
 \|G_{0,o}^{-1}F'_{oe}\|\le f_o.
\]
For the first inequality take the adjoint and apply the square
estimate to $G_{0,e}^{-1}y$. All these bounds also hold with a
nonnegative shift of the free inverses. The test $D=1-f_ef_o>0$
makes the compression positive by Schur elimination, or by continuing
from zero coupling without a zero eigenvalue.

Normalize the two-ring ground vector as $\phi+w$, with eigenvalue
$\delta\le0$. First solve at zero shift as in the response proof.
The following bounds use the two inverse factors above.
\[
 r_e=\|Y\|/D,\quad r_o=\|X\|+f_o r_e,\quad
 r=(r_e^2+r_o^2)^{1/2},\quad d=v_0r .
\]
Thus $\|w\|\le r$, $|\delta|\le d$. For the actual even component use
\[
 e=r_e+\frac{f_e d\|X\|}{g_o D},\quad
 e_o=(v e+dr)/g_o,\quad s_0=vr/g_{s0}^{\rm lo}.
\]
Indeed eliminate the shifted odd block in the shifted even equation.
Replacing the inner shifted odd response by $X$ costs at most
$d\|X\|/g_o$ before the factor $f_e$. The outer shifted even inverse
is a contraction times the unshifted one, so the main term still
costs at most $\|Y\|$. The feedback is at most $f_ef_o\|w_e\|$.
This gives $\|w_e\|\le e$ and then $\|w_o+\lambda X\|\le e_o$.
Projecting onto a vacuum on the far ring leaves a single excited
neutral singlet on the other. Its norm is at most $s_0$ by the
shifted equation since the incoming $F\phi$ is odd.

The two-plane identity in the response proof gives the change $\Delta$
of the lower block. Write
\[
 R'=(1+r^2/4)d,\qquad R=R'+d.
\]
Before subtracting the scalar, the error from $F'$ at the final time
is $\Delta+\delta P$ of norm at most $R'$. After subtraction the error
is $R_1=\Delta-\delta Q$ of norm at most $R$. The first version saves
a scalar in every commutator. Moreover $R_1\ge0$. In fact, with
$a=w/\|w\|$, $b=\lambda F\phi$, the maximum eigenvalue of
$|a\rangle\langle b|+|b\rangle\langle a|$ is at most
$\|b\|+\delta/\|w\|$ in the real basis. In the rotation formula
$\tau\le\|w\|/2$ and the remaining rank-one term is nonnegative.
Thus the lower bound on $R_1$ is $(3|\delta|-|\lambda|^2d)/2$.
The trial $\phi-\lambda X$ gives
\[
 -\delta\ge\lambda^2\frac{g_o\|X\|^2}{1+\|X\|^2}.
\]
The verifier checks the required inequality using the **lower** norm
in the numerator. At zero coupling the assertion holds directly.

For the leading crossing use the interpolant
$F(t)=(1-t)F+tQ_{12}FQ_{12}$, $0\le t\le1$, on the neighboring bond.
It equals $(1-tP_{12})F(1-tP_{12})$. The left factor is contractive.
On the plane spanned by $\phi$ and $w/\|w\|$ on the first bond the
commutator with the Kato generator is off-diagonal, since the crossing
changes charge on that bond. Its norm is the norm of the block acting
from the plane. The generator interchanges the two plane vectors with
coefficient $\arctan\|w\|$. The right factor on the vacuum component
just contracts the exterior vector. Its correction on the $w$ component
costs at most $t v_0 e$ after the generator, since the odd part has no
shared-ring vacuum. Before this correction the two diagonal squared
norms are bounded by $(4ur)^2$. The cross term sees only the far-ring
vacuum projection of $w$, so the off-diagonal entry in this squared
norm estimate is bounded by $16u^2 r s_0$. This uses the same product
bound after projection, which preserves inside charge.

Let $L,L_o,L_e,L_v$ majorize the unextended primary, its odd and
even pieces separately, and its column on the vacuum. Both placements
and the time integral are included. With $x=1025/1024$ use
\[
\begin{aligned}
 L&=2x^2(4u\sqrt{r^2+r s_0}+v_0 e/2),&
 L_o&=8x^2ur,\\
 L_e&=2x^2(4u\sqrt{e^2+e s_0}+v_0 e/2),&
 L_v&=2x^2u\sqrt{(C+4e_o)^2+16 e^2}.
\end{aligned}
\]
The harmless $x^2$ rounds up the conversion from the weighted seed.
For the separate pieces split the generator into its vacuum-to-odd
and vacuum-to-even parts with their adjoints. The former has zero
far-vacuum overlap. On the input vacuum only the hop after the
generator contributes. The odd and even outputs are orthogonal by
far-ring parity. On the even component the right interpolation factor
just contracts the shared-ring component since the exterior is vacuum.
On the odd component use the direct column and $4u e_o$.

For the interpolation error put
\[
 X_d=(1+r^2)(v_0+r(v+d))+2rv,\qquad
 H=2x^2(R'+rX_d/3).
\]
The error at time $t$ is bounded by $tR'+t(1-t)rX_d$ by the
second derivative estimate of the end-charge proof. It vanishes on
any marked bond because the rotation is then the identity and the
vacuum projection vanishes. The commutator with the odd part of the
generator preserves a designation on the opposite end. Its cost is
at most $Hr$, and the even part costs at most $He$.

## What is kept at a cut

Use the same A and B decomposition as in the response proof. An A
term flips the parity of the total charge at one specified end. It
vanishes if there is a mark anywhere else on its support. B terms
carry no restriction. The sums of norms per translate at consumption
are $a_k,b_k$. We also keep separate bounds on columns and on the
absolute vacuum expectation. Cancellation between translates is
never needed.

There is a useful intermediate case. Suppose a generator hits the
designated end of an A interaction and shares only that one ring.
The product of the charge parities on all the **other** rings of the
interaction anticommutes with the interaction, since its total charge
is conserved. The generator commutes with this product. The resulting
commutator therefore creates odd total charge on each side of that cut
from the vacuum. We still put its operator norm in B. We can charge
its vacuum column to an inverse on that cut. Its vacuum diagonal is
zero. This also works for the even piece of the initial source when
its other piece has already been given a new end designation.

On the neutral singlet complement of an unmarked interval, let $G$
be the sum already processed. For a cut, write $G_e,G_o$ for its
compressions according to even or odd total charge to the left of
the cut. The ordinary bond test and the form budget below give
$G_e\ge g=2\gamma$. In the odd block there is at least one odd ring
on either side. Use $h_c=2(o-\sigma_i)$ for its gap. At an end we
can use
\[
 h_a=a_{1,\mathrm{sym}}^{\rm lo}-\bar\eta+o-\sigma_i .
\]
In fact the compressed hopping on the end bond vanishes. Keep the
full free energy at that end and use the ordinary test on the rest,
including the exposed half weight at the new end. All A terms
designated at the original end vanish in this compression, so no
odd reserve is spent there. The other side still has an odd ring.

For either cut the one crossing bond has no diagonal in the even
block. Using the square test on that bond and paying the same
allowance and internal reserve as on the other bonds gives
$G_e\ge cF'^{\,2}$ there. The square estimate is applied on the
bond complement, then extended by zero on its vacuum, exactly as
in the response proof. If the other crossing terms have total norm
at most $d_*$, the Schur estimate for a column in the odd block is
\[
 z=c^{-1/2}+d_*/\sqrt g,\qquad
 \alpha(h,d_*)=\frac{\sqrt{1+z^2/g}}{h-z^2}.
\]
The verifier checks positive denominators. Use $h_a$ at the end
and $h_c$ at general cuts. A processed length $j$ has at most one
placement at the end, and at most $j$ placements across a cut.
Thus the inputs to the two estimates are respectively
$R+\sum_{2\le j<k}(a_j+l_j)$ and
$R+\sum_{2\le j<k}W_j(a_j+l_j)$, where
$W_j=(j+1)x^j$ and $l_j$ is defined below.

### Consumption and propagation through the finite prefix

All the following operations are on upper bounds. The support
lengths are kept separately up to $K=64$ bonds. A mass at length $m$
has its A and B norms, A vacuum column, unrestricted B column,
odd-cut B column and absolute diagonal. Insertion of a norm adds
the same column bound unless specified otherwise. The A and odd-cut
columns have zero diagonal. An unrestricted column costs its full
norm on the diagonal unless known to have zero diagonal.

At scale $k\ge2$, include the untouched primary in $a_k$ and its
column in $u_k$. Let $u_k,w_k,y_k$ be the three column sums in
the order A, unrestricted B, odd-cut B, and $d_k$ the diagonal.
With $v_k=a_k+b_k$, use
\[
 s_k=\frac{\alpha_a u_k+w_k/g+\alpha_c y_k}
 {1-(d_k+65v_k/64)/g},
 \qquad l_k=b_k+d_k+3s_kv_k .
\]
Here $s_k$ bounds both the norm of the eigenvector correction for
vacuum coefficient one and the generator norm. Require $2v_k<g$
and $s_k<0.01$. For the proof turn on the new interaction continuously.
The ground eigenvalue remains simple with nonzero vacuum overlap.
While the correction has norm at most $1/64$, the vacuum equation
bounds the absolute eigenvalue by $d_k+v_k/64$. Applying the inverse
to the complementary equation gives the displayed bound, strictly
below $1/64$, so continuation closes. The rotation identity and
interpolation estimate in the response proof now use $d_k$ in the
scalar term. Both the processed interaction and the interpolation
have their principal A part (compressed, or interpolated with its
compression) plus a remainder of norm at most $l_k$. The entire
processed interaction annihilates the vacuum. Its compressed principal
terms do so individually, hence the remainder does too.

Here are the updates implemented by `certifyGradedFlow`. Counts include
both orientations.

* Start at scale one with $L$ and $L_v$ set aside intact at length
  two. At length two add the errors $Hr,He$ to A and B. At each of
  lengths two and three add $r(L+L_o)$ in A and $r L_e$ in B.
  At length three the latter has a cut. Indeed, for the first
  insertion a generator avoiding the end preserves it. When it
  hits the end, the odd piece flips the untouched opposite end and
  any mark at the original end kills the generator. The even piece
  may lose the designation. Each side has one interior and one
  extending position. The commutator factor two cancels against
  the upper bound $1/2$ on the mean time remaining for an affine
  nondecreasing source bound. Propagate all these added terms by
  the rule below, leaving the untouched primary out.
* At $k\ge2$ set aside the new primary at $k+1$ with norm
  $p=2s_k f$, $f=\sqrt{(4u)^2+(4u+v_0)^2}$, and column
  $8us_k+s_kp$. The vacuum plane vector sees a product across
  the end bond even with the right vacuum projection. The other
  plane vector costs at most $4u+v_0$. Cauchy--Schwarz on these two
  inputs gives $f$. For the column the exterior is vacuum so the
  projection leaves a product for either input. Resum the one
  interior avoiding the end. The input vacuum moves by at most
  $s_k$, giving the $s_kp$ term. First loss by the other interior
  contributes $s_kp$ to B at $k+1$. Each extension by
  $\ell=1,\ldots,k$ contributes $s_kp$ to each class at
  $k+1+\ell$, using the same remaining-time estimate. For
  $\ell=k$ the B column has a cut.
* At $k+1$ add $4s_kR'$ to B for the two commutators with $R_1$.
  Its vacuum diagonal vanishes and its column costs only
  $2s_k R_v$ with $R_v=R'+v_0s_0/2$. Indeed $R_1$ annihilates
  the vacuum. In the other order the exterior is still in its
  vacuum, orthogonal to the exterior part of $b$ in the rank-two
  formula for $\Delta$. The remaining cross term is bounded by
  $v_0s_0/2$, the scalar and rank-one terms together by $R'$.
* At each length $k+\ell$, $1\le\ell\le j$, $2\le j\le k$,
  add $2s_k U_j$ to A and $2s_k V_j+4s_kl_j$ to B. Use
  $U_j=V_j=a_j$ for $j>2$. At $j=2$ take
  $U_2=a_2^{\rm src}+L_o$ and $V_2=a_2^{\rm rest}+L_e$,
  where the first mass is the entire A norm at length two and
  the second omits $L$. These are the two placements that avoid
  and hit the designated end, with the same opposite-end recovery
  as at scale one. The $V_j$ contribution at $\ell=j$ has a cut.
  For $j<k$ all these initial columns cost half the corresponding
  norms and have zero diagonal, since the processed interaction
  annihilates the vacuum in one commutator order. At $j=k$ keep
  the full interpolation bound.
* Propagate the pending masses at scale $k$ in order of increasing
  $m>k$, with angle bound $s=s_k$ or $r$ for the first slice.
  Resum interiors as unitaries, excluding the one interior that
  meets an A designation. Add $2s a_m$ to B at the same length
  for this interior. Use the resulting B total for subsequent
  extensions. Charge input drift $(m-k)s a_m$ to the A column.
  Charge $2(m-k+1)s b_m$ to the free B column and diagonal,
  which also covers change of the output of an odd-cut column.
  For each extension by $1,\ldots,k$ add $2s a_m$ to A and
  $2s a_m+4s b_m$ to B. The first B summand has a cut for
  increment $k$. The other B summand is unrestricted.

The last rule bounds the Duhamel integrals by their full time
interval after the first insertion. Its same-length transfer is
one way. All further insertions it counts strictly increase length,
so forward substitution majorizes the whole ordered series. When
a length exceeds $K$, send both norms with their weights to two
tail counters and drop column discounts. In every prefix slice,
including the slice of entry, multiply the counters by
$e^{6W_k s}$ with the triangular transfer $3W_ks$ from A to B
inside that factor. These are the extension and loss bounds in the
end-charge proof. The final untouched primary at $K+1$ enters
after the last slice. Denote the resulting counters by $A_0,B_0$.

### An infinite tail after the prefix

In this subsection $a,b,s$ bound the three sums with weights $W_k$
for A, B and angles at $k>K$. Put $n=K+2$,
\[
 l=2b+3s(a+b)/n,\quad E=\exp(6s),\quad J=3s,
 \quad H_1=x(1+1/n),\quad
 H_j=\sum_{\ell=1}^j x^\ell(1+\ell/n).
\]
Use
\[
 U=2\sum_{j=2}^K H_j U_j,\quad
 V=2\sum_{j=2}^K H_j(V_j+2l_j),\quad
 P=2H_1 f s,\quad P_v=8H_1 u s,\quad
 Z=4H_1R',\quad Z_v=2H_1 R_v .
\]
The $H_j$ bound the placement sums $W_{k+\ell}/W_k$ at every
remaining scale. For $j>K$ use the bound three per direction from
the response proof, and drop cut discounts. The source and operator
tests are
\[
\begin{aligned}
 A_s&=A_0+s(U+3a),&
 B_s&=B_0+s(Z+V+3a+6l),\\
 a'&=E(A_s+P)<a,& b'&=E[B_s+J(A_s+P)]<b.
\end{aligned}
\]
For the column bounds put $M=JE(A_s+P)$ and use
\[
\begin{aligned}
 A_v&=P_v+A_0+s[(1/2+s)U+3a]+M+sP,\\
 B_v&=B_0+s[Z_v+sZ+(1/2+s)V+3a+6l]+M+2JE B_s .
\end{aligned}
\]
In the absence of insertions the prefix sources have at most half
their operator cost on the vacuum, with the indicated exceptions
for $P$ and $Z$. A source born at length $k+\ell$ with $\ell\le K$
has at most $K+1$ interiors at each remaining scale before consumption.
Their accumulated input drift is bounded by $s$ since
$W_k\ge K+2$ on the tail. This explains every extra factor $s$
on a discounted column. All other unextended columns cost at most
their norm. The sum after at least one A-preserving extension costs
at most $M$ since its rate is at most three times the weighted angle.
Transfer from A into B also costs at most $M$ by the triangular
exponential, and the B-to-B extensions cost at most $2JE B_s$ by
$E-1\le 6sE$.

Use the end inverse with the prefix end cost increased by $(a+l)/n$.
Require $s<0.1$, $2(a+b)<ng$ and
\[
 s'=\frac{\alpha_a A_v+B_v/g}{1-2(a+b)/(ng)}<s .
\]
The per-length bound $s/n<0.01$ suffices for the interpolation
estimates. The code uses proposals only to locate a strict upper
witness. Each accepted inequality is checked with outward intervals.

For the induction the consumed masses and pending sources are
counted together. A term entering a consumed counter ceases to
propagate. At scale $k$ the source estimates for all terms up to
consumption there need only the previous rotations. The operator
and column estimates therefore apply before choosing the new
angle. Then the angle inequality includes this rotation. The
argument starts with the explicit first slice. All positive
bounds on earlier form errors used to construct the inverses
follow from the same final budgets by restriction to earlier
terms. Wrapped terms stop at their first wrap and are never
consumed. The placement injection in the thermodynamic theorem
can charge them any of the unused formal positions, keeping
their norm without needing a physical cut after wrapping.

## Paying the form cost

Write
\[
 A=\sum_{j=2}^K W_j a_j+a,\quad B=\sum_{j=2}^K W_j b_j+b,\quad
 O=\sum_{j=2}^K W_j l_j+l,\qquad
 D=\sum_{j=2}^K\sqrt{j+1}\,a_j+a/\sqrt n .
\]
For the lower form estimate keep the negative part of the
rotation error separately. At length $j$ let $\delta_j$ denote the
new eigenvalue in the normalization where the preceding vacuum has
energy zero. The vacuum trial gives $\delta_j\le d_j$. Subtract the
actual vacuum diagonal from the local problem to apply the rotation
identity. Its shifted eigenvalue is nonpositive. As in the first
rotation, the cross term in the lower block has negative part bounded
by $\tau\|Q V_j^{\rm in}\phi\|\le s_jv_j/2$, where $V_j^{\rm in}$
is the incoming interaction. The rank-one term is nonnegative.
Consequently we may pay
\[
 l_j^-=b_j+d_j+s_jv_j/2,\qquad
 O^-=\sum_{j=2}^K W_j l_j^-+l
\]
on the lower side. We still use $l_j$ and $O$ in the absolute
bounds, including the crossing cost in each inverse.

For an A term $T$ compressed on its interval, the off-diagonal
split in the response proof gives, for any $\epsilon>0$,
\[
 \pm T\le \|T\|\left(\epsilon Q_I+\epsilon^{-1}P_*\right).
\]
Use the odd end projector if that end is unmarked and the projector
onto odd total charge of the remaining sites otherwise. No other
mark is possible on an active term. This gives $P_*\le\sum_{i\in I}p_i$.
On the full chain choose $\epsilon=A/\sigma$, rounded up. The
reserve cost at a site is at most $A/\epsilon$, and the ordinary
cost at most $\epsilon A$.

On an entirely unmarked interval only a term designated at the site
can use its odd projector. At each length the sum there is at most
$a_j$, since there is one position per orientation, already counted
in $a_j$. Put $\epsilon_j=(D/\sigma_i)/\sqrt{j+1}$ with the numerator
rounded up. The reserve cost is at most $\sigma_i$ and the ordinary
cost is at most $D$ times that rounded numerator. Indeed
$\sum\sqrt{j+1}\,a_j\le D$ including the tail. Both estimates use
$Q_I\le\sum_{i\in I}q_i$. The code adds $O^-$ to the larger ordinary
cost and requires the result to be at most $\bar\eta$. Rounding is
outward on both estimates. One also needs $o-\sigma\ge\mu>\gamma$
and $0<\sigma_i\le\sigma$. The exact positivity of $R_1$ is used
only on the lower-bound side.

Consequently the rotated one-hole sector has lower bound $\mu$,
and the neutral gap on the complement is at least $\gamma$.
The prefix is finite and the tail estimates give exponential
summability. The uniform periodic wrap error is at most
$(A+B)x^{1-L}$ on a cycle with $L$ rings. The termwise stabilization,
convergence in both directions of the dressing and graph-norm
passage to the infinite chain in the end-charge proof apply without
a change. In particular these are estimates on the interacting
thresholds. Only the limit superior of periodic differences is
needed here.

## A two-ring trial on each side of a marked center

Take the normalized isolated two-hole trial on the center in sector
$00$, all other rings in their vacuum. Call the vector $p$. In the
two-ring $00|11$ block with $N_\uparrow=N_\downarrow=3$, take the
odd-odd part of $(G_0-a_2^{\rm hi})z=Vp$ as a proposal equation.
Only a Rayleigh test of the resulting real vector $z$ is needed.
The intervals give
\[
 N\ge\|z\|^2,\qquad C_2\le
  2\langle z,Vp\rangle-\langle z,(G_0-a_2^{\rm hi})z\rangle .
\]
The sign-reversed expression is required to have a strictly negative
upper bound. The center always retains its mark under the hopping.
Reflect $z$ to get the other arm, with the reflection acting on the
fermionic Hilbert space. Use
$p-\lambda u(z_L+z_R)$ in the rotated representation. Its three terms
are mutually orthogonal by ring parities. The free energy and the two
incident hops give, after normalization, at most
\[
 a_2^{\rm hi}-\lambda^2\,\frac{2u^2 C_2}{1+2u^2 N}.
\]
The only off-diagonal hopping elements are from the center trial to
its respective arms. In particular one nearest-neighbor hop cannot
change both outer ring parities. The marked bonds have no first
rotation, so add at most $2d$ for their scalar shifts. The next
unmarked bond on either side costs at most $R$ on its respective arm
and annihilates the other inputs. All more distant terms of length one
annihilate all three inputs.

An A term has zero expectation on each of the three individual
vectors. On the line, a cross term between arms would require both
outer rings in the support and hence an interior mark. A center-to-arm element
requires the mark to be at the designated end and the support to
extend towards that arm. This gives at most one placement per length
on that side. The odd piece of the length-two primary flips the
far ring, which is in its vacuum on both sides of this matrix
element. We may therefore use
\[
 M=a_2^{\rm rest}+L_e+\sum_{3\le j\le K}a_j+a/n .
\]
For B the sum over **all**
placements is bounded by $B$.

There is a separate saving on the diagonal. In a sector with exactly
one mark, any unprocessed interaction on an interval containing the
mark flips charge parity there. In fact every generator touching the
mark is zero. The incident hops flip its charge parity. An interval
not meeting the mark can never acquire it by a nonzero commutator
with a generator. A processed interval meeting the mark equals its
input minus a scalar there, and the scalar commutes with every
generator. Interpolation before subtraction leaves that input
unchanged. This proves the assertion inductively in the exact flow.
Thus only the subtracted scalars from those intervals survive on the
diagonal. Their combined absolute bound is
\[
 C_\delta=\sum_{j=2}^K W_j(d_j+s_jv_j)+b+s(a+b)/n .
\]
The non-scalar part also has zero matrix element between the two
arms, which have the same center parity. Terms missing the mark
cannot connect the different center parities. Such terms cannot
connect the arms either since a proper interval on the line meeting
both outer sites includes the center. Their diagonal costs on the
arms are at most $O$ per arm by the one excited outer site, since
the A part is off-diagonal. Consequently the uniform estimate is
\[
 m_2\le a_2^{\rm hi}+\max\left\{0,\
  2d+2u^2N(R+O)+4u\sqrt N (M+B)+C_\delta-
  \frac{2u^2 C_2}{1+2u^2N}
 \right\}.
\]
To check uniformity, $r$ carries at least one factor $|\lambda|$,
the even component carries two, and $d,R$ carry two. Every norm
and column born at length two or later carries at least two. This
follows successively from the positive recurrences with denominators
bounded at the endpoint. The same tail witness scaled by $\lambda^2$
works by the same inequalities. Thus each positive error displayed
inside the maximum costs at most its stated coefficient times
$\lambda^2$, and the gain has at least its stated magnitude times
$\lambda^2$. The maximum covers zero coupling as well.

For the periodic trial with $L\ge5$, each arm has a different parity
on both $1$ and $L-1$. A proper arc avoiding the mark $0$ can connect
them only if it contains both sites, so it must be $\{1,\ldots,L-1\}$.
Its bond length is $L-2$. The total norm on this one arc is at most
$(A+O)/W_{L-2}=(A+O)/((L-1)x^{L-2})$. This bounds its extra cross
term after normalization since $2ab\le a^2+b^2$ for the two arm norms.
This error and the first-wrap bound $(A+B)x^{1-L}$ vanish separately.

## Why adjusting these estimates cannot reach one tenth

This is a necessary condition for the **specified majorants**, including
their first eight lengths, the ordinary and square tests and the
stated uniform trial comparison. It places no upper bound on the
physical binding radius. The isolated-ring bounds used by the recurrence are fixed throughout.
The negative witnesses use the outward
Rayleigh quotient of an explicit proposed vector. A failed
factorization alone is insufficient.

Take $u_*=3/32$. Suppose the test succeeds at some $u\ge u_*$.
Tensoring a one-ring trial with a vacuum neighbor kills the mean
hopping. The single-ring negative directions in the table therefore
give
\[
 \gamma<0.09375,\qquad o<1.8203125,\qquad
 \mu+\bar\eta<0.44921875 .
\]
The allowance occurs **once** in the last inequality, since the
neighbor is a vacuum. The table gives safe upper bounds on the
shifted Rayleigh quotients in units of $t$.

| $(N_\uparrow,N_\downarrow)$ | twin bits | subtracted gap | Rayleigh upper bound |
|---|---|---|---|
| $(1,3)$ | 11 | $0.09375$ | $-0.00045980$ |
| $(1,2)$ | 11 | $1.8203125$ | $-0.00124719$ |
| $(1,2)$ | 01 | $0.44921875$ | $-0.00008086$ |

Since the trial formula always uses at least
$a_2^{\rm hi}>0.8671875$, strict comparison needs
$\mu>0.43359375$. Hence $\bar\eta<1/64$.
There is also a cap on the square cost. In the unmarked $(3,5)$
two-ring block, drop both the internal reserve and the allowance.
There is no vacuum lift there. For $u_0=0.0999755859375$ the matrix
$G_0/2-4u_0^2 V^2$ has a certified Rayleigh quotient below
$-0.01070357$. Therefore the necessary square inequality implies
$c u^2<4u_0^2$. In particular $c<4.625$ since
$4.625(3/32)^2>4u_0^2$.

Now run the same prefix sums with **lower** inputs. Set the radius
to $u_*$, the allowance and the internal reserve $\sigma_i$ to zero, and $\gamma,o,c$ to their upper caps.
Scale the lower enclosures of $X,Y,C$ at $u_0$ by
$u_*/u_0,(u_*/u_0)^2,u_*/u_0$ respectively. Keep the same certified
isolated-ring constants. The scalar recurrences up to a fixed length
are monotone on the admissible domain. Every accumulated mass is a
sum or product of nonnegative bounds. Decreasing the coupling and
these column inputs, increasing free budgets for the gap and square,
or decreasing a crossing cost can only decrease the inverse
estimates and increase the positive denominator margins. The
prefix transfers into the tail have no feedback to the prefix.
In particular the lower calculation does not need an infinite-tail
assumption. The code reads the **lower** endpoint of the resulting
interval for $\sum_{j=2}^k W_j l_j^-$. At length eight this already
exceeds $0.01632353$. It must fit under $\bar\eta<0.015625$,
a contradiction. The same argument permits arbitrary nonnegative
choices of the two reserves and any Cauchy split, since it drops
the A form cost entirely.

The two conclusions leave a gap between the positive certificate
and the no-go region for this method. The obstruction concerns the
use of the specific positive norm sums for loss of end charge.
It does not exclude a new estimate exploiting cancellations or
different local comparisons.

## Replay and checks

Use the native `calistra-hubbard-thermo-binding` target, built from
`tools/quantum/hubbard_thermo_binding_proof.cpp`. The `--graded-pair`
mode fixes a single rational endpoint and checks its decimal spelling,
the least enclosing binary64 value and the inequalities above.
All 1,072 ordinary two-ring blocks and all 61 unmarked squared-hop
blocks must pass in outward 212-bit QDI. The proposal solves are
not used as certificates. Test margins reported by the positive
definiteness routine are internal checks. The physical margin comes
from the final energy subtraction.

Use `--reserve-audit` for the lower-input obstruction and the ordinary
bond diagnostics. With $\gamma=0.046875$, $\mu=0.4345703125$ and
$\bar\eta=0.00390625$, both $\sigma=0.5$ and $\sigma=1$ pass every
ordinary block at the binary64 ceiling of $0.10$ when $o=1.25$.
At $u_0$ defined above, $o=1.46875$ and $\sigma=1$ produce 12
certified negative Rayleigh quotients. The most negative witness
is in $(1,6)$ with both rings unmarked and is below $-0.00141538$.
The comparison isolates the change in $o$. This mode checks
local inequalities only at those parameter sets. The obstruction
uses a separate relaxed test with all nonnegative penalties removed
from the square.

Use `--binding-regression` for a single run of both modes, the
older `--vacuum-response` and `--end-charge` modes and the original
tables with their controls. The new trial requires a positive
Rayleigh gain and a negative gain when its sign is reversed.
The old split with $\sigma=1/16$ would also fail on the accepted
operator budget since $4A>1/16$.

The field `debit` reports $O^-$ while `off` reports $O$.
The earlier fixed-reserve proof lost feasibility before $0.055$.
Here the mixed-bond reserve admits the endpoint, and the first
rotated remainder can be retained with its sign. The three
strict tail comparisons are independent of the slack in the form
budget.

The 2026-12-12 regression on `CPU-D` exited zero. It reproduced
both earlier margins, all 18 original rows and the four rectangles.
All 11 original adversarial checks passed. Selected output follows.
The displayed diagnostics identify the run. The QDI comparisons
precede decimal formatting.

```text
LOCAL endpoint=73/1000 u=0.073000000000000009 cost=5.625 sigma=0.875 internal=0.1875 mu=0.436279296875 gamma=0.068359375 odd=1.5234375 allowance=0.009033203125 blocks=1072 states=65536 squares=61
TANGENT X=0.01159543310810913 Y=0.002858814264056671 three_ring=0.02513937485356486 pair_norm2=0.01964769453099762 gain=0.09225518060179692
BUDGET A=0.06720307662680429 B=0.002947022619024897 S=0.034099732738329648 tailA=3.988776684555259e-05 tailB=4.741439434043282e-06 tailS=3.536775349965602e-05
FLOW nextA=3.9887326731711198e-05 nextB=4.7412313887218317e-06 nextS=3.5365994875294205e-05
FLOW alpha=0.55150131607 eps=0.076803516144919204 form=0.0089981853318830476 debit=0.0038367527511880403 off=0.0040874271090964743
LOCAL min_test_margin>=0.035700690494531721 square_margin>=0.62378637932218506 direct_v0<=0.80310340464576846
CTRL original split rejected 4A=0.26881230650721716 reserve=0.0625 reversed_gain_hi=-0.2767655418053907
TRIAL gain>=0.0009830498591720546 mix<=0.0005176231233002378 shift<=0.001469602753509403 scalar<=0.0009398649559134738 excess<=0.001944896901749303 m2<=0.8706784707421226 delta<=-0.001880123007877432
PROOF PASS  m1>=0.436279296875 m2<=0.870678470743 m2-2m1<=-0.001880123007
CTRL ring Rayleigh caps gamma=-0.000459804094964 odd=-0.00124719783745 marked=-8.08647503215e-05
CTRL relaxed c=4 nu=3 nd=5 Rayleigh<=-0.01070357813467487
CTRL unavoidable prefix k=8 debit>=0.01632353761305069
```
