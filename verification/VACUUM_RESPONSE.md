# A two-ring response bound for the infinite chain

For the four-bond model at $U/t=3/2$ and $|t_d|/t\le3/80=0.0375$,
\[
  m_1/t\ge0.4375,\qquad m_2/t\le0.870695998112,\qquad
  (m_2-2m_1)/t\le-0.004304001888 .
\]
This supplement strengthens the [end-charge induction](END_CHARGE_BINDING.md).
We use the same four-bond Hamiltonian, with $t=1$, $U=3/2$, and positive
hopping radius $u$. An input $t_d$ may have either sign. All estimates
below hold on the whole closed interval. The symbols $A,B,S,W_j,x,E,J$
and the two kinds of source are as defined in that induction.

## Two columns determine the first rotation bound

On two rings let $G_0=\widetilde K_0+\widetilde K_1$, let $P$ project
onto the product vacuum $\phi$, put $Q=1-P$ and write $F=u V$ for
the positive endpoint hopping. Define
\[
 X=(G_0+P)^{-1}F\phi,\qquad
 Y=(G_0+P)^{-1}QFX .
\]
The calculation is in the unmarked $N_\uparrow=N_\downarrow=4$
block of dimension 346. By charge transfer $X$ is odd on each ring,
and $Y$ is even and orthogonal to the vacuum. Both are singlets.
The QD Cholesky solves supply proposals only. For a proposed column,
an interval residual with maximum component $e$ has Euclidean norm at
most $19e$. The isolated-ring tests give a free gap exceeding $1/16$
on the vacuum complement (including non-singlets), and the lift costs
one on the vacuum. The resulting error allowances are
$16\cdot19e_X$ and $16(19e_Y+8u\,\mathrm{err}_X)$, respectively.
The verifier includes these allowances in the column norms.

In the singlet symmetry space write $g_o=2a_{1,\rm sym}^{\rm lo}$,
$g_e=2g_{s1}^{\rm lo}$ as justified by the original ring tests, and
$v=8u$. On $Q$, $G_0+\lambda QFQ$ is strictly positive for
$|\lambda|\le1$ by the odd/even split and $v^2<g_o g_e$.
The full two-ring eigenvalue $\delta$ at the bottom in this symmetry
space is nonpositive by the vacuum trial, simple by the positive
compression, and the eigenvector has a nonzero vacuum component.
Its correction $w$ for vacuum coefficient one has norm no greater than
that of $z=-(G_0+\lambda QFQ)^{-1}\lambda F\phi$ on $Q$, since
subtracting $\delta$ from this positive compression only decreases
its inverse on each eigenspace.

The odd component satisfies
$\|z_o+\lambda X\|\le v\|z_e\|/g_o$. Substitution into the even equation
gives $\|z_e-\lambda^2Y\|\le v^2\|z_e\|/(g_o g_e)$. Thus one can use
\[
 r_e=\frac{\|Y\|}{1-v^2/(g_o g_e)},\qquad
 r_o=\|X\|+(v/g_o)r_e,\qquad r=(r_o^2+r_e^2)^{1/2},\qquad d=v_0r .
\]
Here $r_o,r_e$ bound the two components of $z$. Only the combined
bound $r$ is used on $w$. In particular $|\delta|\le d$.

For $w\ne0$ put $a=w/\|w\|$, $p=|a\rangle\langle a|$,
$\tau=\tan(\arctan(\|w\|)/2)$ and $b=\lambda F\phi$.
The lower diagonal block $C_1=Q(G_0+\lambda F)Q$ satisfies
$C_1 a=\delta a-b/\|w\|$ and $\langle a,b\rangle=\delta/\|w\|$.
Multiplication by the two-plane rotation on both sides gives the
exact change of this block
\[
 -\tau(|a\rangle\langle b|+|b\rangle\langle a|)-\delta\tau^2 p .
\]
Indeed, writing $c=\cos\theta$, $s=\sin\theta$ and
$\theta=\arctan\|w\|$, the coefficient of each cross term is
$(1-c)/\|w\|-s=-\tau$ and the remaining coefficient is
$-\delta(s-(1-c)/\|w\|)^2$. Allowing for the scalar subtraction gives
$R=(2+r^2/4)d$ since $\tau\le r/2$. The zero correction case follows
directly. In the first-source interpolation retain the previous derivative
bound with the new $d,r,R$. To distinguish it from the column $X$,
write that derivative bound as
$X_{\rm der}=(1+r^2)[v_0+r(v+d)]+2rv$.
In particular $B_0=2W_2r(R+d+r X_{\rm der}/3)$.

## Paying for the odd charge and the crossing hop

Call a ring unmarked if both dark occupations are odd and let $p_i$
denote the projection onto **unmarked and odd total ring charge**.
Use a fixed reserve $\sigma=1/16$. In the original two-ring test take
the penalty $o$ for each odd ring of an entirely unmarked bond. On a
mixed bond increase the penalty on $p_i$ from $\mu$ to $\mu+\sigma$.
Use the same test as before elsewhere. Write $\bar\eta$ for the tested
allowance. Averaging both signs and taking a vacuum neighbor gives
the endpoint half-weight, also for an unmarked endpoint of an entirely
unmarked interval. After using the reserve, the odd penalty left in
such an interval is $o-\sigma\ge\mu$.

Every A term vanishes in every twin-parity sector with a mark anywhere
in its support except possibly at its designated end. Indeed a generator
is supported between two entirely unmarked vectors on its whole
interval. A primary commutator of this generator with a one-bond hop
therefore has this property. Interior conjugations avoiding the end
preserve it. An extension on the opposite side can contribute only if
the added sites are unmarked. When an A term of a shorter interaction
retains its end in a commutator, the generator imposes exactly the same
condition on the added sites. Compression by $Q_I$ preserves the property.
All contributions that might lose the property are counted in B.

Let $T$ be an A term compressed by $Q_I$ on its full support.
In a sector where it can be nonzero, if the designated end is unmarked
take $P_*$ to be its odd-charge projector. If the end is marked, instead
take the projector onto odd **total** charge on the remaining sites.
Charge conservation and odd end parity make $T$ off-diagonal in either
split. In both cases $P_*\le\sum_{i\in I}p_i$. Cauchy--Schwarz gives
\[
 \pm T\ \le\ \|T\|
 \left(\tfrac14 Q_I+4\sum_{i\in I}p_i\right).
\]
Here one applies $2ab\le a^2/4+4b^2$ to the two components of
$Q_I\psi$. With the end-charge notation
$D=(1+S)(A+B)+B$ (justified below), $\eta=2R+D$, the sufficient budgets become
\[
 4A\le\sigma,\qquad \eta-3A/4\le\bar\eta .
\]
Indeed the A part enters the scalar norm allowance with coefficient
$1/4$, and the other costs are unchanged. These replacements concern
the upper budgets themselves, even when the actual A mass is smaller.
On the definite-ring-number trial every such $T$ has zero expectation,
so its entire A budget drops out and the trial costs at most
$a_2^{\rm hi}+\eta-A$.

### A second, independent test in the unmarked blocks

In every unmarked two-ring block also certify strict positivity of
\[
 \tfrac12 G_0-\bar\eta\,1-\tfrac{\sigma}{2}(p_0+p_1)
             +P-c F^2 .
\]
The matrix of $F^2=FF^\dagger$ is assembled from the signed columns
of the actual hopping at $u$. On $Q$ the lift vanishes and
$\|QFQ\psi\|\le\|FQ\psi\|$. Both $p_i$ kill the vacuum and
$2\cdot1\ge q_0+q_1$. Therefore as a full form for either sign and
every intermediate hopping,
\[
 \tfrac12G_0\ \ge\
 \tfrac{\bar\eta}{2}(q_0+q_1)+\tfrac{\sigma}{2}(p_0+p_1)
          +c(Q\lambda FQ)^2 .
\]
No rank-one correction of the off-vacuum square is required, since the
test was first restricted to vectors in $Q$.

In the singlet neutral inverse problem on an unmarked interval, split
the end parity into odd and even. Write $G_e$ for the even compression
of the internal Hamiltonian, $G_o$ for the odd compression and $T$
for the even-to-odd block. The ordinary test gives
$G_e\ge g=2\gamma,\ G_o\ge h=2(o-\sigma)$. In the even compression the
hopping $F'=Q\lambda FQ$ on the end bond has zero diagonal. Substitute
the second bound on this bond alone and retain the ordinary bounds
on the others. The reserves and allowances still cover the preceding
remainders. Dropping unused nonnegative penalties gives
$G_e\ge c(F')^\dagger F'$ on this input space.
The other end-crossing contributions have total norm at most $R+D/3$
by the original end count. Hence
\[
 \|T G_e^{-1/2}\|\le z_c=c^{-1/2}+(R+D/3)/\sqrt g,\qquad
 \alpha=\frac{\sqrt{1+z_c^2/g}}{h-z_c^2}.
\]
Indeed the odd Schur complement loses at most $z_c^2$, and the
complementary component has norm at most $z_c/\sqrt g$ times the odd
one. The verifier requires a strictly positive denominator.

## Tracking the column of a new interval

The rotation estimate uses the norm of an interaction **on the vacuum**.
For a primary A term, where the smaller interval is just one bond,
this is cheaper than the operator norm. Indeed $S_I F\phi=0$ by the
charge change on $I$, and the same holds for $F'$. The vector before the
remaining hop is a product of $S_I\phi_I$ and the exterior vacuum. For
$F'$ the right bond projection simply removes its boundary-ring vacuum
component, preserving this product structure and fixed inside charge.
The one-body density estimate of the end-charge proof now gives $4u s_k$
in both cases.

At $j\ge2$ decompose a processed interaction as $Q_I V_j Q_I$ and a
remainder. For the rotation identity above subtract the vacuum diagonal
of $V_j$ times the identity from the local Hamiltonian. This leaves
the change of its lower block invariant and makes the shifted eigenvalue
cost at most $s_j v_j$ by the vacuum equation. The off-diagonal column
has norm at most $v_j$. The exact formula therefore bounds the change
of the lower block by $(1+s_j^2/4)s_j v_j$. The scalar subtraction in
$D_j$ costs at most $b_j+s_jv_j$.
For the pre-subtraction interpolation $Z_j(t)$ use
$(1-t)V_j+tQ_I V_j Q_I$. At the final time the error is block diagonal,
with the same lower-block change and vacuum diagonal at most $b_j+s_jv_j$.
The curvature error is at most $s_j(1+5s_j)v_j/4$ for $s_j<0.01$
by the derivative estimate in the preceding supplement.
Both remainders are therefore bounded by $3s_j v_j+b_j$. Throughout
this response version take $D=(1+S)(A+B)+B$ instead of the earlier
$D=(1+5S/3)(A+B)+B$, using $s_j\le S/3$.

For each type A term in the principal parts just described, one of the
two placements at each increment extends at its designated end.
There the generator avoids that end. Its commutator is still type A
and retains the mark restriction. The opposite placement is budgeted
as B. For the wrapped placements fill the unused formal labels in the
same way, with at most one allocated to each side. No end property is
required after a wrap. The bound $6SD$ for all higher sources can thus
be split into $C_a=3SA$ in A and $6SD-C_a$ in B, by splitting their
**majorants** before summing. In particular the latter expression is
nonnegative and increasing in the input budgets.

Use $A_0,B_0$ and the two primary edge costs of the end-charge proof
with the improved $r,d,R$. Set
\[
 P_1=A_0,\qquad P_2=\tfrac{8x}{3}(f+v_0)S,\qquad
 B_c=B_0+\tfrac{16x}{3} R S+6SD-C_a .
\]
All primary sources have bond length exactly $k+1$ when born at
scale $k$. They are consumed at the next scale if their supports
do not grow. Remove the one interior generator avoiding their tagged
end into the homogeneous unitary. Before the first other insertion,
one direction extends while preserving the end. The other direction
extends or acts internally while losing the end. Each class has
weighted rate bounded by $(2+8x/3)r$ at scale one and by $3W_k s_k$
later. The time remaining for propagation is $1-t$. The integrated
source bounds are constant in $t$ for $k\ge2$ and proportional to
$f+t v_0$ for $k=1$, so multiplication by $1-t$ costs at most
half of the respective integrated majorant. Thus per class the first
insertion costs at most
\[
 I=\tfrac12\big[(2+8x/3)rP_1+3S P_2\big].
\]
Subsequent propagation of this insertion uses the old triangular
exponential. A first loss contributes at most $EI$ to B. A first
preserving extension contributes at most $EI$ to A and $EJI$ to B.
The secondary A sources $C_a$ still pay the full rates. Sufficient
tests on the operator sums are therefore
\[
 E(P_1+P_2+C_a)<A,\qquad E[B_c+(1+J)I+JC_a]<B .
\]
For the first bound one can use the original A-to-A estimate directly
on all primary and secondary sources.

With no such first insertion, the one interior unitary changes the
input vacuum by norm at most $s_k$. Conjugation on the output is
isometric. Hence the total weighted A column norm is at most
\[
 A_v=4u[2W_2 r+(8x/3)S]+rP_1+(S/3)P_2+E(I+C_a).
\]
These column bounds are needed only for intervals when consumed.
A wrapped contribution is never consumed. The angle test becomes
\[
 \frac{\alpha A_v+B/g}{1-2(A+B)/(3g)}<S .
\]
All source bounds for intervals consumed through scale $k$ use only
rotations from the preceding scales. This gives exactly the same strong
induction and convergence on the line as in the end-charge proof.

In the final run we refine this estimate at $j=2$. For each placement
direction the coefficient there is at most
$2\sum_{\ell=1}^2 W_{k+\ell}/(W_k W_2)\le2$, since
$1+1/(k+1)+1+2/(k+1)\le3$ and $x\ge1$.
For $j\ge3$ keep the previous coefficient three. A consumed A term of
length at least three comes either from $P_2$, from the secondary
sources, or from a preserving extension of the initial seed. In the
last case the first-insertion cost is at most $I_1=(2+8x/3)rP_1/2$.
The coarse secondary estimate $3SA$ therefore bounds the longer mass by
$A_{\rm long}=E(P_2+I_1+3SA)$. This estimate of mass **already consumed**
is available at each step, using only the previous budgets. Thus use
\[
 C_a=S(2A+A_{\rm long}),\qquad
 B_c=B_0+\tfrac{16x}{3} R S+6S(D-A)+C_a
\]
in all three tests. Both placement directions of the A portion receive
the improved bound. All remainders still pay the full rate.

## Thresholds and replay

Use the thermodynamic dressing and charged-sector argument of the
end-charge supplement. In particular the integrated generators remain
exponentially summable and the periodic remainder still has norm at most
$(A+B)x^{1-L}$. After allowing for the reserve the one-hole lower bound
is $\mu$. In the two-hole trial the compressed A interactions change a
definite ring parity. The zero diagonal persists on pulling back the
trial and Hamiltonian together. Thus
\[
 m_1\ge\mu,\qquad m_2\le a_2^{\rm hi}+\eta-A,\qquad
 \limsup_{L\to\infty}\Delta_{\rm periodic}(L)\le
          a_2^{\rm hi}+\eta-A-2\mu .
\]
This is an infinite-chain extension. The older uniform tables for all
lengths retain their own parameter ranges.

Use `calistra-hubbard-thermo-binding --vacuum-response` from the native
build on an available Zen 5 worker. The code checks the least binary64
ceiling of the exact rational $3/80$ against the spelling $0.0375$.
It requires outward containment and strict inequalities, with admissible
equality on the two form allowances. There are no fit parameters taken
from finite-size simulations. The 2026-12-12 run on `zen5-1` exited zero.
Here $\gamma=0.08203125$, $o=1.625$, $\mu=0.4375$, $\sigma=0.0625$,
$\bar\eta=0.0068359375$ and $c=22$. The new tests are in addition
to all 1,072 original lifted blocks. The two reported test margins are
internal positivity checks. They do not measure excitation energies.

```text
Square cost=22 blocks=61 min_test_margin>=0.64812568507704216
Columns X<=0.0059565581034807186 Y<=0.00075440186879896683 dx<=5.163649e-48 dy<=2.485934e-47 allowance=0.0068359375
First-column norm per unit hopping >5/32 (fixed-reserve obstruction)
Endpoint 3/80  binary64=0.037500000000000006
ro=0.0060282746523013077 re=0.00086971390366867563 r<=0.0060906894156419642 rot<=0.00036686070662372144 alpha<=0.37289785566526712 eta<=0.016186392170371506
A=0.014223967899178373<-0.014223001014270769 B=0.00056144115054637027<-0.00056143982641572671 S=0.0071570936250089741<-0.007156882340949999
Form cost<=0.0055184162459877284  odd reserve=0.0625
Control with uniform inverse gap rejected
2-ring QDI PASS  blocks=1072 states=65536 min_test_margin>=0.082844204978281252 direct_v0<=0.80310340464576846
Infinite chain PASS  m1>=0.4375  m2<=0.870695998112  m2-2m1<=-0.004304001888
```

Witness decimals with 17 significant digits identify binary64 values.
The shorter solve-error displays are diagnostics. Both certified errors
are below $3\cdot10^{-47}$. The repeated scalar proposal with the uniform
inverse $1/g$ in place of $\alpha$ is rejected. This tests that proposal,
without excluding other proofs.

## What prevents reaching 0.1 with these constants

The [longer interval certificate](GRADED_PAIR.md) replaces the fixed
reserve and the primary bound below. It also gives an independent
obstruction for the revised estimates.

The first column scales exactly linearly. The same residual test with
the error subtracted certifies $\|X\|/u>5/32$. Consequently the very
first **required budget** satisfies
\[
 A>P_1=2W_2 r(f+v_0/2)>24\sqrt2\,(5/32)u^2.
\]
The adopted reserve requires $A\le1/64$. Thus even before solving the
higher-scale recursion these choices require
$u^2<1/(240\sqrt2)$. At $u=0.1$ this necessary inequality fails.
A wider result needs a different bound on the primary commutator or
on its relative energy cost, or a different reserve. This is a limit
of these estimates. It gives no upper limit on the physical binding
interval and no evidence about pairing at $1/2$.
