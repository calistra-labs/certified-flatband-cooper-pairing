# Two holes on the open strip at half inter-ring hopping

## Continuous FP64 run at bond dimension 1024

The lowest measured energies favor a compact two-hole state in this finite variational space. The separated start stays extended on 48 and 64 rings, with an energy higher by about $0.010t$. Both solutions are sensitive to the starting state. **These data do not establish a thermodynamic binding margin.**

All 16 computations completed the requested uninterrupted stage with `--sweep-block 0` on two eight-B200 workers. The physical chain has open ends, odd parity at every twin, $U/t=3/2$, $t_d/t=1/2$, and no edge potential. The driver kept a single solver call at 1024, at most six Krylov vectors and zero inner restarts. It requested twelve sweeps for 32 rings and ten for 48 and 64. Both workers exited successfully. All 176 full-rank sweep objectives were nonincreasing within their respective trajectories. No sector passed the $3\times10^{-10}t$ energy-change test. The final charge contractions and energy were measured independently.

All energies are in units of $t$. The difference $\Delta=E_0+E_2-2E_1$ uses physical expectations. The center and split configurations share the same neutral and one-hole states. The last column gives the maximum absolute last change of the three **penalized** center objectives.

| Rings | Sweeps | $E_0$ | $E_1$ | Center $E_2$ | Split $E_2$ | Center $\Delta$ | Split $\Delta$ | Last change |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|32|12|-100.755702258|-101.132655807|-101.520325937|-101.520301261|-0.01071658|-0.01069191|0.00003198|
|48|10|-151.210842594|-151.587963859|-151.975185439|-151.964751368|-0.01010032|+0.00033375|0.00007305|
|64|10|-201.665707118|-202.043279045|-202.430443144|-202.420252905|-0.00959217|+0.00059807|0.00011597|

The last changes in the penalized center differences were $-0.00000305$, $+0.00002629$ and $-0.00005424$ respectively. The largest spin-number squared deviation was $1.164\times10^{-5}$. The largest final-sweep bond discard was $1.671\times10^{-6}$. Neither is an energy error bound. At 32 rings the shifted and sine starts give physical differences of $-0.00997935$ and $-0.00993276$ using their own one-hole references. Both lie higher than the center solution in each charged sector.

### What stays localized

$D_h$ sums $(j-i)\langle q_iq_j\rangle_h$ over $i<j$. Here $q_i$ is the signed charge deficit of ring $i$. The signed column uses $D_2-2D_1+D_0$. The negative mass sums the magnitudes of the negative upper-triangle entries of the corresponding subtracted correlation matrix with half weight on the diagonal. It is measured before binning by distance.

| Rings | Start | $D_2-D_0$ | Signed | Negative mass | Off-diagonal negative mass | $q_0+q_{L-1}$ in two-hole sector |
|---:|:---|---:|---:|---:|---:|---:|
|32|Center|5.5722|4.7611|0.03921|0.01852|0.001011|
|32|Split|5.5761|4.7650|0.04384|0.02098|0.001049|
|48|Center|5.6154|4.7890|0.04690|0.02572|0.00000121|
|48|Split|20.1779|19.3515|0.41297|0.21983|0.001713|
|64|Center|5.6207|4.7790|0.05947|0.03518|0.00000074|
|64|Split|32.2183|31.3766|0.73411|0.41256|0.000863|

The one-hole participation widths $1/\sum_i\langle q_i\rangle^2$ are 20.79, 21.37 and 21.89 rings for the center start. The one-hole reference itself stays localized as the interval doubles. The two-hole moments are signed diagnostics. Interpreting them as averages over a probability distribution would ignore the negative entries. The small endpoint excess gives no evidence of endpoint trapping.

### Sensitivity to length and sweep count

For the center start an unweighted fit of the physical differences to $a+b/L^2$ gives $a=-0.00933819t$. Keeping only 48 and 64 gives $-0.00893885t$. A free $a+b\exp(-L/\xi)$ gives $-0.00720402t$ and $\xi=82.94$ rings, longer than every sample. This three-parameter fit interpolates three observations. The penultimate objectives admit no decaying exponential. Restricting the comparison to sweep ten in all three penalized series gives $-0.00934108t$ for the inverse-square fit and $-0.00687983t$ with $\xi=93.29$ for the exponential. The long-chain separated state has the opposite sign of $\Delta$ and is not the lowest observed state. Fitting either branch cannot remove the finite-rank and initialization errors.

The optional 1536 calculation was omitted. A 3072-dimensional density matrix exceeds the 2048 limit of the resident tridiagonal eigensolver. There is no higher-rank check on this extrapolation.

## Restart failure and the scope of the correction

The six historical logs have 18 increases above $10^{-4}t$ across successive 1024 objectives. All 18 fall on entry to a later sweep block. The earlier data below remain a record of the original computation. **Do not use the earlier 1024 values for a bulk fit.** A smooth sweep history can hide a bad local matvec.

I repeated the 20-ring run on eight devices. Each comparison starts with seed 4, ten sweeps at 512, and two blocks of two sweeps at 1024. The physical energies after the fourth sweep agreed across all four controls at $-62.914108742356t$ and $-63.673537910813t$ respectively. At the next re-entry only the environment policy and first-sweep Krylov tolerance changed. The entries below are the fifth penalized objective in units of $t$.

| Sector | Rebuild, normal | Retain, normal | Rebuild, tight | Retain, tight |
|---|---:|---:|---:|---:|
| Neutral | -59.886386112350 | -59.886386112350 | -62.914126370174 | -62.914126370174 |
| Two holes | -62.168230572215 | -62.168230572215 | -63.673599098196 | -63.673599098196 |

Normal means $5\times10^{-4}$ and tight means $2\times10^{-10}$. Both use at most five vectors. The sustained damage first appears on the backward pass at zero-based two-site bonds 91 and 34 respectively. The normal starts had 25 and 37 local Ritz values below $-1000t$ in 238 bond steps. Tightening the tolerance still left 31 and 36 such values. Retaining the environments changed none of these counts.

On five and six rings, the four-vector basis was nearly orthonormal in an affected step. At bond 13 with full 1024 ranks the two projected entries were about $0.00341$ and $1.80\times10^9$. The upper Hessenberg update mirrors one entry of the projection, so the small symmetric eigensolver cannot detect that failure. Its estimated residual in this example was $2.81\times10^{-7}$ for a spurious $-7.68\times10^6$ Ritz value. This explains why merely tightening the exit criterion is insufficient.

The packed last contraction with twelve active right channels has $M=N=1024$, $K=12288$ and four real slices. In the diagnostic run, applying the resident operator twice to the same first vector at full rank on bond 13 produced different squared norms in 88 of 88 samples at six significant digits. Changing the long inner-dimension batched dispatch to native FP64 brought that count to 0 of 88 and the number of logged local Ritz values below $-1000t$ from 151 to zero. The DMRG correction requests native FP64 at the real packed final product. The local Krylov schedule and environment invalidation policy are unchanged. This isolates the failing route for this workload. It does not identify which instruction inside the modular backend caused it or validate that backend for unrelated shapes.

The temporary instrumented traces disappeared from the builder before archiving. The table and examples above transcribe the observed diagnostics. The permanent regression measures both projections directly on the device and rejects a failure even when the final energy recovers.

### Reproduction on the corrected path

The independent projection check on five and six rings fails all eight controls with the old dispatch, while the maximum normalized defect with native FP64 is $1.24\times10^{-14}$. On 20 rings the eight corrected lanes passed 8,704 full-rank comparisons, worst defect $2.81\times10^{-14}$, and had no positive sweep increments at 1024. Rebuilding and retaining the environments at the fifth sweep gave the same values in every matched sector.

| Holes | Start | Fifth objective | Sixth physical energy |
|---:|---:|---:|---:|
|0|4|-62.914139758199|-62.914165193926|
|1|4|-63.287760621872|-63.287812977056|
|2|4|-63.673655175988|-63.673740358659|
|2|5|-63.673698895342|-63.673767196846|

The [commands and isolated GEMM controls](OPEN_STRIP.md) describe the implementation. Both standalone tests gave zero mismatches. The shared SM100 protection reduced modular FP64 products from 416 to 52, exactly the short-dimension controls. The isolated matrices therefore establish coverage and correct output on this data set. The small physical regression demonstrates the original failure.

The [replay program](replay_continuous_strip.pl) checks complete sweeps, sector matching, penalty subtraction, charge sums and signed moments. The archived raw trajectory bundle `obc-continuous-1024.tar.gz` (SHA-256 `b998240d80628677ecdb430f117f4ff5f342abf991707bffd3967ca768120970`) includes the final per-lane records, all 1024 objectives, profiles, distance bins, regression logs and standalone tests. The compact archive omits the full spatial matrices and variational tensors.

---

## Historical runs before the correction

The remaining sections describe the original measurements in revision `e0aedc122196`. The uninterrupted results above supersede the old 1024 measurements.

## Protocol

All measurements use the all-odd twin sector, $U/t=3/2$, $t_d/t=1/2$, $V=0$ and a physical open chain. Each end has one neighbor. The solver uses the parity-reduced Hamiltonian with six binary MPS sites per ring. The energy in the tables is the physical expectation after subtracting the spin-number penalty. The difference is $\Delta=E_0+E_2-2E_1$. See [the run and replay commands](OPEN_STRIP.md) for precise definitions.

The first comparison takes the last $\chi=512$ snapshot, after ten sweeps on 20 and 32 rings and six on 48 and 64. At $\chi=1024$ it takes the first two sweeps at every length. This avoids comparing unequal progress across lengths. The starts are numbered 4 (center), 5 (split) and 8 (sine envelope). The neutral reference uses 4. The two-hole split trial shares its one-hole reference with the center trial. The sine trial uses its own one-hole reference. The table selects the lowest observed energy in each sector across all three starts at the specified pass. None of the selected triplets passed the convergence and spin-number checks. Extra digits are for replay.

| Rings | $\chi$ | $E_0/t$ | $E_1/t$ | $E_2/t$ | $\Delta/t$ | Starts 1,2 | $D_2-D_0$ | $D_2-2D_1+D_0$ | Last changes |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|20|512|-62.912950581|-63.284738252|-63.668202441|-0.01167652|8,5|4.7443|3.9660|0.000146|
|32|512|-100.753140775|-101.126186243|-101.509386044|-0.01015433|4,4|5.2762|4.4248|0.000301|
|48|512|-151.206311225|-151.578897196|-151.962282715|-0.01079955|4,4|5.2700|4.3973|0.005147|
|64|512|-201.659604594|-202.031855705|-202.415644717|-0.01153790|4,4|5.3010|4.3697|0.005901|
|20|1024|-62.914018398|-63.287420601|-63.673192876|-0.01237007|4,5|4.7688|4.0079|0.002488|
|32|1024|-100.755257958|-101.131411312|-101.518041887|-0.01047722|4,4|5.4130|4.5914|0.005016|
|48|1024|-151.209680882|-151.585938384|-151.972427880|-0.01023199|4,4|5.4053|4.5659|0.006836|
|64|1024|-201.663954711|-202.040711563|-202.427098261|-0.00962985|4,4|5.4237|4.5448|0.008408|

The last column sums absolute changes of the three penalized objectives with weights 1, 2, 1, in units of $t$. It measures motion between sweeps. It is not an error bound. In the original centered and split comparison, before adding start 8, the sole difference in the selected energies is $E_1/t=-63.284676207$ at 20 rings and $\chi=512$, giving $\Delta/t=-0.01180061$.

## Separation and boundary checks

Write $q_i=4-N_i$ and $D_h=\sum_{i<j}(j-i)\langle q_i q_j\rangle_h$. Both subtractions are signed moments in rings. A literal probability for two labeled hole positions would require an additional definition in the presence of fluctuating charge. In the 64-ring centered sample at $\chi=1024$, $D_0=-5.89535$ and $D_2=-0.47165$. Normalizing the raw positive-separation bins as a probability would give a misleading answer.

| Rings | Center $\Delta/t$ | Center $D_2-D_0$ | Split $\Delta/t$ | Split $D_2-D_0$ | Sine $\Delta/t$ | Sine $D_2-D_0$ |
|---:|---:|---:|---:|---:|---:|---:|
|20|-0.012252|4.770|-0.012370|4.769|-0.012269|4.775|
|32|-0.010477|5.413|-0.010051|5.558|-0.009567|5.050|
|48|-0.010232|5.405|+0.000969|22.989|-0.010503|4.961|
|64|-0.009630|5.424|+0.001027|32.647|-0.010526|4.990|

These rows use two sweeps at $\chi=1024$. At 64 rings the split two-hole energy exceeds the centered energy by $0.010657t$. The weight of the second-difference bins with $d>L/3$ is 0.000180 for the center start and 0.926360 for the split start. The neutral-subtracted odd-prefix sum is 3.683 for the centered pair. The [per-start table](open_strip_localization.csv) retains signed weights and trimmed moments for both bond dimensions.

The centered one-hole participation length is 18.77, 17.79 and 18.77 rings at $L=32,48,64$. The extended start also loses reflection symmetry. At $L=64$, its two-hole reflection difference in the sum of absolute values is about 4. Both charged states of that start are higher in energy than the corresponding centered states. The centered, 64-ring outer two rings per end carry a total of $2.10\times10^{-6}$ and $2.04\times10^{-6}$ units of excess charge in the one- and two-hole sectors. Excluding those rings changes the first subtracted moment from 5.42370 to 5.42341, and the second from 4.54477 to 4.54493, without rescaling. We kept the Hamiltonian free of an edge potential.

### What the charge moments can distinguish

The [full-matrix check](OPEN_STRIP.md#is-the-moment-an-average-over-hole-positions) uses $K=(C^{(2)}-2C^{(1)}+C^{(0)})/2$. For the 64-ring centered run at the two-sweep comparison, the total weight of its negative entries is 0.060061. After grouping by distance the negative weight falls to 0.00000287. The original matrix is at least 0.120123 in entrywise $\ell^1$ distance from every joint probability matrix. A positive-looking distance histogram cannot establish a probability interpretation for the measured matrix.

| Rings | Centered product moment | Centered second difference | Negative weight of $K$ |
|---:|---:|---:|---:|
|20|4.2324|4.0095|0.00153|
|32|5.0811|4.5914|0.08896|
|48|5.0545|4.5659|0.03133|
|64|5.0370|4.5448|0.06006|

The product column uses only the normalized two-hole charge profile at $\chi=1024$. Its negative profile weight is below $4\times10^{-6}$ for these four rows. The product moment also levels off near five rings. Thus localization of the one-body profile alone accounts for much of the length dependence. A relative-distance plateau is insufficient to separate internal binding from localization of the entire wave packet.

## Raw extrapolations

| Selection | $\chi$ | $a+b/L^2$, all | $a+b/L^2$, $L\ge32$ | $a+b\exp[-(L-20)/\xi]$ | Fitted $\xi$ |
|---|---:|---:|---:|---:|---:|
|Lowest by sector|512|-0.010799|-0.011787|-0.010831|0.25, boundary|
|Lowest by sector|1024|-0.009489|-0.009561|-0.009785|10.28|
|Sine only|512|-0.009698|-0.010770|-0.009872|0.25, boundary|
|Sine only|1024|-0.009848|-0.010972|-0.010199|0.25, boundary|

The energy columns report the intercept $a/t$. An exponential fit at the search boundary provides no resolved decay length. Even the interior fit has one residual degree of freedom, and the energy fit length has no established identification with the pair size. The replay tool labels these rows as raw. Its default fit rejects this dataset.

## Stability and controls

With two-sweep restarts, the 48-ring one-hole energy rose from $-151.585938384t$ to $-151.385631762t$ at sweep four. Its spin-number defect increased from $4.76\times10^{-6}$ to $5.19\times10^{-4}$. The neutral energy rose by $0.09801t$. In the sine run the 20-ring two-hole energy rose by $0.21104t$ over the same passes. A small reported discarded weight alone cannot establish convergence. Even three variational upper bounds on sector energies would give no one-sided bound on their signed second difference.

With the four-sweep schedule the 20-ring differences after four, eight and ten sweeps at $\chi=1024$ were $-0.01234423$, $-0.01228259$ and $-0.01226729$. At sweep ten the two starts differed in $E_2$ by $0.00000771t$ and the weighted last changes summed to $0.00001331t$. At 32 rings, four sweeps gave $-0.01067500$, a two-start energy spread of $0.00014775t$, and weighted last changes of $0.00106830t$. Neither length passed both checks. These results motivate comparing uniform blocks across all lengths.

## Matched three-sweep check at 1024

We repeated the centered and split protocol on two B200 workers, this time using three consecutive sweeps at 1024 before the first measurement. We kept the spin-number penalty and the warm-up up to 512 unchanged. The third sweep uses the final local tolerance. The second sweep now has an intermediate tolerance.

| Rings | $E_0/t$ | $E_1/t$ | $E_2/t$ | $\Delta/t$ | $D_2-D_0$ | $D_2-2D_1+D_0$ | Last changes |
|---:|---:|---:|---:|---:|---:|---:|---:|
|20|-62.914087230|-63.287624688|-63.673480848|-0.01231870|4.7716|4.0141|0.000741|
|32|-100.755413295|-101.131802799|-101.518795640|-0.01060334|5.4819|4.6639|0.001764|
|48|-151.209938247|-151.586540831|-151.973433480|-0.01029007|5.4719|4.6377|0.002859|
|64|-201.664197660|-202.041420719|-202.428126505|-0.00948273|5.4791|4.6094|0.004204|

The lower two-hole energy came from start 5 at 20 rings and start 4 elsewhere. At 64 rings the split solution gave $E_2/t=-202.417589251$, $\Delta/t=+0.00105453$ and $D_2-D_0=32.6166$. The corresponding second-difference tail weights beyond $L/3$ are 0.920224 (split) and 0.000258 (center). Excluding the two end rings on each side changes the centered moments to 5.47883 and 4.60960. The centered one-hole participation lengths at 32, 48 and 64 rings remain 19.16, 18.32 and 19.20. Its finite width is a material limitation. For the centered 64-ring two-hole state the product moment is 5.18049, and the negative weight of the signed joint matrix is 0.05659.

The raw inverse-square intercept is $-0.00948590t$ for all four lengths and $-0.00939743t$ omitting 20. The exponential intercept is $-0.00949446t$ with fit length 15.74 rings. The two full fits have root mean square residuals $0.000209t$ and $0.000210t$. Their agreement does not account for the bond limit, pinning, unequal sector errors or spin-number leakage. At 64 rings the squared spin-count defects for $h=0,1,2$ were $4.32\times10^{-6}$, $8.10\times10^{-6}$ and $1.44\times10^{-5}$. Even the conservative projection diagnostic for these three trials ranges from $-0.02612t$ to $+0.00517t$. It gives no interval for the exact ground-state difference.

The longer history rules out treating more sweeps as a convergence guarantee. At 20 rings, in three-sweep blocks the neutral energy was $-62.914159t$ after six sweeps, $-62.820048t$ after nine and $-61.786953t$ after twelve. The largest discarded weight of the twelfth sweep was only $2.46\times10^{-7}$. For $L=32$ the neutral energy rose from $-100.755413t$ at three sweeps to $-100.572793t$ at six, producing the spurious difference $+0.172128t$ when paired with the lower two-hole energy. These reversals preclude a ground-state interpretation of the late snapshots. The archive preserves them alongside the earlier measurements.

As a sensitivity check, selecting the lowest penalized energy within each sector across completed passes of this run gives raw intercepts $-0.00948403t$ (inverse square) and $-0.00957701t$ (exponential). That selection mixes sweep counts. It offers no substitute for convergence.

**Decision.** The more compact state has a lower finite variational energy on the long chains. Neither loss of binding nor a margin smaller than $0.005t$ has been established. The higher-bond-dimension intercepts also fail to demonstrate a clean margin larger than $0.01t$. Neither conditional proof branch follows. In particular, these calculations give no strict infinite-chain theorem.

## Reproducibility

The measurement executable is the native flat-band landmark target. The new code uses the parity-reduced MPO and the native two-site CUDA DMRG backend. It does not wrap a periodic Hamiltonian in an open MPS. The original periodic path remains a separate command. Swarm reported an idle single B200, but its placement policy requires eight distinct GPUs and refused single-B200 placement. Each accepted B200 job used eight physical CUDA devices on one of the existing workers. The four lanes at each length optimized the neutral state, the one-hole state and both two-hole starts. The independent sine-envelope job used the eight charged sectors across all lengths.

The Zen 5 audit found zero discrepancy on 12,153 open MPO columns, 774 columns for the end term and 262,144 Fock configurations of the insertion operators. The rotated basis agreed to $2.67\times10^{-15}$ on 1,124 columns. The maximum residual in independent three- and four-ring diagonalizations was below $7\times10^{-13}$. In a three-ring GPU control on four H100s the maximum deviations from diagonalization were $3.33\times10^{-8}t$ for energy, $3.67\times10^{-4}$ for ring density, and $4.57\times10^{-4}$ for charge correlation. The four H100 lanes also reproduced the 20-ring B200 results at 512 to all recorded digits. We stopped that repeat after the 512 snapshots. No CPU control ran on the H100 host. No Spot worker was used.

The second B200 run with three-sweep blocks reproduced the 512 energies, 656 profile rows and 15,976 upper-triangle entries of the centered and split runs exactly at log precision. Across both dimensions, including the sine starts, the initial comparison covers 48 complete sector records, 1,968 profile rows and 47,928 upper-triangle entries. The replay verifies the distance sums against the GPU records before generating tables. The live logs include later partial passes and fleet termination messages. Only complete snapshots enter the tables.

The original short run and the sine run ended with fleet status 78 after faster lanes finished. The original long run reached the time limit (124). All three had already saved each requested 512 and two-sweep 1024 snapshot. A later 32-ring centered two-hole energy in the first short job lacked its matrix and is excluded from the history CSV. We stopped the four-sweep control once all 20-ring lanes had completed and the matched four-sweep 32-ring measurements were saved.

The long three-sweep run reached its time limit (124) after all eight 1024 measurements. We stopped the companion short job after the 32-ring six-sweep records were complete. That second comparison contains 32 matched sector snapshots, 1,312 density rows and 31,952 correlation entries across both dimensions. The files in the data archive use the following conventions.

- `shortb4.log`, `longb1.log` and `wave.log` reproduce the two-sweep and extended-start tables with `--pass=2`. The corresponding tables use the prefix `all-starts-`.
- `fourshort.log` contains the extended measurements at 20 and 32 rings. Its prefix is `block4-`.
- `threeshort.log` and `threelong.log` reproduce the matched comparison with `--pass=3`. Its prefix is `block3-`.
- `extended3.log` and `smallg.log` reproduce `audit.csv`. The 20-ring GPU repeat is `L20.log`.
- The `history` files retain completed measurement passes. The `skipped` files identify incomplete ones. The `raw-fits` files are diagnostic extrapolations. The `fit-check` files record why no converged fit was produced.

[Sector history with 158 complete measurements](open_strip_sector_history.csv) and [matched three-sweep diagnostics](open_strip_block3.csv) are stored with the replay tool. The historical raw archive `obc-hubbard-U1p5-td0p5-all-odd-results.tar.gz` includes the raw GPU and diagonalization records, upper-triangle correlations, signed distance bins, charts, and analysis scripts (no saved variational tensors).
