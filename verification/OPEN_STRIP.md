# Open strip measurements

[Recorded open-strip results and convergence assessment](OPEN_STRIP_RESULTS.md)

The calculation uses the all-odd twin sector at $t=1$, $t_d=1/2$, $U=3/2$. There is no bond between the first and last rings. The Hamiltonian and the matrix product state both have open ends. The existing periodic commands remain separate.

## Continuous runs and restart regression

Use a distinct open eight-GPU worker for each concurrent invocation. Each lane owns one device and one complete MPS. The arguments after the executable name are

```sh
--parity-obc-eight middle 1024 12 0 4 --gpu-count 8 --sweep-block 0
--parity-obc-eight long   1024 10 0 4 --gpu-count 8 --sweep-block 0
```

These are long native swarm jobs. Use the worker job service with the declared binary, an eight-device grant and the exact argument vector. The standard 1800-second benchmark window can truncate the measurement. Check the completion record and the exit code. A partial log is insufficient.

An explicit zero sets four sweeps at 128 and 256, then ten at 512 on 32 rings or six at 512 on 48 and 64. At 1024 the driver calls `solveDmrgTwoSite` once with the requested sweep count, six Krylov vectors at most and no inner restarts. The solver caps the first sweep at five vectors. Intermediate `OBC_PROGRESS` entries are the penalized objectives at the end of backward sweeps. The first delta is the magnitude of the objective. Physical energies and charge contractions are measured separately at the end of each dimension. The ordinary solver stopping rule remains active.

The middle run has the center quartet at 32 rings, plus independent one- and two-hole starts 8 and 6. The long run has one quartet each at 48 and 64. Use the signed pair check with the matching one-hole start for 6 or 8 and with start 4 for the separated start 5. The compact records after all lanes join give the sweep energies, maximum and summed discarded weights, ranks, matvec counts, ring charges and sums over diagonals of the charge correlation matrix. The zero-distance bin uses half the trace. The negative mass in `OBC_SIGNED` is computed **before** accumulating diagonal bins. Only the full `OBC_Q` records retain spatially resolved two-point data.

```sh
perl replay_continuous_strip.pl mid.out large.out
```

The small and full regression commands use actual two-sweep restarts. Both check all eight lanes, recompute the physical expectation, bound upward objective excursions by \(10^{-4}t\) and require normalized disagreement below \(10^{-8}\) between independently contracted \(\langle v_1,Hv_0\rangle\) and \(\langle v_0,Hv_1\rangle\) at full rank. The denominator is the maximum of one and the two absolute values. This check never reads the symmetrized Krylov matrix. The small test uses five and six rings with four sweeps at 512. The 20-ring test uses ten sweeps at 512. Its second quartet retains the environments on the fifth 1024 sweep. Both quartets re-enter the solver with its normal first-sweep tolerance.

```sh
calistra-ship run --on "$EIGHT_GPU_WORKER" --exec-bin "$bin" --seconds 600 --env CNC_TIMING=1 -- --parity-obc-eight smoke 1024 6 0 4 --gpu-count 8 --sweep-block 2
calistra-ship run --on "$EIGHT_GPU_WORKER" --exec-bin "$bin" --seconds 1800 --env CNC_TIMING=1 -- --parity-obc-eight restart 1024 6 0 4 --gpu-count 8 --sweep-block 2
```

### GPU regression commands

The standalone test uses the existing `ozaki_unified_gpu_verify` executable. It distributes eight different inner dimensions across eight devices and repeats the same sparse 12288 case on each. With $M=N=1024$ it tests $K$ equal to 4095, 4096, 4097, 6144, 8192, 12288, 16384 and 17408. Each input is a multiple of $2^{-12}$ with absolute value at most one. A product has at most 25 numerator bits and every partial sum fits within 40 bits. The reference computation uses native FP64 and an independent scalar dot product on a selected entry per slice. All output elements must match. Each test alternates identical requests with a different product to check for history dependence. The four-slice case has zero stride for $B$.

```sh
calistra-ship run --on "$EIGHT_GPU_WORKER" --exec-bin "$verify" --seconds 240 --env CNC_TIMING=1 -- --fp64-long-k --gpu-count 8
```

For the failing physical path, the small regression above is the reproducer. With the former dispatch it failed all eight lanes even though **none** had a rising sweep objective. Retaining only the energy test would miss this case. The isolated single and batched GEMM tests passed on the unguarded backend with 416 modular products. Thus $K>4096$ by itself was insufficient to reproduce the failure in either entry point.

On SM100 and later, the shared FP64 selector uses native DMMA/FMA above 4096 for row-major, column-major, batched and symmetric products, including explicit modular requests. This is a conservative exclusion boundary. The full complex DMRG product uses native dual kernels. The packed contraction also requests hardware FP64 for real products and mixed real/imaginary operands. The complex regression verifies real and imaginary components against two independently computed real products.

## Earlier runs and exact controls

Build `calistra-hubbard-flatband-landmark` in Chronicle. In the commands below, `bin` is the absolute native output of that build. The small exact reference uses the independent open graph in `StripSector.cpp`. Its three- and four-ring Lanczos energies have explicitly measured residuals.

```sh
calistra-ship run --on zen5 --exec-bin "$bin" --seconds 300 --env CNC_TIMING=1 -- --check-parity-obc > controls.log 2>&1
calistra-ship run --on "$EIGHT_GPU_WORKER" --exec-bin "$bin" --seconds 1800 --env CNC_TIMING=1 -- --parity-obc-eight audit 512 10 0 4 --gpu-count 8 > audit.log 2>&1
calistra-ship run --on "$EIGHT_GPU_WORKER" --exec-bin "$bin" --seconds 1800 --env CNC_TIMING=1 -- --parity-obc-eight short 1024 10 0 4 --gpu-count 8 --sweep-block 2 > short.log 2>&1
calistra-ship run --on "$EIGHT_GPU_WORKER" --exec-bin "$bin" --seconds 1800 --env CNC_TIMING=1 -- --parity-obc-eight long 1024 6 0 4 --gpu-count 8 --sweep-block 2 > long.log 2>&1
```

The eight-device operations use two lengths per host. The pairs are 3 and 4, 20 and 32, or 48 and 64. A four-device operation takes `--parity-obc-four L CHI SWEEPS EDGE_MILLIT SEED --gpu-count 4` for one length on a worker granted four GPUs. All operations require a distinct physical CUDA device per lane. Each quartet optimizes the neutral, one-hole, and two independent two-hole states. Seed 4 starts the holes on the central ring and seed 5 starts them at opposite quarter points. The second two-hole lane increments the supplied seed. Seed 6 shifts the first start, and seed 14 uses the rotated bright orbitals. A spin-preserving number rotation across adjacent rings prepares nonzero Schmidt ranks before optimization.

Each twin has exactly one dark electron. The remaining bright spin orbitals and dark spin bit give six binary sites per ring. We target $N_\uparrow=2L-\lfloor h/2\rfloor$ and $N_\downarrow=2L-\lceil h/2\rceil$. The solver adds $6\sum_\sigma (N_\sigma-N_{\sigma,\mathrm{target}})^2$. `OPEN_ENERGY` reports the normalized physical expectation with this penalty removed. `leak` measures the sum of the two squared deviations. The optional symmetric term $V(q_0+q_{L-1})$ remains in that expectation. The edge argument immediately before the seed gives $1000V$ in hopping units. Pair only runs with identical $V$. Zero is the default in the commands above.

The FP64 warm-up uses four sweeps apiece at 128 and 256 before the requested sweeps at 512 and 1024. The final dimension can stop early on the solver's energy-change test. With `--sweep-block 2`, the 1024 stage retains the MPS and restarts the local Krylov schedule every two sweeps. Rows beginning with `PASS2`, `PASS4`, and so on are intermediate measurements. Unprefixed rows are final for that dimension. Compare matching sweep counts. A restarted local solve and an uninterrupted solve can give different energies at the same sweep count. To check the reset, replace `--sweep-block 2` with `--sweep-block 4` for the short or long run. This keeps the six-vector Krylov cap with zero restarts for the third and fourth 1024 sweeps and lets the tolerance tighten within a single solve. Its second sweep has a different tolerance because it is no longer final. Keep this control separate when replaying logs.

For matched three-sweep snapshots, use the same short and long commands with `--sweep-block 3` instead of `--sweep-block 2`. At the final dimension this runs three sweeps without a local solve restart and prints `PASS3` rows, then retains the state for later passes. The 20-ring case allows 16 sweeps at 1024 to keep all eight lanes occupied while the 32-ring lanes finish their first measurements. For all these protocols the neutral and charged optimizations are independent.

```sh
perl analyze_open_strip.pl --summary --pass=3 --partial threeshort.log threelong.log
perl analyze_open_strip.pl --joint --pass=3 --partial threeshort.log threelong.log
perl analyze_open_strip.pl --raw-fits --pass=3 --partial threeshort.log threelong.log
```

## Delocalized starting states

A separate eight-GPU operation runs each of the two charged sectors at all four lengths, with no end potential. It reuses the neutral energies from the preceding protocol only in the analysis. The arguments after `--parity-obc-wave` give the final bond limit, sweep counts for short and long chains, seed 8, and zero edge cost. In the grouped 1024 run, the 20-ring extended start receives up to 16 sweeps to follow the relaxation of the packet on the shortest chain. Record common passes before comparing final states.

```sh
calistra-ship run --on "$EIGHT_GPU_WORKER" --exec-bin "$bin" --seconds 1800 --env CNC_TIMING=1 -- --parity-obc-wave 1024 10 6 8 0 --gpu-count 8 --sweep-block 2 > wave.log 2>&1
perl analyze_open_strip.pl --sectors --history --partial short.log long.log wave.log
perl analyze_open_strip.pl --summary --pass=2 --partial short.log long.log wave.log
perl analyze_open_strip.pl --localization --pass=2 --partial short.log long.log wave.log
perl analyze_open_strip.pl --summary --best --partial short.log long.log wave.log
```

Before the seam rotations, the single-hole amplitude on ring $r$ is $(-1)^r \sqrt{2/(L+1)} \sin[\pi(r+1)/(L+1)]$. Its squared modulus is $p_r$. The two-hole start uses the same factors for two distinct rings, with opposite removal spin labels and opposite signs for the two orders. It has initial profile $2p_r(1-p_r)/(1-\sum_j p_j^2)$. A virtual bit for each removed spin keeps the spin counts fixed in this initialization. The separation is unrestricted in the DMRG optimization. This control tests how strongly a localized initial state affects the observed width.

## Read the records

Ring indices start at zero. Each `OBC_Q` row has fields

```text
L h chi seed V i <q_i> P(Q_0..i odd) <q_i q_i> <q_i q_(i+1)> ... <q_i q_(L-1)>
```

Here $q_i=4-N_i=2-N_{b,i}$ is signed. The raw correlation includes the diagonal and virtual particle-hole fluctuations. The code contracts the right identity environments once, then advances the left charge insertions on the GPU. A separate parity channel measures the probability of odd charge in each prefix. Check $\sum_i\langle q_i\rangle=h$, $\sum_{ij}C_{ij}=h^2$, and $\sum_j C_{ij}=h\langle q_i\rangle$ with $C_{ij}=\langle q_iq_j\rangle$. Also check the final parity, reflection asymmetry, start dependence, and sweep history.

The replay script runs from this directory. It keeps every starting configuration in the sector, profile and correlation tables.

```sh
perl analyze_open_strip.pl --audit controls.log audit.log
perl analyze_open_strip.pl --sectors short.log long.log
perl analyze_open_strip.pl --profiles short.log long.log
perl analyze_open_strip.pl --correlations short.log long.log
perl analyze_open_strip.pl --distances short.log long.log
perl analyze_open_strip.pl --summary short.log long.log
perl analyze_open_strip.pl --summary --pass=2 --partial short.log long.log
perl analyze_open_strip.pl --fits short.log long.log
```

Use `--partial` to skip incomplete records with warnings. `--sectors --history` gives every completed measurement including intermediate passes. Use `--best` as a sensitivity check. It selects the lowest recorded penalized expectation $E+6p$ within each start, then selects between starts by that same objective. Its summary records all three sweep counts. This selection can mix passes. Compare it with equal-pass estimates and retain any upward jumps in the history. A pass selection replaces the final 1024 records with that intermediate pass. The numerical particle-number check uses absolute tolerances of $10^{-7}$ for leakage, $10^{-6}$ for total charge and final parity, and $10^{-5}$ for the second moment and row sums. The summary gives precedence to states that pass these checks, then to lower physical energy. It marks any remaining inconsistency. The default fits require all four triplets to pass both the number checks and solver convergence tests. The separate `--raw-fits` mode keeps the `number_ok` flags visible and fits all four raw differences, even when the number check fails. Use those values only to diagnose sensitivity. `all_converged` reports the solver's stopping flags. The sum of absolute last sweep changes weighted by $1,2,1$ only measures drift.

The columns `projection_low` and `projection_high` estimate the effect of projecting the *computed trials* onto the target spin counts. The squared count deviation $p$ bounds the weight outside the desired sector. Hopping has many-body energies in $[-4L,4L]$, repulsion lies in $[0,6L]$, and the end term has magnitude at most $4|V|$. Since the counts commute with the Hamiltonian, a trial of energy $E$ yields the projected-energy range from $(E-p(10L+4|V|))/(1-p)$ to $(E+p(4L+4|V|))/(1-p)$. The replay combines the corresponding extremes with signs $+,-2,+$. These are floating-point diagnostics. They omit DMRG state error inside a sector and cannot bound the ground-state binding energy.

## Interpretation

Use $\Delta=E_2+E_0-2E_1$. Negative values favor binding in this convention. Check the endpoint weight and compare the two-hole starts before interpreting an open-chain difference as bulk behavior. `edge1` and `edge2` give the total excess charge in the outermost one and two rings at each end, respectively, counting each ring once.

For $D_h=\sum_{i<j}(j-i)C^{(h)}_{ij}$, the reported moments are $D_2$, $D_2-D_0$, and $D_2-2D_1+D_0$. A configuration of two unit holes with no other charge fluctuations gives their separation for $D_2$. The odd-prefix sum counts cuts that separate the two in that limit. In the interacting model these measurements need not agree. A neutral subtraction removes the measured background, and the second difference also cancels effects linear in the number of holes. Neither subtraction creates a positive pair probability distribution. Inspect the full matrix for long-distance weight.

The distance table sums each upper diagonal of the correlation matrix. It keeps both the full chain and, at production lengths, an interior that excludes the outer two rings on each side. For $d=0$ the neutral-subtracted column uses $(C_{ii}^{(2)}-C_{ii}^{(0)}-\langle q_i\rangle_2+\langle q_i\rangle_0)/2$, and the second-difference column halves its diagonal. Both full-chain weights then sum to one for exact particle numbers. The diagonal conventions leave the distance moments unchanged. Interior columns retain their raw weights.

The `--localization` table groups each two-hole start with the matching one-hole start. The split start uses the one-hole result of the preceding seed. Seed 8 reuses the neutral state from seed 4. Each `length` is the inverse participation length $(\sum_i \langle q_i\rangle)^2/\sum_i\langle q_i\rangle^2$ of the density profile. The tail sums use $3d>L$ and the negative weights give the absolute sum of negative distance bins. These sums and the trimmed moments keep their original normalization. A flat one-hole width as the chain grows can indicate pinning by the starting state or finite bond limit, even with negligible charge near the endpoints.

## Is the moment an average over hole positions?

The replay option `--joint` checks the full matrix before binning by distance. Set $K=(C^{(2)}-2C^{(1)}+C^{(0)})/2$. In exact charge sectors $K$ has total mass one, row sums $\langle q_i\rangle_2-\langle q_i\rangle_1$, and moment $\sum_{ij}|i-j|K_{ij}=D_2-2D_1+D_0$. The first two statements follow by summing over one ring index and using $\sum_jq_j=h$ in sector $h$. Symmetry gives the last identity.

Let $s=\sum K_{ij}$ and $n=\sum\max(0,-K_{ij})$, using the measured entries. Then the minimum entrywise $\ell^1$ distance of $K$ to a nonnegative matrix of unit mass is $n+|s+n-1|$. Indeed, a candidate placing mass $b$ on the negative entries pays $n+b$ there and at least $|s+n-1+b|$ elsewhere. The minimum is attained by normalizing the positive part when it is nonzero. This is a diagnostic. The reported moments retain the original signed entries.

For comparison define $p_i=\langle q_i\rangle_2/\sum_j\langle q_j\rangle_2$. The product moment $\sum_{ij}|i-j|p_i p_j$ uses the measured one-body profile alone. It is the mean separation of independent samples if every $p_i$ is nonnegative. The replay keeps signed profiles and reports their negative weight. This comparison tests the effect of a localized envelope. It gives no energy estimate and assumes no independent-particle Hamiltonian.

## Fit interpretation

The fits are unweighted. The inverse-square form is $a+b/L^2$, with and without the shortest chain. The exponential form is $a+b\exp[-(L-20)/\xi]$. The code profiles the residual over 4097 logarithmically spaced lengths from 0.25 through 1024 rings and flags a boundary optimum. Only one residual degree of freedom remains in the four-point exponential fit. Compare the intercepts across bond dimensions, starts and fit windows. These regressions do not supply a rigorous error bound.
