# Window-bound force kernels: cases and optimization ideas

Notes for later experiments (2026-12-01, revised after review). Source of all numbers: the
in-core models of the paper repository (`~/repo/MD-Bench-paper2026/modeling`:
`models/summary.json`, OSACA reports in `modeling/osaca/`, window micro-benchmark
`modeling/insbench/window.py`, raw data in `$WORK/modeling_v2/<arch>/insbench/`).

## 1. What "window-bound" means here

The out-of-order core keeps a limited number of instructions in flight. Instructions retire
in program order, so an instruction stays in the core until the dependency chain of its loop
iteration has completed. By Little's law, an iteration of n instructions whose critical path
(the longest chain of dependent latencies, from the neighbor-index load to the force
accumulation) is T_CP takes at least

    T_win = n * T_CP / N_win        cycles per iteration

A kernel is window-bound when T_win exceeds the port bound (peak issue of its instruction mix).
The core then overlaps only N_win / n iterations (about 1.3-3 for these kernels).

This is an estimate, not a strict bound. Model/measurement per CPU for the cluster-pair
kernels of section 2: GNR 98-112%, Zen5c 76-104%, GRACE 105-137% (137% is Water HN).

### Which resource binds (window benchmark, chain of 48 dependent FP ops + f fillers)

| Filler kind (f = 16-192) | GNR | Zen5c | GRACE |
|---|---|---|---|
| none (chain alone, f = 0) | 219 | 179 | 143 |
| ready integer instructions (`mov imm`) | 289 -> 581 | 236 -> 395 | 190 -> 284 |
| independent vector multiplies (vready) | 211-227, flat | 207 -> 344 | 160-230 |
| integer adds waiting on the chain (iwait) | 276 -> 577 | 133-231 | 133-194 |

Instructions in flight, n * CP / measured cycles per iteration.

- **GNR, benchmark:** every vector instruction counts against about 220, whether it waits or
  is ready; the integer fillers (`mov imm`, and `lea` waiting on the chain) do not (up to 581,
  near the 512-entry ROB). A ready vector multiply leaves the scheduler at once but keeps its
  physical register until it retires, so the flat vready curve points to the **vector
  register file**, not the scheduler, and not the load buffer (vready has no loads). Stores
  (no destination register) would then be free.
- **GNR, kernels: this does not explain the fit.** Counting the instructions of the GNR loops
  by destination gives, as instructions in flight implied by the measurement:

  | GNR case | all n | vector destination | vector + mask + integer (no branch, prefetch) |
  |---|---|---|---|
  | Argon FN / HN | 223 / 237 | 150 / 129 | 206 / 206 |
  | Water FN / HN | 221 / 253 | 164 / 170 | 212 / 227 |

  With only vector-destination instructions counted against ~220 the model would predict
  58-77%; the kernels fit only if their integer and mask instructions count too (206-227
  with branches and prefetches excluded, 221-253 with all of n). The kernels' integer
  instructions are mostly loads (index loads, stack reloads, load-op forms: 14-70 memory
  references per iteration), unlike the benchmark's fillers. Which resource the kernels fill
  (vector registers plus load buffer, an allocation limit, ...) is open; experiment 5.2 with
  load, store and mask fillers decides it.
- **Zen5c and GRACE:** no single number. The capacity grows with the share of independent
  instructions; vector and integer instructions are limited by different structures.

So N_win is really several capacities, N_r per resource r, and the bound should be
`max over r of n_r * T_CP / N_r`. The paper model currently uses one number per CPU, the
vready capacity at f = 96: GNR 226, Zen5c 322, GRACE 230. The choice of f is a free parameter;
on GNR it does not matter (flat), on Zen5c and GRACE it does.

What this means for the strategies: three ways of counting the kernels' instructions,

| Count | In flight (GNR kernels) | Fits? |
|---|---|---|
| A: vector destination only (the benchmark's reading) | 129-170 | no (58-77%) |
| B: vector + mask + integer, without branches and prefetches | 206-227 | yes |
| C: all of n (used by the model) | 221-253 | yes |

A is ruled out by the table above. The open question is B vs C, i.e. whether prefetches
occupy the window: `--no-prefetch` (4.1) tells B from C. Which resource the counted
instructions fill (the A-vs-rest question in hardware terms) is left to experiment 5.2.

## 2. Cases

Single core, single precision, representative compiler per case (from the paper's model).
Per inner-loop iteration (one j-cluster): n instructions, T_CP (OSACA), port bound, measured
cycles.

Test-case settings:
- **Argon** (geometric LJ rule): 8,000 atoms, 1000 steps (paper size; also 216,000 atoms,
  200 steps), rc = 1.8, skin = 0.1, rho = 21.408, 615 neighbors per atom in the Verlet list;
  157 (x86, 4x8) / 231 (GRACE, 2x4) j-clusters per i-cluster with full lists, half that with
  half lists.
- **Water** (GROMACS water benchmark, Ewald real space + LJ with exclusions): 64 copies of the
  1,000-molecule box, 192,000 atoms, rc = 1.0 nm, pair list built once, 100 force calls; 109
  (x86) / 161 (GRACE) j-clusters per i-cluster with full lists.

Kernel: Cluster Pair, explicit SIMD from `src/clusterpair/`: x86 AVX-512 **Simd2xNN**
(`force_lj_2xnn.c`, M = 4, N = 8, UNROLL_I = 4, UNROLL_J = 2), GRACE SVE **Simd2xN**
(`force_lj_2xn.c`, M = 2, N = 4). FN = full neighbor list, HN = half neighbor list.

**Baseline build of these measurements** (from the kernel symbols and the disassembly; MD-Bench
commit fd34e33):
- Accurate variant (`--accurate-recip`): `...GeomAccurate` (Argon), `...GeomAccurateExcl`
  (Water). On x86 this is `vrcp14ps` + one Newton step (+ `vrsqrt14ps` + Newton in Water); on
  GRACE the reciprocal is an exact `fdivr` in both variants (`SIMD_RECIPROCAL_EXACT`).
- r^2 clamp on (`CLUSTER_RSQ_CLAMP=true`, default): `vmaxps`/`fmax` in the chain.
- j-cluster prefetch on (variant without `NoPrefetch`): 4-7 prefetch instructions per loop
  iteration (none in the Zen5c and GRACE Water FN loops).
- The modeled loop is the hottest one, i.e. the unmasked j-loop of the masked/unmasked split.

| CPU | Case | List | Compiler | n | T_CP | Port | Meas | Model (paper) | Port / meas |
|---|---|---|---|---|---|---|---|---|---|
| GNR | Argon | FN | clang 18.1 | 95 | 67.0 | 25.5 | 28.6 | 99% | 89% |
| GNR | Argon | HN | clang 18.1 | 132 | 79.5 | 31.5 | 44.4 | 105% | 71% |
| GNR | Water | FN | gcc 14.2 | 159 | 92.0 | 50.0 | 66.1 | 98% | 76% |
| GNR | Water | HN | clang 18.1 | 208 | 96.5 | 59.5 | 79.5 | 112% | 75% |
| Zen5c | Argon | FN | aocc 5.1.0 | 88 | 61.0 | 16.0 | 21.9 | 76% | 73% |
| Zen5c | Argon | HN | icx 2025.3 | 132 | 73.0 | 20.0 | 34.8 | 86% | 57% |
| Zen5c | Water | FN | icx 2025.3 | 157 | 92.0 | 40.0 | 53.3 | 84% | 75% |
| Zen5c | Water | HN | gcc 15.2 | 204 | 109.0 | 40.5 | 66.1 | 104% | 61% |
| GRACE | Argon | FN | clang 20.1.3 | 91 | 56.0 | 14.5 | 20.7 | 107% | 70% |
| GRACE | Argon | HN | clang 20.1.3 | 125 | 58.0 | 18.8 | 30.0 | 105% | 63% |
| GRACE | Water | FN | clang 20.1.3 | 175 | 75.0 | 36.2 | 51.8 | 110% | 70% |
| GRACE | Water | HN | gcc 12.2 | 213 | 86.0 | 39.2 | 58.1 | 137% | 67% |

How firm the "window-bound" label is:
- **GNR:** the measurements fit one capacity (221-253 instructions in flight with all of n,
  model 98-112%), but which resource it is remains open (section 1); the benchmark alone does
  not explain the fit, since its reading (vector instructions only) gives 58-77%.
- **Zen5c, GRACE:** a hypothesis. On Zen5c the model leaves a gap: for Argon FN both the
  port bound (16.0) and T_win (16.7) are 24% below the measured 21.9, so part of the time is
  unexplained, and estimates that end at the port bound (4.2) may be optimistic there.
  The capacity depends on the filler mix, and the mix (f = 96) was chosen with the kernels
  in view, so the agreement is partly circular. What is
  independent: the port bound is 57-75% of the measured time, memory and control flow are
  excluded (stub, below), and the measured time lies between the port bound and T_CP. The SMT
  test (4.6) and the per-resource benchmark (5.2) are the checks.

Likely also window-bound (scalar, not Cluster Pair): GRACE Water Verlet Lists, auto-vectorized
(FN gcc 12.2, HN clang 20.1.3): the per-neighbor chain converts to double precision for
`sqrt` and `div` (`fcvt > fsqrt > fdiv > fcvt`, 43 of 72 cycles of the chain on FN); model
77-80%.

Not window-bound: all Copper Lattice kernels and all vectorized Verlet-list kernels (gathers
and scatters bound them), and the scalar Verlet-list kernels on GRACE (branch mispredictions).

Excluded causes (paper repo, `modeling/stub/`): with the stub driver (all atoms share the same
neighbors, data in L1) the cluster-pair kernels run within 5% of the real runs on GNR and
GRACE, and random neighbor counts (unpredictable inner-loop exit) add at most 2%.

Note on T_CP: the per-instruction CP column of the OSACA report sums to OSACA's total for all
cases except Zen5c Argon HN (69 vs 73) and Water HN (101 vs 109). The totals are used here.

## 3. Anatomy of the critical path

GNR, Argon, CP/FN (OSACA, cumulative cycles):

```
movslq   (j-cluster index)        6     <- neighbor-list load
leaq/shlq (address)               8
vbroadcastf64x4 (x_j, y_j, z_j)  16     <- j-coordinates, depends on the index
vsubps, vmulps, 2x vfmadd (r^2)  31
vmaxps (r^2 clamp)               35
vrcp14ps + Newton step           48.5   (rcp14 6, fnmadd 4, mul 3.5; --accurate-recip)
3x vmulps, vfmsub, vmulps (force) 63
vfmadd (accumulate f_i)          67
```

GRACE Argon CP/FN: `ldrsw > smaddl > ld1w` (12) > r^2 (27) > `fdivr` (10, exact 1/r^2) >
`sel` > force (56). Water adds the Coulomb/Ewald terms (T_CP 92-109 on x86, 75-86 on GRACE).

The address chain *index load -> j-coordinate load* is a fifth to a third of T_CP: 24% (GNR
FN), 36% (GNR HN), 17-27% (GNR Water), 18-32% (Zen5c), 16-22% (GRACE). It does not depend on
the previous iteration, but it is at the head of every iteration.

## 4. Strategies

Estimates assume T = max(port bound, meas * T_CP' / T_CP): the measured window behavior scaled
by the shortened chain. They are upper bounds: extra instructions (register copies, spills)
are not counted, and the model itself carries the per-CPU error of section 1.

### 4.1 Free experiments: existing switches

These need no code changes and should run first; each one measures one term.

| Switch | What it removes | Expected effect (window model) |
|---|---|---|
| no `--accurate-recip` | x86: the Newton step after `vrcp14ps` (and `vrsqrt14ps` in Water), -7.5 cycles of T_CP, 2-4 instructions | about -10% on x86 window-bound kernels; no change on GRACE (exact division either way). Costs precision: 12-14-bit reciprocals; the accurate variant is what makes the forces comparable with GROMACS |
| `CLUSTER_RSQ_CLAMP=false` (build) | `vmaxps`/`fmax`: -2 to -4 cycles of T_CP, 2 instructions | -3 to -6% |
| `--no-prefetch` | `prefetchAhead`: index load for k+3, address, 4-7 prefetches per iteration (data are in L1, so the prefetches do not help) | count C (all of n, section 1): -4 to -7%; count B (prefetches excluded): about 0. **Tells B from C, i.e. whether prefetches occupy the window**: a measurable gain supports C; no gain is consistent with B (and with a load-buffer limit, if the removed index load of k+3 is negligible next to the 14-70 other memory references) |

Note on the clamp: padding atoms sit at the same point, so padding-padding pairs give r = 0 in
any cluster pair, not only on the diagonal. They are masked afterwards, so removing the clamp
only matters for real atoms closer than sqrt(MIN_DISTANCE_SQ).

### 4.2 Software-pipeline the j-loop (most promising code change)

Load the index and the coordinates of j-cluster k+1 (or k+2) while computing j-cluster k
(rotate the registers at the end of the iteration). The arithmetic of iteration k then starts
on data already in registers, and the address chain leaves the per-iteration T_CP. Compilers
do not do this for these loops. `prefetchAhead` already loads the index of k+3; the pipelined
loop can reuse that load.

| CPU | Case | T_CP -> T_CP' | Estimated cycles per iteration | Gain |
|---|---|---|---|---|
| GNR | Argon FN | 67 -> 51 | 28.6 -> 25.5 (port bound) | -11% |
| GNR | Argon HN | 79.5 -> 50.5 | 44.4 -> 31.5 (port bound) | -29% |
| GNR | Water FN | 92 -> 76 | 66.1 -> 54.6 | -17% |
| GNR | Water HN | 96.5 -> 70.5 | 79.5 -> 59.5 (port bound) | -25% |
| Zen5c | Argon FN | 61 -> 44 | 21.9 -> 16.0 (port bound) | -27% |
| Zen5c | Argon HN | 73 -> 50 | 34.8 -> 23.9 | -32% |
| Zen5c | Water FN | 92 -> 75 | 53.3 -> 43.4 | -18% |
| Zen5c | Water HN | 109 -> 88 | 66.1 -> 53.4 | -19% |
| GRACE | Argon FN | 56 -> 44 | 20.7 -> 16.3 | -21% |
| GRACE | Argon HN | 58 -> 45 | 30.0 -> 23.3 | -22% |
| GRACE | Water FN | 75 -> 63 | 51.8 -> 43.5 | -16% |
| GRACE | Water HN | 86 -> 72 | 58.1 -> 48.6 | -16% |

Costs: one more set of live registers for the next j-cluster (coordinates: 3 vectors, plus
the type/id data). On x86, where the loops already reload 6-7 (Argon) and 26-42 (Water) values
from the stack, this will likely add reloads, which count against n (on GNR they are vector
loads, i.e. in the binding resource). Argon on x86 and all of GRACE (no reloads) are the
safest candidates; Water on x86 may lose part of the gain. The Zen5c and GRACE estimates rest
on the window hypothesis of section 2. The HN gains are larger because their index arithmetic
is longer.

### 4.3 Shorten the arithmetic chain

- **Reassociate the force:** `F = 48 eps sr6 (sr6 - 0.5) sr2`. Computing `48 eps sr2` in
  parallel with `sr6` removes one dependent multiply (3-3.5 cycles, ~5%).
- **HN j-force update:** `decrementJForces` (`force_lj_2xnn.c:123`) reduces the rows
  (`rowsSum`) before the load-subtract-store of f_j. This chain is probably part of the 3-13
  extra cycles of HN T_CP over FN; a different reduction order (or reducing the rows later,
  outside the critical path) is worth checking in OSACA first.
- **GRACE `fdivr` (latency 7-10):** an `frecpe` + Newton sequence is about as long; control
  experiment only.
- **GRACE Water VL (scalar):** compute in single precision (no `fcvt` to double around
  `fsqrt`/`fdiv`): removes most of the 43-cycle head of the chain.

### 4.4 Reduce the instructions per iteration (n)

- **Padding-validity masks** (`pair_rows.h:210-214`): per iteration and row, `id == -1`
  compares, `knot`, `kand` for i and j. They write mask registers; whether those share the
  binding resource is unknown (add a k-register filler to experiment 5.2), so the gain on GNR
  is unknown. Placing padding atoms far away (as GROMACS does) lets
  the cutoff test exclude them, so the masks disappear. `valid_i` is loop-invariant and can at
  least be hoisted out of the j-loop.
- **Stack reloads on x86:** 6-7 per iteration in Argon, 26-42 in Water (about 20% of n in
  Water). Lower register pressure (fewer live i-values, recomputing cheap constants, hoisting
  `valid_i` frees a mask register) reduces n. GRACE (2 i-rows, 32 SVE registers) has none
  (one in Water HN).
- **Prefetches:** see 4.1 (`--no-prefetch`).
- **Half lists:** HN adds the j-force update and longer index arithmetic, +35-50 instructions
  and +3-13 cycles of T_CP. HN is still faster per i-cluster (half the j-clusters), but its
  window penalty is larger (port/meas 57-71% vs 70-89% for FN).

The masked/unmasked split already exists (`force_lj_2xnn.c:169` masked, `:201` unmasked): the
diagonal masks are loaded only in the masked loop and the exclusion masks are skipped in the
unmasked one. What remains in the unmasked loop is the clamp (4.1) and the validity masks.

### 4.5 Unrolling factor (UNROLL_I / UNROLL_J, cluster geometry)

Under the window bound, reducing the unrolling has no first-order benefit:
- With M i-rows per j-cluster, an iteration has about n_j + M * n_pair instructions (n_j:
  index, j-loads, masks, prefetch; n_pair: arithmetic per i-row), and the chains of the rows
  are independent, so T_CP does not grow with M. Time per pair ~ (n_j / M + n_pair) * T_CP /
  N_win: a smaller M spends the j-overhead on fewer pairs (slightly worse).
- It helps only indirectly, if fewer live i-rows remove the x86 stack reloads (Water: up to
  20% of n), or if the cluster geometry changes the number of pairs computed outside the
  cutoff (which changes the work too).
- Larger M amortizes n_j better, as long as it does not cause reloads.

Expected (a guess): within +/-5% for Argon, possibly 10-15% for Water on x86 if the reloads
disappear. The **4xN layout** (`force_lj_4xn.c`, AVX2 only on x86, `force.h:132`) keeps the
4x8 cluster geometry but uses 256-bit instructions, which changes the port bound and the
instructions per pair at once. It is a cheap, clean test of n per pair, but not of the
"fewer i-rows" argument of this section.

### 4.6 SMT as a test of the window hypothesis

GNR and Zen5c have two hardware threads per core. Whether the binding resource is shared or
split per thread, the total in flight per core stays N_win, so the window model predicts **no
throughput gain** from a second thread. Running 1 vs 2 threads on one physical core is
therefore a test of the hypothesis: no gain supports it; a clear gain means something else
(pure latency without a capacity limit, branches) limits the kernel. Most useful on Zen5c,
where the window label is least firm.

## 5. Experiments

1. **Baseline:** for each case in section 2, LIKWID marker around the force region (FLOPS group,
   core cycles), single core pinned, best of three; cycles per j-cluster =
   cycles / calls / (i-clusters * j-clusters per i-cluster). Record the variant
   (`--accurate-recip`, `CLUSTER_RSQ_CLAMP`, prefetch) with every result.
2. **Window resources:** extend `insbench/window.py` with load fillers (vector and
   scalar, independent), store fillers, and mask (k-register) fillers, to get N_r per resource
   and turn the bound into max over r of n_r * T_CP / N_r. This settles whether the GNR kernels'
   integer/load instructions count (section 1), and so which free switches should matter.
3. **Existing switches (4.1):** no `--accurate-recip` (x86), `CLUSTER_RSQ_CLAMP=false`,
   `--no-prefetch`; one at a time, then combined. Compare each change with the change of
   n * T_CP predicted from the new disassembly (`model.py` in the paper repo).
4. **Software pipelining (4.2):** hand-modify the unmasked loop of `force_lj_2xnn` (AVX-512)
   and `force_lj_2xn` (SVE), Argon HN on GNR first (expected -29%). Check T_CP' in OSACA and the
   number of added reloads before measuring.
5. **Chain and n (4.3, 4.4):** reassociated force, HN reduction order, padding atoms far away
   instead of validity masks, hoisted `valid_i`.
6. **Layout (4.5):** 4xN vs 2xNN on GNR and Zen5c, Argon and Water.
7. **SMT (4.6):** 1 vs 2 threads on one physical core, GNR and Zen5c.
