# Window-bound force kernels: cases and optimization ideas

Notes for later experiments (2026-12-01, revised after review; Zen5c measurements in
section 6). Source of all numbers: the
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
- **Zen5c, kernels (measured 2026-12-01, section 6):** the dispatch-stall counters name the
  resource. Dispatch stops because the **FP scheduler** is full in 44-55% of the cycles, and
  because the ROB is full in under 1.5%. The binding count on Zen5c is therefore the vector
  instructions *waiting* for operands (time from dispatch to issue), not all of n and not
  the instructions in flight. This fits the benchmark: ready vector multiplies leave the
  scheduler at once (vready capacity grows with f), and integer instructions use other queues.
  It also explains why `--no-prefetch` removes 13-23% of the instructions with almost no
  speedup on Zen5c (count C is ruled out there), and why moving work off the chain helps even
  when it adds instructions (section 6.3).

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
- **Zen5c:** confirmed as a window limit by the stall counters (section 6.1), but the window
  is the FP scheduler, so n * T_CP / N_win with all of n is the wrong count there (the
  pipelined kernels run 5-16% faster with 5-23% more instructions).
- **Zen5c (before the counters), GRACE:** a hypothesis. On Zen5c the model leaves a gap: for Argon FN both the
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

**Zen5c, measured (6.2):** `--no-accurate-recip --no-prefetch` together give only -4 to -6.5%
on the baseline kernels, although they remove 17-28% of the instructions; `--no-prefetch`
alone removes 13-23% of the instructions with almost no speedup. The clamp is worth 2-4%
once the loop is pipelined. On Zen5c the prefetches do not occupy the binding resource.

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

**Zen5c, measured (6.3):** with the other changes of section 6 the gain is -5 to -12% (clamp
on) and -6.6 to -15.5% (clamp off), i.e. a third to two thirds of the estimate. HN gains more
than FN, as predicted. Two lessons from the implementation:
- **Distance 1 changes nothing.** Loading j-cluster k+1 at the end of iteration k gives the
  same dynamic instruction stream as loading it at the start of iteration k+1, so the
  out-of-order core sees no difference. The index has to be loaded **two** iterations ahead
  and the coordinates **one** ahead.
- The estimate scales the measured time by T_CP'/T_CP, as if all of n counted. On Zen5c only
  the waiting vector instructions count, and the chain from r^2 to the force still keeps
  most of them waiting, so the estimate is too optimistic there.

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

**Zen5c, measured (6.3, 6.4):** the reassociated force gives nothing, because `-ffast-math`
reassociates it back (clang already computes r^-8 in parallel). Moving the HN j-force update
(and the scaling of the force by the distance) one iteration later, out of the chain of the
current j-cluster, helps HN. A shorter Ewald correction (Estrin form of the denominator,
no masking before the correction) helps Water.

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

**Zen5c, measured (6.3):** the j-validity mask was dropped from the unmasked loops (padding
j-atoms sit at `CLUSTER_PAD_COORD` and fail the cutoff test); `valid_i` stays. Part of the
final gain; on its own it is small, as expected when n is not the binding count.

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

**Zen5c, measured (6.4):** the AVX2 4xN kernel is 1.6-2.2x slower than 2xNN. Unrolling the
j-loop by 2 helped only the gcc build.

### 4.6 SMT as a test of the window hypothesis

GNR and Zen5c have two hardware threads per core. Whether the binding resource is shared or
split per thread, the total in flight per core stays N_win, so the window model predicts **no
throughput gain** from a second thread. Running 1 vs 2 threads on one physical core is
therefore a test of the hypothesis: no gain supports it; a clear gain means something else
(pure latency without a capacity limit, branches) limits the kernel. Most useful on Zen5c,
where the window label is least firm.

Not possible on the Helma Zen5c nodes (SMT is off). The stall counters of section 6.1 answer
the question there instead.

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

Status (2026-12-01): 1, 3, 4, 5 and 6 done on Zen5c (section 6); 7 not possible there (SMT
off). Open: 2, everything on GNR and GRACE, and the SVE version of 4.

## 6. Zen5c results (2026-12-01)

Helma, AMD EPYC 9965 (Zen5c, 2 x 192 cores, SMT off, 16 cores per L3, 4 NUMA domains per
socket). The four Zen5c cases of section 2 with the same inputs, compilers and kernels
(2xNN, AVX-512, single precision, `ENABLE_OPENMP=false`, `ENABLE_LIKWID=true`). The kept
code changes are in commit fae62e5. Scripts, raw data and every tried variant (as
`all_experiments.patch`) are in `$WORK/window_opt/`.

Timing: `likwid-perfctr -C <core> -g FLOPS_SP -m`, region `force`, one pinned core, best of 5,
cycles per j-cluster = force-region cycles / j-cluster iterations of all calls. Concurrent
runs were placed on different NUMA domains (core 48 k), because the Water neighbor list does
not fit into one L3 and runs sharing an L3 disturb each other. The baselines reproduce the
paper within 2% (21.8 / 35.1 / 52.1 / 66.0 cycles per j-cluster).

### 6.1 Which resource binds: dispatch-stall counters

What is measured is not the pressure (average occupancy) of a buffer, but how often each
buffer was **full enough to stop dispatch**. Zen5 counts, per back-end resource, the cycles in
which dispatch was blocked because that resource had no free entry:

| LIKWID event | AMD event / mask | Resource |
|---|---|---|
| `DISPATCH_RESOURCE_STALL_CYCLES_1_FP_SCHEDULER` | 0xAE / 0x40 | FP scheduler |
| `DISPATCH_RESOURCE_STALL_CYCLES_2_RETIRE_TOKEN_STALL` | 0xAF / 0x20 | ROB (retire tokens are ROB entries) |
| `DISPATCH_RESOURCE_STALL_CYCLES_1_INT_REGFILE` | 0xAE / 0x01 | integer register file |
| `DISPATCH_RESOURCE_STALL_CYCLES_1_LOAD_QUEUE` / `_STORE_QUEUE` | 0xAE / 0x02, 0x04 | load / store queue |
| `DISPATCH_RESOURCE_STALL_CYCLES_2_AL_TOKEN_STALL` / `_AG_TOKEN_STALL` | 0xAF / 0x01, 0x02 | integer ALU / AGU schedulers |
| `DISPATCH_STALLS_PER_SLOT_FRONTEND` / `_BACKEND` | 0x1A0 | empty dispatch slots per cycle, by cause |

Each count is divided by `ACTUAL_CPU_CLOCK` (core cycles, fixed counter): "FP scheduler 44%"
means that in 44% of the core cycles dispatch stopped because the FP scheduler was full. The
slot counts are divided by 8 x cycles (8 dispatch slots per cycle).

How it was run (`$WORK/window_opt/stall.sh`): the binary under `likwid-perfctr` with a custom
event string, the `force` marker region (only the force kernel is counted), one thread pinned
to one core, the same inputs as the timing runs. Zen5 has 6 programmable counters, so each case
runs twice with two event sets:

```
likwid-perfctr -C <core> -m -g "ACTUAL_CPU_CLOCK:FIXC1,
  DISPATCH_RESOURCE_STALL_CYCLES_1_FP_SCHEDULER:PMC0,
  DISPATCH_RESOURCE_STALL_CYCLES_2_RETIRE_TOKEN_STALL:PMC1,
  DISPATCH_RESOURCE_STALL_CYCLES_1_INT_REGFILE:PMC2,
  DISPATCH_RESOURCE_STALL_CYCLES_1_LOAD_QUEUE:PMC3,
  DISPATCH_RESOURCE_STALL_CYCLES_1_STORE_QUEUE:PMC4,
  FP_DISPATCH_FAULTS_YMM_FILL:PMC5" ./md <args>
likwid-perfctr -C <core> -m -g "ACTUAL_CPU_CLOCK:FIXC1,
  DISPATCH_RESOURCE_STALL_CYCLES_2_AL_TOKEN_STALL:PMC0,
  DISPATCH_RESOURCE_STALL_CYCLES_2_AG_TOKEN_STALL:PMC1,
  ADDITIONAL_DISPATCH_RESOURCE_STALLS:PMC2,
  DISPATCH_STALLS_PER_SLOT_FRONTEND:PMC3,
  DISPATCH_STALLS_PER_SLOT_BACKEND:PMC4,
  FP_DISPATCH_FAULTS_YMM_SPILL:PMC5" ./md <args>
```

Results (% of core cycles; slots: % of dispatch slots). Integer register file, store queue,
ALU scheduler and the YMM fill/spill faults are 0.0% everywhere and left out.

| Case | Build | FP scheduler | ROB | Load queue | AGU sched. | Backend slots | Frontend slots |
|---|---|---|---|---|---|---|---|
| Argon FN, aocc | baseline | 43.7 | 1.2 | 0.0 | 0.0 | 47.7 | 0.7 |
| | pipelined | 23.4 | 16.2 | 0.0 | 0.0 | 40.9 | 0.7 |
| Argon HN, icx | baseline | 47.0 | 0.7 | 0.0 | 0.0 | 49.6 | 1.7 |
| | pipelined + deferred tail | 18.9 | 16.4 | 0.0 | 0.1 | 35.8 | 1.7 |
| | icx cliff (reassociated force) | 64.1 | 0.4 | 0.0 | 0.0 | 66.0 | 1.0 |
| Water FN, icx | baseline | 53.9 | 0.5 | 0.0 | 0.1 | 55.9 | 0.8 |
| | best development build | 44.4 | 2.3 | 0.1 | 0.1 | 49.8 | 1.2 |
| | icx cliff (deferred j-update) | 68.6 | 1.1 | 0.0 | 0.0 | 70.8 | 0.5 |
| Water HN, gcc | baseline | 54.7 | 1.3 | 0.1 | 0.1 | 58.3 | 1.8 |
| | pipelined + deferred tail + fast Ewald | 41.3 | 2.8 | 0.3 | 0.1 | 47.4 | 2.2 |

The "pipelined" rows are development builds with the same changes as section 6.3 (macro
variants of `all_experiments.patch`), not the exact final code.

Reading:
- The FP scheduler is the binding resource of all four baselines (44-55% of the cycles); the
  ROB is full in under 1.5%, loads, stores, integer queues and the frontend are negligible.
  The FP scheduler plus the ROB account for nearly all backend-stalled dispatch slots.
- The counters move with every change in the expected direction: down with pipelining (and
  the ROB rises to 16% in Argon, so the limit is now shared by two resources), up in the icx
  slowdowns (64-69% with almost the same instruction count).
- An entry of the FP scheduler is occupied from dispatch to issue, i.e. while the vector
  instruction **waits** for its operands. So the window count on Zen5c is the sum over vector
  instructions of their waiting time, which depends on where in the chain they sit, not only
  on how many there are. This is why removing instructions that do not wait (prefetches, the
  Newton step) gives little, and moving the head of the chain one iteration earlier gives most.

Limits of the method:
- **Fullness, not occupancy.** The counters say which resource ran out first when dispatch
  stopped, which decides the bottleneck, but not the average number of entries in use. The
  capacity of the FP scheduler and how many entries a loop keeps busy still need a window
  benchmark whose fillers are vector instructions that wait on the chain (experiment 5.2).
- **Incomplete list.** LIKWID has no event for a full vector register file, so it is not
  measured. The FP-scheduler event may include the non-scheduling queue in front of the FP
  scheduler; the AMD documentation does not separate them.
- **Overlap.** Several resources can be full in the same cycle, so the percentages are not a
  breakdown and need not add up to the backend-stalled share.
- **One run per event set** (not best of 5). The baseline cycle counts agree with the timed
  runs within about 1%, small next to the differences used here (44-55% vs < 1.5%).

### 6.2 Existing switches

Cycles per j-cluster, change vs the baseline (accurate reciprocal, prefetch on, clamp on):

| Build | Argon FN aocc | Argon HN icx | Water FN icx | Water HN gcc |
|---|---|---|---|---|
| baseline | 21.76 | 35.06 | 52.08 | 66.01 |
| baseline, `--no-accurate-recip --no-prefetch` | 20.34 (-6.5%) | 33.65 (-4.0%) | 48.91 (-6.1%) | 62.45 (-5.4%) |
| instructions removed by the two switches | -28% | -25% | -20% | -17% |

`--no-prefetch` alone removes 13-23% of the instructions with almost no speedup: on Zen5c the
prefetches do not occupy the binding resource (count C of section 1 is ruled out there).

### 6.3 Code changes that worked (kept)

All in the unmasked loops of `force_lj_2xnn.c` (AVX-512 2xNN), except the Ewald change, which
is in `coulomb.h` / `pair_rows.h` and affects every kernel using it:

1. **Software pipelining of the j-loads** (`JPipe` helpers). The neighbor index is loaded two
   iterations ahead and the j-coordinates one iteration ahead; charges, types and ids of the
   current j-cluster are loaded at the start of its iteration. The address chain (index load,
   address, coordinate load) leaves the per-iteration chain.
2. **Deferred tail.** `pairForcesUnscaled()` returns the distances and force/r; multiplying
   them (`scalePairForces()`), the i-force accumulation and (HN) the j-force update of
   j-cluster k are done in iteration k+1, after the new j-cluster has started. A zeroed
   dummy j-force buffer handles the first iteration and non-local j-clusters; the last one is
   finished after the loop. The other kernels call `pairForces()`, which does both at once.
3. **No j-validity mask in the unmasked loops.** Padding j-atoms sit at `CLUSTER_PAD_COORD`
   and fail the cutoff test; `valid_i` stays.
4. **Shorter Ewald chain (Water).** The Estrin form of the denominator polynomial of
   `pmeForceCorrectionSimd` (two dependent FMAs after z^4 instead of three), and the Coulomb
   force is computed from the unmasked beta^2 r^2 and masked once at the end.

Result (best of 5, change vs the baseline above; instructions in brackets):

| Build | Argon FN aocc | Argon HN icx | Water FN icx | Water HN gcc |
|---|---|---|---|---|
| final, clamp on (default) | 20.69 (-4.9%) [+23%] | 30.81 (-12.1%) [+10%] | 48.83 (-6.2%) [+15%] | 58.38 (-11.6%) [+7%] |
| final, `CLUSTER_RSQ_CLAMP=false` | 20.33 (-6.6%) [+20%] | 29.74 (-15.2%) [+8%] | 48.89 (-6.1%) [+13%] | 55.78 (-15.5%) [+5%] |
| final, clamp off, `--no-accurate-recip --no-prefetch` | 18.50 (-15.0%) | 27.87 (-20.5%) | 47.00 (-9.8%) | 53.83 (-18.5%) |
| estimate of 4.2 (pipelining only) | -27% | -32% | -18% | -19% |

- The kernels are faster with **more** instructions: on Zen5c, n is not the right count.
- HN gains more than FN (the deferred j-force update and the longer HN index chain).
- The estimate of 4.2 is 2-5x too optimistic: it assumes that all of n occupies the window, so
  that shortening T_CP shortens every instruction's stay. Only the waiting vector instructions
  count, and the chain from r^2 to the force still keeps most of them waiting.
- On top of the code changes (clamp off), the switches of 6.2 give -9.0% (Argon FN), -6.3%
  (Argon HN), -3.9% (Water FN) and -3.5% (Water HN), about as much as on the baseline.

Correctness: forces from `--dump-forces` agree with the baseline within 3e-7 (relative), up
to 1.9e-6 with gcc and the clamp off. The AVX2 4xN kernel (which uses the shared
`pairForces()` and Ewald code) was checked too. The final-state thermo output was not used:
it is stale in cluster-pair builds (known bug).

### 6.4 What did not work

| Change | Result | Why |
|---|---|---|
| Pipelining with distance 1 (load k+1 at the end of iteration k) | no change | same dynamic instruction stream as loading it at the start of k+1 |
| Reassociated LJ force (4.3), FMS form, compiler barriers ("launder") | no change, or icx cliffs | `-ffast-math` reassociates back; clang already computes r^-8 in parallel |
| Exact division (`vdivps`) instead of `vrcp14ps` + Newton | +11% | long-latency op at the head of the chain |
| Unrolling the j-loop by 2 | helps only gcc | not investigated |
| AVX2 4xN layout (4.5) | 1.6-2.2x slower | half the work per instruction, same chain |

**icx cliffs.** Several single changes made the icx builds 30-47% slower, reproducibly, with
nearly the same instruction count; the FP-scheduler stalls rise to 64-69% (6.1). The order in
which icx schedules the loop decides how long the vector instructions wait. Single-change
results with icx are therefore unreliable; check them with the stall counters.

### 6.5 Consequences for the model

- On Zen5c the window is the FP scheduler: the bound should count the vector instructions
  that wait (time from dispatch to issue), n_FP,wait, against the FP-scheduler capacity, not
  all of n against one N_win. Instructions that issue at once (prefetches, address arithmetic,
  integer ops) do not count.
- The vready capacity at f = 96 used in the paper model (322 on Zen5c) mixes waiting and
  ready instructions; a filler of vector instructions that wait on the chain gives the
  capacity that matches the kernels (experiment 5.2).
- Instruction order matters, not only counts: two loops with the same n and T_CP can occupy
  the FP scheduler differently (icx cliffs). A per-instruction estimate (sum over vector
  instructions of the cycles from dispatch to their operands being ready, e.g. from the OSACA
  dependency graph) is the natural next step.
- After pipelining, the ROB also stalls dispatch (16% in Argon), so the bound becomes the
  maximum over two resources, as section 1 anticipated (max over r of n_r * T_CP / N_r).
