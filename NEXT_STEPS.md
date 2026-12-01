# In-core models: status and next steps (2026-11-30)

## Results of 2026-11-30 (testcluster: GNR, GRACE)

- **Step 1 (stub, `stub/analyze_stub.py`):** the `fix` stub (j data in L1) runs as slow as the
  real run (within ~5%) for all Cluster Pair kernels and for Copper VL on GNR; memory costs
  extra only for the Argon VL kernels (+17-38%). On GNR the `sum` model with L1 gather costs
  matches `fix` within 98-116%.
- **Step 2 (cache, `stub/analyze_cache.py`):** Argon VL needs 1.0-1.8 L1 refills per neighbor
  (mostly from L2), Copper VL 0.04-0.17.
- **Step 4 (`insbench/`):** GNR measured and added to the patched OSACA (`OSACA_AND_ASSEMBLY.md`
  section 3): GNR Argon CP FN 80 -> 89%, HN 65 -> 71%, Water CP HN 72 -> 75%. GRACE pending
  (job 160451), Zen5c to be run on Helma.
- **Step 3 (window):** in all gather-free loops, `n_insns * T_CP / measured` is nearly constant:
  220-250 instructions in flight on GNR, 190-245 on GRACE. The microbenchmark
  `insbench/window.py` (chain length m x independent fillers f) is queued (160450, 160451).
- **llvm-mca predictor (`tools/mca.py`, `models/mca_summary.json`):** GRACE 101-117% for the
  Cluster Pair, Water and VL-explicit Argon cases (window simulation: 160-entry reorder buffer
  full), GNR 89-113% for 9 of 12 cases, Zen5c unusable with `znver4` (an LLVM >= 19 with
  `znver5` is needed; downloading a release into $WORK was not permitted in the session).
- **CFD (control-flow divergence) sweep:** `stub_cases.py <arch> sweep`: fix runs over nn
  (constant trip count) and with varying trip counts (`-nnvar`, new stub option), BRANCH
  group; plus BRANCH counters of the real runs. Queued (160459 GNR, 160460 GRACE).
- **Gather overlap:** `insbench/gsbench.py` (gather/scatter alone, with R x FMA stream, with
  R x load stream) queued on GNR/GRACE (160454, 160455); Zen5c on Helma.
- **Open (user, 2026-11-30):** count gathers/scatters as port pressure (their FMA-port and load-port
  use measured in the FMA mix, total cost per pattern from gather-bench) instead of the separate
  `T_gs` term with its max/sum bracket.

- **Reference data (2026-11-30, later):** overlays now generated from uops.info / llvm-mca
  (`tools/refdb.py`); gather overlap measured (GNR: gathers barely overlap FMAs, not at all
  loads); GRACE sweep: control-flow cost of short loops < 1%. Paper text updated. Open: GNR
  sweep (160459), window benchmark analysis, Zen5c runs on Helma (insbench gsbench/window,
  stub), znver5 llvm-mca.

- **Refined analytic model (2026-11-30):** gathers in the port model (blocking on GNR),
  ordering rule for half-list force updates, window bound (GNR). GNR 9.8% mean deviation.
  Open: window bound for GRACE/Zen5c, Zen5c gather overlap, Water L1 misses, Copper table
  gather pattern (few distinct addresses in one line).

## Where the model stands

Per region of the hot loop, from the exact kernel objects of the paper runs (`README.md`,
`OSACA_AND_ASSEMBLY.md`):

| Value | Meaning | Source |
|---|---|---|
| `T_gs` | gather/scatter throughput | gather-bench, all forms incl. 8-lane (GNR, Zen5c) |
| `T_fp` | port throughput of the other instructions | OSACA, gathers removed |
| `T_LCD` | loop-carried dependency | OSACA |
| `T_br` | `T_fp + p_out * C_mis` (scalar GRACE HN VL only) | static `p_out`, measured `C_mis` |
| `T_CP` | critical path of one iteration (no overlap of iterations) | OSACA |

Predictions: `max` (everything overlaps), `sum` (gathers do not overlap the rest), `CP`
(iterations do not overlap). Results at the paper's sizes:

- Gather-bound (16 configurations: vectorized VL, Copper CP): 46-87% (max) to 77-117% (sum).
- Gather-free (Argon CP, Water CP, scalar VL): measured always between `max(T_fp, T_LCD)`
  and `T_CP`; measured / `T_CP` = 1.1-2.6 "iterations in flight". GRACE is closest to `T_CP`
  (Water CP 1.1), the x86 Argon CP kernels sit at 1.6-2.2.
- Branch-bound scalar GRACE HN VL: 77-83% (Copper), 60-64% (Argon).

## Open questions

1. **Why do gather-free loops overlap only 1-2.6 iterations?** Two candidates:
   (a) the core's window (scheduler queues, ROB) fills up; (b) loads on the dependency
   chain miss L1, so the real chain is longer than OSACA's `T_CP` (OSACA and llvm-mca assume
   L1). The second system size rules out L2 vs. L3/memory (gather-free kernels change by
   -2.5% to +4%), but both sizes already miss L1.
2. **How much of `T_fp` and `T_CP` is missing?** OSACA counts 12-34 instructions per
   cluster-pair/Water loop as zero (no ports, no latency).
3. **Does the gather pattern range hold?** `T_gs` charges neighbor-coordinate gathers between
   the AoS and the one-line-per-lane cost; which end the real kernels sit at is not measured.
4. **Is the branch term right?** `p_out` matched the counters (0.31 vs 0.29 Copper), but the
   branch-free part of the scalar kernel (`T_fp`) has never been measured on its own.

## Step 1: best-case runs with MD-Bench's stubbed force driver

`src/{verletlist,clusterpair}/main-stub.c` (present in the paper's tree `fd34e33`) call the
same `computeForce` as the real binary on synthetic data: atoms and clusters contiguous in
memory, neighbor lists generated directly, no neighbor-list build, LIKWID `force` region,
both combination rules (per-atom `sqrt_epsilon`/`sigma3` and the 4-type table are set).
Built from the same make variables as a case, the stub links the same kernel objects, so it
runs the modeled loop on data placed where we choose:

| Pattern | Neighbor j of atom (cluster) i | What it gives |
|---|---|---|
| `-p fix` | the same `nn` atoms/clusters for every i | j data L1-resident: **best case** for the loads on the chain and for gathers |
| `-p seq` | i+1 ... i+nn, contiguous | streaming, prefetch-friendly; gathers of consecutive atoms (AoS pattern) |
| `-p rand` | random | gathers one line per lane; sweep `-na`/`-ni` for L1 -> L2 -> L3 -> memory |

Parameters to mimic the representative cases (neighbors per atom from `data/systems.json`):

| Kernel | Stub | `-nn` Copper | `-nn` Argon |
|---|---|---|---|
| VL (FN) | `verletlist` stub, `-na <atoms>` | 78 | 615 |
| CP x86 (4x8) | `clusterpair` stub, `-ni <i-clusters> -na 4` | 32 | 157 |
| CP GRACE (2x4) | `clusterpair` stub, `-ni <i-clusters> -na 2` | 41 | 231 |

Keep the neighbor list itself in L1 for the `fix` runs: atoms (or i-clusters) x `nn` x 4 B
below ~32 kB, e.g. VL Copper `-na 64`, VL Argon `-na 8`, CP `-ni 64`/`-ni 16`; use enough
steps (`-n`) for a stable force region. Default cluster-pair stub runs the unmasked loop
(the modeled one); `-m` selects the masked loop.

How to read the results (cycles per loop iteration, compared with the real run):

| Stub `fix` | Conclusion | Next |
|---|---|---|
| ~ `max(T_fp, T_LCD)` | the core reaches throughput with L1 data; the real-run gap is memory latency on the chain | `T_CP` with the measured load latency of the cache level the j data comes from (`rand` sweep gives it) |
| ~ real run | memory does not matter; the window limits overlap | Step 3 (window capacity) |
| in between | both | both |

Also from the same runs:
- Gather-bound kernels: `fix`/`seq` vs `rand` bound the real kernel between the AoS and the
  one-line-per-lane gather cost; checks the `T_gs` range (question 3).
- Scalar GRACE HN VL: the stub's cutoff is 10^6, so every pair is inside the cutoff and the
  branch never mispredicts; the stub measures `T_fp` alone, and real - stub should equal
  `p_out * C_mis` per neighbor (question 4).

Limitations of the stub (to handle before running):
- No half lists: `param->half_neigh = 0` is fixed and there is no `-half` option. HN needs
  a small change in both `main-stub.c` (parse `-half`; the generated lists are valid as half
  lists). Until then, FN only.
- No Water: the stub sets up LJ only (`FF_LJ`/`eam`), no Ewald, charges or exclusions.
- All positions lie within 10^-5 of each other (`x = i * 1e-5`): the force values are
  meaningless but the instruction stream is the same, except where a data-dependent branch
  or masking depends on distance (no masked-out lanes in the stub; see the branch point above).
- Verify before trusting: disassemble the stub binary's force function (`tools/disasm.py`)
  and diff the hot loop against `asm/<case>.s`.

Machines: Zen5c from Helma now; GNR and GRACE need the testcluster. One job per
architecture, about 1 h (6-8 kernels x 3 patterns x a few sizes, best of three).

## Step 2: cache counters on the real runs

Force region of the representative binaries, paper sizes, LIKWID groups `L2`/`L2CACHE`
(x86) and the L1D refill / L2D refill events on GRACE (`likwid/grace`). Per loop iteration:
how many loads miss L1, and whether the j-cluster loads on the chain are among them.
Cheap (one run per case and group); confirms Step 1 on the real data.

## Step 3: window capacity (only if Step 1 points at the core)

Microbenchmark per architecture in the style of Henry Wong's ROB measurement: two
independent long-latency operations separated by `n` filler instructions; the runtime jumps
when `n` exceeds the capacity of the structure the fillers occupy. Fillers: `nop` (ROB),
dependent SVE/AVX-512 FMAs (vector scheduler), integer adds, predicate/mask operations,
loads. Then the window bound per structure R (Little's law):
`T >= sum over the iteration's instructions of their residence time in R / C_R`
(ROB: about `N_insn * T_CP / C_ROB`; scheduler: the chain depth of each instruction, from
OSACA's dependency graph). The tightest bound gives the iterations in flight `k`, and
`T_lat = T_CP / k` becomes the fourth bound. Validate against measured / `T_CP` and llvm-mca.

## Step 4: complete the instruction databases

Measure the forms OSACA counts as zero (list in `OSACA_AND_ASSEMBLY.md`, section 5), at
least those in the cluster-pair loops: GRACE predicate `and/not`, `sel`, `fmax`, `fmad`,
`fcmgt`/`cmpeq` to a predicate, `fnmsb/fnmls`, `ldrsw`, `ld1rw`, scalar `fsqrt/fdiv` (d and
s); x86 `vbroadcastf64x4`, `vcmpltps`/`vpcmpneqd` into `k`, `kortest`, `vmovshdup`,
`prefetcht0`. Latency and throughput (ibench/asmbench-style loops, as for the SVE FP entries
already patched). Then rerun `tools/model.py`; `T_fp` and `T_CP` both change.

## Step 5: model and paper

- GNR Water VL-auto HN reaches only 42% even at `T_CP`: the modeled loop has no scatter, so
  the f_j update probably runs in another loop that is not modeled; find it in the profile.
- Paper: add `T_CP` to `fig:model-accuracy` (third marker per case); replace the GRACE
  sentences on the "prefetch address chain" and "spilled predicate registers" with the
  result of Steps 1-3; add the best-case (stub) bars if they clarify the gap.
- Keep the paper's model section to the three bounds plus `T_CP` until Step 3 is done.

## Order and dependencies

| Step | Needs | Machines | Unblocks |
|---|---|---|---|
| 1 stub best case | stub `-half` option for HN | Zen5c (Helma), GNR, GRACE (testcluster) | decides between 2/3 |
| 2 cache counters | nothing | all three | confirms 1 |
| 4 database | nothing | GRACE first, then x86 | correct `T_fp`, `T_CP` |
| 3 window capacity | 1 points at the core | all three | `T_lat` bound |
| 5 model and paper | 1-4 | none | final numbers |
