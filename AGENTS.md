# MD-Bench Agent Guide

This document provides essential information for agents working with the MD-Bench codebase, a molecular dynamics benchmarking tool.

## Project Overview

MD-Bench is a toolbox for performance engineering of short-range force calculation kernels used in molecular dynamics applications. It supports state-of-the-art algorithms from community codes like LAMMPS and GROMACS.

The codebase supports multiple optimization schemes:
- **verletlist**: Traditional Verlet neighbor list approach
- **clusterpair**: Modern cluster-pair approach based on GROMACS algorithms

The project supports both CPU and GPU implementations with various SIMD configurations.

## Code Structure

```
src/
├── clusterpair/     # Cluster-pair optimization scheme implementation
├── verletlist/     # Verlet list optimization scheme implementation
└── common/         # Shared utilities and common code
    └── simd/       # SIMD intrinsics for different architectures
```

Each optimization scheme has its own directory with similar file structures:
- `atom.*`: Atom data structures and management
- `force.*`: Force calculation kernels
- `neighbor.*`: Neighbor list construction
- `pbc.*`: Periodic boundary conditions
- `integrate.*`: Integration methods
- `main.*`: Main application entry points
- `main-stub.*`: Stub entry point for synthetic neighbor list benchmarking
- `stats.*`: Performance statistics
- `tracing.*`: Debug tracing functionality

## Build System

MD-Bench uses a sophisticated Make-based build system with automatic dependency generation.

### Essential Build Commands

```bash
# Build with default configuration
make

# Build with specific toolchain
make TOOLCHAIN=ICX

# Build with CUDA support (Nvidia)
make TOOLCHAIN=NVCC

# Build with HIP support (AMD); GPU_ARCH is required, no default
make TOOLCHAIN=HIPCC GPU_ARCH=gfx1030

# Clean build artifacts for current configuration
make clean

# Clean everything including binaries for all configurations
make cleanall

# Format source code
make format

# Generate assembly output
make asm

# Show compiler information
make info

# Path of the binary of a configuration (use it in scripts instead of building names)
make -s OPT_SCHEME=clusterpair COULOMB_RULE=ewald print-target
```

### Binary Naming

Binary names follow `MDBench-<OPT_TAG>-<TOOL_TAG>-<DATA_TYPE><TAG_SUFFIX>` (`make/options.mk`):
- `OPT_TAG`: `VL` or `CP-<CLUSTER_PAIR_KERNEL>`, `CP-ref` for the
  CPU reference kernel (`USE_REFERENCE_KERNEL`, forced by scalar `SIMD`)
- `TOOL_TAG`: `<TOOLCHAIN>-<SIMD>` (`SIMD` resolved, e.g. `X86_SCALAR` for `NONE`),
  only `<TOOLCHAIN>` for GPU builds
- `TAG_SUFFIX`: `[-<COULOMB_RULE>][-omp][-mpi]` (`-omp`/`-mpi` for
  `ENABLE_OPENMP`/`ENABLE_MPI`)

e.g. `MDBench-CP-auto-GCC-AVX512-DP-omp`. Options outside the name (data
layouts, tracers, `COMPUTE_STATS`, GPU options, ...) share the binary and build directory;
`$(BUILD_DIR)/config.stamp` records the compiler and all flags and every object depends
on it, so changing any option recompiles (no stale objects, the binary always matches its
last build). Use `PREFIX_DIR` to keep such builds side by side, and `make -s ...
print-target` in scripts instead of assembling names by hand.

### Configuration Options

Key configuration options in `config.mk`. `config.mk` holds only the options;
`make/options.mk` (included by the `Makefile` right after it) checks them and turns them
into `DEFINES` and the binary tag:

- `TOOLCHAIN`: Compiler toolchain (GCC/CLANG/ICC/ICX/NVCC/HIPCC)
- `OPT_SCHEME`: Algorithmic variant (verletlist/clusterpair)
- `SIMD`: instruction set, also selects the architecture (`ISA` is derived and may not be
  given): X86 `X86_SCALAR`/SSE/AVX/AVX_FMA/AVX2/AVX512, ARM `ARM_SCALAR`/NEON/SVE/SVE2;
  `NONE` = scalar for the build machine (`uname -m`); internally scalar is `SIMD=NONE`.
  `AVX` builds with `-march=x86-64-v2 -mavx` (no FMA), `AVX_FMA` adds `-mfma`; the
  cluster-pair and verlet-list SIMD kernels have no SSE version (make stops)
- `DATA_TYPE`: Precision (SP for single, DP for double)
- `ATOM_DATA_LAYOUT`: Data layout (AOS for array-of-structures, SOA for structure-of-arrays)
- `NBLIST_DATA_LAYOUT`: Neighbor-list data layout (auto/AOS/SOA); `auto` defaults to AOS for CPU, and for GPU to AOS with clusterpair and SOA with verletlist
- `COULOMB_RULE`: Electrostatics (`none`/`rf`/`ewald`/`ewald_table`), the plain LJ kernels of both schemes (CPU and GPU; `ewald_table` CPU only, `config.mk` rejects it for NVCC/HIPCC); adds `-<rule>` to the binary tag
- `ENABLE_MPI`: Enable MPI parallelization (`-mpi` in the binary name)
- `ENABLE_OPENMP`: Enable OpenMP parallelization (`-omp` in the binary name)
- `USE_REFERENCE_KERNEL`: cluster-pair C reference kernel (`CP-ref`); the verlet-list
  scheme does not use it
- `COMPUTE_STATS`: kernel statistics. The kernels have no counters: `computeStats()`
  (`src/*/stats.c`, called after each force call, its time excluded from the timers; with
  MPI `statsBarrier()` brackets it and the wait before it, `force_wait`, goes to REVERSE)
  replays the selected kernel's work on its lists (the entries it visits, M x N lanes per
  cluster pair, TPA lanes and warps on the GPU, compress/EAM passes, half-LJ rows, the
  scalar eight-shell ghost pass via `statsAddShell()`), output and MPI sums
  in `src/common/kernel_stats.c`; a new kernel needs its work model there, and its data per
  list entry and per i in `describeData()` (the data volume is computed from it). After each list
  build (`rebuilt` argument) `computeReuse()` measures the overlap of consecutive lists: for
  each j entry the i distance to the last list holding the same j (1 = previous i), the
  exact working set W(d), the ghost references and the index distance; resident data and
  flops per pair (`pairFlops()`) come from `describeData()`, the per-thread work from
  `computeBalance()` (static schedules only, the default one for the EAM loops);
  OpenMP/MPI balance print only with >1 thread/rank
- Former build options that are runtime options now: `LJ_COMB_RULE` -> `--lj-comb`,
  `ACCURATE_RECIPROCAL` -> `--accurate-recip`, `KERNEL_PREFETCH=false` -> `--no-prefetch`,
  `SORT_ATOMS` -> `--sort-every <n>`, `USE_SIMD_KERNEL`/`SIMD_COMPRESS` -> `--force-simd`,
  `USE_SIMD_NEIGHBOR` -> `--neighbor-simd`, `LJ_TABLE_INDEX` -> `--lj-table-index`,
  `GPU_J_SLICES` -> `--gpu-j-slices`, `USE_PINNED_MEMORY` -> `--no-pinned-memory`; `EXCLUSIONS` is inferred from the system
  (`molsize > 1`) and `ISA` from `SIMD`; make stops with a hint when any of them is set on
  the command line or in `config.mk`
- `GPU_ARCH`: Target GPU architecture for HIPCC (AMD) builds; **required, no default**. Common values: `gfx90a` (MI250X), `gfx940` (MI300A), `gfx942` (MI300X), `gfx1030` (RX 6800 XT)
- `CLUSTER_PAIR_KERNEL`: Kernel variant for the clusterpair scheme (auto/4xN/2xNN/2xN/gpusimple/supercluster)
- `CLUSTER_PIPELINE`: software pipeline of the j-loop of the SIMD 2xNN kernel (true/false, default true; see `jStep()` in `force_lj_2xnn.c`)
- `SIMD_RECIPROCAL`: form of 1/r^2 in the explicit-SIMD kernels (`default`/`nr`/`nr1`/`estimate`/`div`; single precision, AVX512/SVE/SVE2; see `config.mk` and `simd_math.h`)
- `ASM_SYNTAX`: Assembly syntax for generated `.s` files on X86 (`intel`/`att`), passed to the compiler as `-masm=`; ignored on ARM
- `ENABLE_LIKWID`: Enable LIKWID performance counter instrumentation

Example build commands:
```bash
# CPU build with AVX512 and double precision
make TOOLCHAIN=ICX SIMD=AVX512 DATA_TYPE=DP

# GPU build with CUDA
make TOOLCHAIN=NVCC

# Cluster-pair build with specific kernel
make TOOLCHAIN=ICX OPT_SCHEME=clusterpair CLUSTER_PAIR_KERNEL=4xN
```

## Key Implementation Patterns

### Data Types

The codebase uses precision-aware data types:
- `MD_FLOAT`: Configurable precision floating point (float/double)
- `MD_FLOAT3`: 3-component vector with configurable precision
- `MD_FLOAT4`: 4-component vector with configurable precision

### SIMD Architecture

SIMD operations are implemented through architecture-specific headers in `src/common/simd/`. The implementation automatically selects the appropriate SIMD width based on the configuration:
- Single precision: 2x vector width of double precision
- Double precision: Base vector width (2 for NEON, 4 for AVX2, 8 for AVX512)

Several SVE2 double-precision half-neighbor horizontal operations (`simd_real_load_h_dual`, `simd_real_load_h_duplicate`, `simd_real_h_decr3`, etc.) are not yet implemented and will abort at runtime if called.

### Kernel Variants

For cluster-pair implementation, several kernel variants are available:
- Reference kernel (scalar, 4x4 clusters whatever the SIMD width, like the GROMACS
  plain-C kernel; also the kernel of `SIMD=NONE` builds)
- SIMD 4xN kernel (`force_lj_4xn.c`, SIMD width 2, 4 or 8 reals)
- SIMD 2xNN kernel (`force_lj_2xnn.c`, SIMD width 8 or 16 reals)
- SIMD 2xN kernel (`force_lj_2xn.c`, SIMD width 2 or 4 reals, for narrow registers such as NEON/SVE; runs on x86 only with AVX2 double precision)

`force.h` stops the build with an `#error` for any other width.
- CUDA/HIP GPU kernel (`gpusimple`)
- CUDA/HIP super-cluster kernel

Both schemes also have a tabulated LJ kernel (`force_lj_table.c`): cubic
spline interpolation (GROMACS-style) over a precomputed force/energy table.
Verlet-list additionally has a CUDA GPU variant (`force_lj_table_cuda.cu`);
cluster-pair's tabulated LJ is CPU-only.

The cluster-pair kernel selection is controlled through build-time options and affects the generated binary name.

The verlet-list CPU kernels are all in every binary and selected at runtime
(`param->force_simd`/`param->neighbor_simd`, `SIMD_MODE_*` in `parameter.h`):
`--force-simd autovec` (default, plain C `force_lj.c`), `intrinsics` (`force_lj_simd.c`,
`*_simd`, or `*_simd_vla` on SVE/SVE2) or `intrinsics-compress` (`*_simd_compress`), and
`--neighbor-simd autovec|intrinsics` (`buildNeighborLists`/`buildNeighborListsSimd`). The
intrinsics code is compiled when the ISA has it (`HAVE_SIMD_FORCE`: AVX and up, NEON, SVE;
`HAVE_SIMD_NEIGHBOR`: AVX2 and up, NEON, SVE), otherwise selecting it is a runtime error.

Each scheme also builds a `-stub` binary variant (`main-stub.c`) for synthetic neighbor list benchmarking with configurable patterns (sequential, fixed, random).

### LJ Force Computation

Reference (scalar) force formula (`src/clusterpair/force_lj.c`,
`src/verletlist/force_lj.c`), applied when `rsq < cutforcesq`. The SIMD cluster-pair
kernels evaluate the same force as `(12*C12*r^-12 - 6*C6*r^-6) / r^2`, see below:
```c
MD_FLOAT sr2   = 1.0 / rsq;
MD_FLOAT sr6   = sr2 * sr2 * sr2 * sigma6;
MD_FLOAT force = 48.0 * sr6 * (sr6 - 0.5) * sr2 * epsilon;
```
Half neighbor-lists apply Newton's third law (each pair's force is added to
both atoms from a single computation).

Combination rules, a runtime option (`--lj-comb`, `param->lj_comb_rule`, default `matrix`;
`auto` is resolved by `resolveLJCombRule()` in `parameter.c` right after the atoms are
created: `single` when every type has the global epsilon/sigma, else `geometric`; an
explicit `single` with differing types is an error). Only the kernel variants (force
kernels and neighbor-list builds, see below) are compiled with `-DLJ_COMB_RULE`, all other
code reads the rule at runtime and must not use the macro. The type-pair tables
`atom->epsilon`/`sigma6` are the geometric combination of the per-type parameters for
every rule. The neighbor-list builds keep the per-type cut-off of the real codes
(`atom->cutneighsq[type_i * ntypes + type_j]` per pair, like LAMMPS) for geometric/full
and the global one for single (`src/common/parameter.h`):
- `LJ_COMB_SINGLE` (0): single atom type, broadcasts global epsilon/sigma — fastest, no per-type lookup
- `LJ_COMB_GEOM` (1): per-type geometric combination — `epsilon_ij = sqrt(eps_i*eps_j)`, `sigma6_ij = sigma3_i*sigma3_j`
- `LJ_COMB_MATRIX` (2): type-pair matrix lookup (gathers; the SIMD kernels read the `ljc6x6`/`ljc12x12` tables)

Cluster-pair kernel entry points (`force_lj.c` (reference), `force_lj_4xn.c`,
`force_lj_2xnn.c`, `force_lj_2xn.c`, `force_lj_cuda.cu` / `force_lj_cuda_sup.cu`):
`computeForceLJRef`,
`computeForceLJ4xnHalfNeigh`/`FullNeigh`, `computeForceLJ2xnnHalfNeigh`/`FullNeigh`,
`computeForceLJ2xnHalfNeigh`/`FullNeigh`, `computeForceLJCuda`, `computeForceLJCudaSup`.

### The SIMD cluster-pair kernels and their performance design

The CPU SIMD kernels live in `force_lj_4xn.c`, `force_lj_2xnn.c` and `force_lj_2xn.c`
(`computeForceLJ<kind>HalfNeigh`/`FullNeigh`); `force_lj.c` only has the scalar
reference kernel and the eight-shell ghost routine. The pair math is shared and written
once in `pair_rows.h` (`pairForces()`): a kernel keeps the i-cluster in "rows"
(`IRows`: broadcast atoms for 4xN/2xN, atom pairs in the register halves for 2xNN), loads
the j-cluster (`JData`) and only differs in how it loads, in the diagonal mask table and
in how it reduces forces. `kernel_math.h` pulls in the reciprocal/rsqrt helpers of `src/common/simd_math.h`
(`ACCURATE_RECIPROCAL` selects Newton-Raphson refinement).

Kernel variants (`src/common/kernel_variant.h`): a kernel file is a template on the macros
`LJ_COMB_RULE`, `ACCURATE_RECIPROCAL`, `KERNEL_NO_PREFETCH` and `KERNEL_EXCLUSIONS`; the
`Makefile` never compiles it on its own but once per variant (`TEMPLATE_FILES`,
`VARIANTS_<file>`, objects `<file>.<variant>.o` such as `force_lj_4xn.geom-accurate-excl.o`,
one static pattern rule adds the `VARIANT_FLAGS_<option>` of the variant).
`RULE_VARIANT_NAME()`/`VARIANT_NAME()` give the functions of each variant their own names
(e.g. `computeForceLJ4xnHalfNeighGeomAccurateExcl`), the `SELECT_*_VARIANT` macros in
`initForce()` and `CALL_RULE_VARIANT` pick one. Variants per template file:
- cluster-pair SIMD kernels (`force_lj_4xn/2xnn/2xn.c`; only the selected shape has code):
  rule x `--accurate-recip` x `--no-prefetch` x exclusions (24)
- cluster-pair `force_lj.c` (reference kernel, eight-shell ghost routine
  `computeForceGhostShell<Rule>`), `neighbor_build.c` (the list build
  `buildNeighborCPU<Rule>`): per rule
- `force_lj_table.c` of both schemes: rule x `--lj-table-index` (`LJ_TABLE_RSQ`, suffix
  `Rsq`, `TABLE_VARIANT_NAME`); the GPU table kernel has a `bool RSQ` template parameter
- verlet-list `force_lj.c`: rule x exclusions; `force_lj_simd.c` (empty without a SIMD
  header, `HAVE_SIMD_FORCE` in `force.h`): rule x `--accurate-recip`; `force_eam.c`,
  `neighbor_build.c` (`buildNeighborLists<Rule>`, `buildNeighborListsSimd<Rule>` with
  `HAVE_SIMD_NEIGHBOR` in `neighbor_internal.h`, `neighborGhost<Rule>`): per rule
The neighbor templates hold the original code with its `#if LJ_COMB_RULE` blocks; the
state they share with `neighbor.c` is declared in `neighbor_internal.h` of each scheme.
The prune kernels have no rule dependence and are compiled once. The GPU kernels use C++
templates instead (`template <int RULE, bool ENERGY, bool EXCL, bool ACCURATE>`, `if constexpr` on RULE,
ACCURATE = `--accurate-recip` selecting IEEE or fast 1/x and rsqrt in `pairForceScalarAcc()`,
the launch picks the instantiation with `SELECT_GPU_KERNEL` of
`src/common/kernel_select_gpu.h`; the verlet-list GPU neighbor kernels are templates on the
per-type cut-off). Runtime flags inside the kernels cost 1.5-3% (measured on Genoa: GCC lays
out the inlined code differently), the variants are within run-to-run noise of a build
without the option. So new kernel options should become variants, not branches. The math is GROMACS': one rsqrt
for 1/r and 1/r^2 (a plain reciprocal without electrostatics), the cut-off/diagonal mask
applied to 1/r only, LJ from per-atom `cl_sqrt6c6`/`cl_sqrt12c12` products or the
`ljc6x6`/`ljc12x12` type-pair tables, all phase by phase over the rows.
Things that matter for the speed and are easy to break:
- the GCC flags `-fschedule-insns -fsched-pressure -fno-unroll-loops` for the three kernel
  files (`KERNEL_CFLAGS` in `make/include_GCC.mk`, applied in the `Makefile`) are worth
  15%: GCC's default order of the dependency chains is poor. The functions in
  `pair_rows.h` are `always_inline` and must stay that way;
- padding atoms of a cluster are at `CLUSTER_PAD_COORD` (finite), `pairForces()` multiplies
  the zero force of a masked pair with its distance and would produce NaN with `INF`.
  Padding atoms of two clusters are at distance zero, so the kernels clamp the squared
  distance to `MIN_DISTANCE_SQ` after the cut-off check, like GROMACS
  (`c_nbnxmMinDistanceSquared`);
- j-cluster data of the entry 3 positions ahead in the visiting order (inner masked, then
  inner unmasked entries; `prefetchAhead()`) is prefetched (`--no-prefetch` runs the copy
  without it). GROMACS does not prefetch, disable it for a like-for-like comparison;
- without MPI, `initForce()` selects the half-shell method (`param->method`) for half
  lists of every CPU kernel (before `initNeighbor()`, which reads it) and `setup()` sets
  `atom->mybox` to the simulation box: only the ghost clusters in the positive half space
  are kept, the kernels write the reaction forces into them (`cj < ... || param->method`)
  and `reverse()` folds them back. Every CPU kernel must scatter into ghost clusters.
  With `-method 2` (eight shell) only the ghosts of the positive octant are used
  (`eightZoneCluster()` drops ghosts below the box), the rest is done by the ghost-ghost
  pairs of `computeForceGhostShell()`. The verlet lists do the same without MPI
  (`setup()` sets `atom->mybox`, `reverseGhostForcesCPU()` in `src/verletlist/pbc.c` folds
  the ghost forces for `-method 1/2/3`); `-method 3` (half stencil) exists only there. The
  verlet-list GPU kernels have no shell methods.
- half lists write j-cluster forces that other threads own: the half-list kernels write
  through `threadForces()` (`thread_forces.h`), thread 0 into `cl_f` and the others into
  per-thread arrays that `threadForcesReduce()` sums into `cl_f` (GROMACS' per-thread
  output buffers). A single thread has no extra work.

### Electrostatics, exclusions and the GROMACS benchmark

`src/clusterpair/coulomb.h` holds the GROMACS-style SIMD Ewald correction
(analytical `pmeForceCorrection` rational approximation) and the constants of the reaction
field, used by `pairForces()` in all three SIMD kernels. All scalar kernels evaluate a pair
with `pairForceScalar()` (`src/common/pair_scalar.h`, host and device code, using the
scalar copy of the correction in `src/common/coulomb_scalar.h`): the cluster-pair reference
kernel and eight-shell ghost routine, the cluster-pair GPU kernels (`gpusimple`,
`supercluster`; loads in `src/clusterpair/pair_cuda.h`, packed atom data, j-slicing and
warp-shuffle reductions in `force_lj_cuda_common.{h,cu}`, padding slots marked by `mol = -1`
in the packed `AtomParam`) and the verlet-list kernels (packed `xq`/`par`, T lanes per atom). They
compare the molecule index per pair when the `excl` argument is set (a literal or
template constant: `EXCL` of the GPU kernels, the `excl` copy of the verlet-list C
kernels), as their lists have no masked part. `cl_q` is only copied to the GPU with
`COULOMB_RULE`, `cl_mol` only for systems with molecules. `initForce()` aborts for the EAM
and tabulated kernels (`-f eam`/`lj_table`) with `COULOMB_RULE`, `-gmxbench` needs `-f lj`.
Exclusions are a property of the system: on when `atom->molsize > 1` (also
`param->molsize`, set by `buildGmxBenchAtoms()`); the cluster-pair `initForce()` and
`initNeighbor()` therefore run after the atoms are created.
Charges are per atom type (`atom->q_per_type`, copied to `cl_q`). Exclusions are
molecule based: `atom->molsize` consecutive atom ids form a molecule, `cl_mol` holds the
molecule index per cluster slot and `cl_id` the original atom index (the atom array
itself is never permuted, only `updateSingleAtoms()` rewrites it from the clusters).
`buildNeighborCPU()` keeps cluster pairs that contain an excluded atom pair in the
masked part of the list (`clusterPairHasExclusion()`, only with molecules), the masked
kernel loop of the `excl` copies (`KERNEL_EXCL`) compares
`cl_mol` per lane and only zeroes LJ and the direct `1/r^3` term: excluded pairs inside
the cut-off still get the exclusion correction, like in GROMACS' NBNxM kernels. The
unmasked loop has no exclusion work. Ghost clusters copy `cl_q`/`cl_mol`/`cl_id` in the
`ADDGHOST` macro (`pbc.c`). With MPI the atom ids are global (`initAtomIds()` runs before
the domain decomposition), the ghost exchange sends type and id per atom and
`unpackGhost()` derives the rest with `setClusterAtom()`, atom migration sends the id and
`--dump-forces` gathers on rank 0. Ids travel in the `MD_FLOAT` buffers as two 16-bit
halves (`packAtomId()`/`unpackAtomId()` in `util.h`), so they stay exact in single
precision. Forces of 1 to 8 ranks match the serial run exactly (checked by hand with
OpenMPI on the alex cluster: `module load openmpi/5.0.8-gcc11.5.0-cuda12.9`).

The verlet-list scheme has the same physics in its plain C kernels (`force_lj.c`, the
default `--force-simd autovec`) and its GPU kernels (`forceCuda.cu`): per-atom `q`, `mol`
and `id` (`src/verletlist/atom.h`), set from the type and the original index by
`setAtomTypeId()`, follow the atom through `copy()`, `sortAtom()`, the ghosts (`ADDGHOST`,
`updatePbcCPU()`, `computePbcUpdate()` on the GPU) and the MPI buffers. The intrinsics
kernels (`--force-simd intrinsics[-compress]`) refuse `COULOMB_RULE` and `-gmxbench` (molecules). The verlet-list half
kernel writes through per-thread force arrays like the cluster pairs
(`src/verletlist/thread_forces.h`).

`-gmxbench [-size N]` (`buildGmxBenchAtoms()` in `src/common/gmxbench.h`, shared by both
schemes, data in `src/common/gmxcoords.h`) builds the water box of `gmx
nonbonded-benchmark`. That benchmark passes C6/C12 where NBNxM expects
6*C6/12*C12, so its effective LJ potential uses C6/6 and C12/12; `readAtomGmx()` does the
same; its box sets the binning like an input file does (`setupNeighbor()`).
`--kernel-bench N` times only the force kernel on the fixed lists and `--dump-forces f`
writes per-atom forces by original index (both schemes, also on the GPU). `tests/gromacs_nonbonded/` has the exact
float64 reference, the force comparison, the GROMACS patch and the comparison script.
`-gmxbench` refuses to integrate (it needs `--kernel-bench` or `-n 0`): the water has no
bonds or constraints and is in GROMACS units.

`COULOMB_RULE=ewald_table` (`COULOMB_EWALD_TABLE`, `COULOMB_IS_EWALD` covers both Ewald
rules) uses GROMACS' tabulated Ewald correction instead of the analytical one:
`src/common/ewald_table.c` builds the quadratic-spline tables like GROMACS'
`generateEwaldCorrectionTables()` with the spacing of `ewald_spline3_table_scale()`
(sized for single precision force accuracy, also in double precision) into `Parameter`
(`ewald_table_f`/`_v`/`_fdv0`); `ewaldTableScalar()` (`coulomb_scalar.h`) and
`ewaldTableSimd()` (`coulomb.h`, FDV0 gathers in single, F/V in double precision)
interpolate. It is unrelated to the tabulated LJ force field (`-f lj_table`).

`-energy` (`param->compute_energy`) makes every LJ kernel also sum the LJ and Coulomb
pair energies into `param->energy_lj`/`energy_coul` (`storeEnergies()` in
`src/common/energy.h` adds the Coulomb self energy of the local charges, `globalEnergies()`
sums over MPI ranks; `--kernel-bench` prints them, `--dump-forces` writes `# energy_lj`/
`# energy_coulomb` header lines). The energies are those of the GROMACS benchmark: no
LJ/Ewald potential shift, the `c_rf` shift for reaction-field, the exclusion correction of
excluded pairs inside the cut-off. Every pair counts once: a full list weighs its pairs
1/2, a half list without the reaction force on a ghost (MPI without a shell method, VL
GPU) weighs those 1/2. The flag is a compile-time constant where it matters: the SIMD
kernels call the always-inline `iClusterHalf*`/`iClusterFull*` with literal flags, the VL
CPU kernels `neighborLoop()` (called inside the OpenMP region, since GCC outlines it
before inlining), the GPU kernels are templates (`ENERGY`; block or warp reductions in
`pair_cuda.h`/`src/common/energy_gpu.h`). EAM, tabulated LJ and the VL SIMD kernels refuse it.

`-halflj` (`param->half_lj`, CPU cluster-pair only): `buildClustersCPU()` flags i-clusters
with at most half of their atoms having LJ (`Cluster.half_lj`) and moves their LJ atoms
to the front (GROMACS' `sort_cluster_on_flag()`); the SIMD kernels then run `pairForces()`
with `nrlj = nr / 2` LJ rows for them, the reference kernel zeroes epsilon of the second
half. The forces do not change, only the work.

## Core Data Structures

**Cluster-pair `Atom`** (`src/clusterpair/atom.h`) holds both flat per-atom
arrays (`x`/`y`/`z`, `vx`/`vy`/`vz`, `type`) and cluster-organized copies used
by the force kernels for cache locality: `cl_x`/`cl_v`/`cl_f`/`cl_t`, plus
per-atom geometric-combination-rule parameters in cluster layout
(`cl_sqrt_epsilon`, `cl_sigma3`). `iclusters`/`jclusters` are per-cluster
bounding-box + atom-count records (`Cluster`); `siclusters` are optional
super-cluster records (`SuperCluster`) used when `super_clustering` is
enabled. Coordinate offsets into `cl_x` are computed via macros
(`CL_X_INDEX`/`CL_Y_INDEX`/`CL_Z_INDEX`, `CI_BASE_INDEX`, etc. in
`src/clusterpair/force.h`) whose layout depends on the active kernel variant
(4xN vs 2xNN vs GPU) — always check which macros apply before changing
cluster indexing.

**Cluster-pair `Neighbor`** (`src/clusterpair/neighbor.h`) stores, per
i-cluster: `numneigh`/`numneigh_inner` (neighbor counts, inner = within the
pruned double-cutoff region), `neighbors` (j-cluster indices, AOS or SOA
depending on `NBLIST_DATA_LAYOUT`), and `neighbors_imask` (per-sub-cluster
interaction masks used by super-clustering and SIMD exclusion handling).

**`Parameter`** (`src/common/parameter.h`) carries all runtime configuration:
timestep (`dt`/`dtforce`), system size (`nx`/`ny`/`nz`), cutoffs
(`cutforce`/`skin`/`outer_skin`/`cutneigh`), LJ parameters
(`epsilon`/`sigma`/`sigma6`, or `epsilon_per_type`/`sigma_per_type` plus
`ntypes` for multi-type systems), `lj_comb_rule`, `half_neigh`,
`reneigh_every`, and GPU-specific flags like `super_clustering`. Loaded from
a `key value` text file (`readParameter`/`readTypesFile` in
`src/common/parameter.c`); the types file is two columns (epsilon, sigma).

## Key Files for Development

| File | Purpose |
|------|---------|
| `src/common/parameter.h`, `parameter.c` | Runtime parameter struct and file parsing |
| `src/clusterpair/atom.h` | Cluster-pair atom/cluster data structures |
| `src/verletlist/atom.h` | Verlet-list atom structure (simpler) |
| `src/clusterpair/neighbor.h` | Cluster-pair neighbor list structure |
| `src/clusterpair/force.h` | Kernel macro definitions and cluster indexing |
| `src/clusterpair/force_lj.c` | Cluster-pair scalar reference kernel, eight-shell ghost routine |
| `src/clusterpair/force_lj_4xn.c`, `force_lj_2xnn.c`, `force_lj_2xn.c` | SIMD kernels (half/full list) |
| `src/clusterpair/pair_rows.h` | pair math of the SIMD kernels: LJ, Coulomb, exclusions |
| `src/common/simd_math.h`, `src/clusterpair/kernel_math.h`, `coulomb.h` | accurate reciprocal/rsqrt; Ewald (`pmeForceCorrectionSimd`) |
| `src/clusterpair/thread_forces.h` | per-thread force arrays of the half-list kernels |
| `tests/gromacs_nonbonded/` | GROMACS benchmark comparison: reference, patch, scripts |
| `src/clusterpair/force_lj_cuda.cu`, `force_lj_cuda_sup.cu` | Cluster-pair CUDA/HIP LJ kernels (plain and super-clustering; optimized and `-ref`) |
| `src/clusterpair/force_lj_cuda_common.cu`, `.h` | Shared cluster-pair GPU data: device arrays, atom packing, j-slice choice, warp reductions |
| `src/verletlist/force_lj.c` | Verlet-list LJ force kernels |
| `src/common/ljtable.c` | Tabulated LJ force lookup |
| `src/common/ewald_table.c`, `ewald_table.h` | GROMACS' tabulated Ewald correction (`COULOMB_RULE=ewald_table`) |
| `src/common/energy.h`, `energy_gpu.h` | Energy output of the kernels (`-energy`): self energy, MPI sum, GPU buffers |
| `src/common/pair_scalar.h`, `coulomb_scalar.h` | Scalar pair force/energy of the reference, VL and GPU kernels |
| `src/common/device.c`, `device.h`, `deviceGPU.cu` | CUDA/HIP allocation, memcpy, and pinned-memory helpers |
| `src/clusterpair/main.c`, `src/verletlist/main.c` | Main program entry (setup, simulation loop) |
| `src/common/cmdline.c` | Command-line options and `-h` of both schemes (one parser, scheme-only options rejected by the other) |
| `src/common/kernel_variant.h` | Kernel variants (force kernels, neighbor-list builds) for `--lj-comb`, `--accurate-recip`, `--no-prefetch` and exclusions |
| `src/common/kernel_select_gpu.h` | Launch selection of the GPU kernel template instantiations |
| `src/*/neighbor_build.c`, `src/*/neighbor_internal.h` | Neighbor-list build templates (one variant per LJ rule) and the state they share with `neighbor.c` |
| `config.mk` | Build options only |
| `make/options.mk` | Turns the options into defines and the binary tag (included after `config.mk`) |
| `Makefile` | Build rules (pattern rules, dependency generation, test targets) |
| `.clang-format` | Code formatting rules (90-char limit, WebKit style) |

## Testing and Execution

### Running the Application

Execute with default parameters:
```bash
./MDBench-<TAG>
```

Both schemes share one parser (`src/common/cmdline.c`); `-h` lists all options, unknown
options are an error. Common command line arguments:
- `-n <steps>`: Number of timesteps (default 200)
- `-nx/-ny/-nz <int>`: System dimensions (default 32x32x32)
- `-f <field>`: Force field (`lj` for Lennard-Jones, `eam` for EAM, `lj_table` for tabulated LJ)
- `-half <0|1>`: Use half (1) or full (0) neighbor lists
- `-r <radius>`: Cutoff radius (default 2.5)
- `-s <skin>`: Skin for Verlet buffer (default 0.3)
- `-p <file>`: Parameter file; `outer_skin` can be set here to enable double-cutoff pruning
- `-gmxbench [-size N]`, `--kernel-bench N`, `--dump-forces <file>`: the water system of the GROMACS non-bonded benchmark, a kernel-only timing loop and a per-atom force dump (both schemes, see below)
- `-energy`, `-halflj`: energy kernels and half-LJ i-clusters, as `gmx nonbonded-benchmark -energy`/`-halflj` (see below)
- `--no-accurate-recip`: hardware reciprocal estimates of the SIMD kernels without the Newton-Raphson refinement, and the fast division/rsqrt of the GPU kernels (what `-use_fast_math` gives; neither the NVCC nor the HIPCC device flags enable fast math) instead of the IEEE ones (accurate by default, as GROMACS; `--accurate-recip` selects the default explicitly)
- `-ref`: GPU builds: reference force kernels (one thread per atom pair, no packing, j-slicing or warp reductions, all forces with `atomicAdd`) instead of the optimized ones
- `--no-prefetch`: no j-cluster prefetch (CPU cluster-pair), needed for a like-for-like GROMACS comparison
- `--sort-every <n>`: spatial atom sort every n steps with a list rebuild (verlet-list; 0 = off). Default: off on the CPU; the GPU verlet list without MPI sorts on the device (`sortAtomsCUDA`) at every list build

### Test Cases

Several built-in test cases are available:
1. Lennard-Jones potential for solid copper (default)
2. EAM potential for solid copper: `-f eam -e ./data/Cu_u3.eam`
3. Lennard-Jones for melted copper with input file
4. Argon gas simulation with parameter files
5. Water box of the GROMACS non-bonded benchmark: `./MDBench-<TAG> -gmxbench -size 1 -half 1 --kernel-bench 500`
   (build with `COULOMB_RULE=ewald`; `OMP_NUM_THREADS=1` like GROMACS' default)

### Performance Measurement

The application outputs performance metrics including:
- Time per step
- Performance in million atom-updates per second (MA/s)
- Memory bandwidth usage
- Hardware performance counters (when enabled)

### Automated Tests

Unit tests compile into one binary per configuration, `<benchmark binary>-tests` (not
part of the default `make` target), covering parameter parsing, atom/data layout, force
kernels, neighbor list construction, integration, box geometry, and thermodynamics. In
single precision `ASSERT_NEAR` uses a relative tolerance of at least 1e-5:
```bash
make OPT_SCHEME=clusterpair mdbench-tests
./MDBench-CP-auto-GCC-AVX512-SP-omp-tests
```

Regression tests are shell scripts under `tests/` (e.g.
`sim_argon_regression.sh`, `regression_scheme_equiv.sh`,
`test_simd_vs_scalar.sh`, `test_data_layout.sh`) that build one or more
binary configurations and compare their output. Three of them compare per-atom forces:
`test_halfshell.sh` (half vs. full lists for 4xN, 2xNN and 2xN, argon and water),
`test_coulomb_exclusions.sh` (reaction-field, Ewald, tabulated Ewald and exclusions of the
SIMD, reference and verlet-list kernels (also with SoA lists) against the exact float64
reference in `tests/gromacs_nonbonded/`, with energies (`-energy`), `-halflj` and sizes 1
and 2) and `test_mpi_gmxbench.sh` (the same with MPI on 1, 2 and 4 ranks, needs mpicc);
they need python3 with numpy, the last two also scipy, and skip otherwise.
`test_gpu_coulomb.sh` is the same check for the GPU kernels (CUDA, or HIP with
`TOOLCHAIN=HIPCC GPU_ARCH=...`; `-n 0`, `--kernel-bench` and `-energy`, sizes 1 and 8); it
needs a GPU and is not part of `make test`. With the NVIDIA HPC SDK module, nvcc and the CUDA runtime are not on the default
paths: add `$NVHPC_ROOT/Linux_x86_64/<version>/cuda/<cuda version>/bin` to `PATH` and
its `lib64` to `LD_LIBRARY_PATH`. The scripts get binary paths from `make -s ...
print-target`. Run everything with:
```bash
make test                                  # unit tests + all regression scripts
make SIMD=NONE test                        # test a specific configuration
bash tests/sim_argon_regression.sh ./MDBench-VL-GCC-AVX512-DP-omp
```
Apart from `test_gpu_coulomb.sh`, which has to be run by hand on a GPU node, there is no
automated coverage for the cluster-pair GPU/super-clustering path
(`CLUSTER_PAIR_KERNEL=gpusimple`/`supercluster`).

Comparing with a real GROMACS needs a build of `gmx` with
`tests/gromacs_nonbonded/gromacs-force-dump.patch` and is done by
`tests/gromacs_nonbonded/run_comparison.sh` (not part of `make test`; 4xN vs 4xM, or with
`SIMD=AVX512` 2xNN vs 2xMM, for ewald, ewald_table and rf, plain, `-energy` and `-halflj`;
forces and energies have to agree). Performance work
on the SIMD kernels should be measured with `perf stat` (cycles, instructions, FP pipe
and dispatch-stall events) on `--kernel-bench` runs, not with wall-clock times, which
vary with the clock speed.

Simulation test data lives in `data/`: `data/argon/input.gro` +
`mdbench_params*.conf` (argon gas, GROMACS `.gro` format) and
`data/copper_melting/` (copper FCC system).

## Important Gotchas

1. **Build Tags**: Each configuration produces a uniquely named binary with a tag reflecting the build options. Multiple configurations can coexist.

2. **CUDA Limitations**: CUDA builds only support GPU kernels; CPU kernels are disabled when TOOLCHAIN=NVCC.

3. **HIP Support**: Both verlet-list and cluster-pair support HIP (HIPCC) builds. HIP sources are auto-generated via `hipify-perl` from the same `.cu` sources used for CUDA at build time; those sources use `#ifdef __HIP_PLATFORM_AMD__` where AMD-specific behavior is needed. `GPU_ARCH` is always required and has no default.

4. **GPU PBC**: `updatePbcCUDA` exists only for verlet-list (`src/verletlist/pbcCuda.cu`). In cluster-pair CUDA builds, PBC still runs on the CPU.

5. **Double Cutoff Pruning**: Enabled by setting `outer_skin > 0` in a parameter file. The outer cutoff = `cutforce + skin + outer_skin`. GPU pruning kernels run device-resident for both verlet-list and cluster-pair CUDA builds. The inner-section tail padding for `CLUSTER_N < VECTOR_WIDTH` (2xNN) is correct but may visit extra j-clusters (filtered by per-pair cutforcesq).

6. **SIMD Dependencies**: SIMD kernels require specific hardware support. The reference kernel is used automatically when SIMD is not available.

7. **Data Layout Impact**: AOS vs SOA layout affects both performance and memory access patterns significantly.

8. **Neighbor List Construction**: The choice between full and half neighbor lists affects both correctness and performance.

9. **Precision Effects**: Single vs double precision not only affects accuracy but also vectorization efficiency.

10. **Header Dependencies**: The force.h header contains complex macro definitions that control kernel generation.

11. **Feature Parity Gaps**: Tabulated LJ CPU kernels exist for both schemes (`force_lj_table.c`), but the CUDA-accelerated variant (`force_lj_table_cuda.cu`) exists only for verlet-list. GPU PBC exists only for verlet-list (`pbcCuda.cu`); cluster-pair CUDA/HIP builds still run PBC on the CPU. EAM exists for both schemes but has no GPU kernel in either — it always runs on CPU regardless of `TOOLCHAIN`. Electrostatics/exclusions exist for all cluster-pair kernels (SIMD, reference, GPU) and for the verlet-list plain C and GPU kernels, not for the verlet-list intrinsics kernels (`--force-simd intrinsics`), EAM and the tabulated kernels.

12. **Multiple Kernels Per Change**: Don't assume a single force kernel; a correctness or feature change in cluster-pair may need to be applied across reference, 4xN, 2xNN, 2xN, CUDA, and super-clustering GPU variants to stay consistent.

13. **Per-Type Parameters**: every rule's data is always set up: per-type `sqrt(epsilon)` and `sigma^3` (flat, per-type and cluster-layout copies) for `geometric` and the full type-pair epsilon/sigma6 matrices for `matrix`, so `--lj-comb` needs no rebuild.

## Development Process

1. **Modify source files**: Changes are automatically detected through dependency tracking
2. **Build**: Use appropriate make command with configuration options
3. **Test**: Run with appropriate test case parameters
4. **Format**: Use `make format` to maintain code style consistency
5. **Clean**: Use `make clean` or `make cleanall` as needed

## Code Style and Conventions

- C11 standard with compiler-specific extensions for SIMD and GPU
- Function names use camelCase
- Constants and macros use UPPER_CASE
- Struct typedefs use PascalCase (`Atom`, `Parameter`, `Neighbor`, ...) — no `_t` suffix
- File-local functions use `static` keyword
- Extensive use of preprocessor conditionals for feature selection
- Heavy use of macros for code generation in performance-critical kernels

The project uses `.clang-format` for code formatting consistency.
