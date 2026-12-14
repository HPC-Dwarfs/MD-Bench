/*
 * Copyright (C)  NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of MD-Bench.
 * Use of this source code is governed by a LGPL-3.0
 * license that can be found in the LICENSE file.
 */
/* SIMD 2xNN cluster-pair kernels: a SIMD register holds 2 i-atoms in its two halves
 * against the N = SIMD width / 2 atoms of a j-cluster in both halves, so an i-cluster of
 * 4 atoms is 2 rows. Half and full neighbor lists. The pair math is shared with the other
 * SIMD kernels, see pair_rows.h. */
#include <stdio.h>

#include <atom.h>
#include <energy.h>
#include <force.h>
#include <kernel_variant.h>
#include <likwid-marker.h>
#include <math.h>
#include <neighbor.h>
#include <pair_rows.h>
#include <parameter.h>
#include <simd.h>
#include <stats.h>
#include <thread_forces.h>
#include <timing.h>
#include <util.h>

// Only the copies of the selected kernel have code
#if !defined(USE_REFERENCE_KERNEL) && defined(CLUSTERPAIR_KERNEL_2XNN)

void RULE_VARIANT_NAME(computeForceGhostShell)(Parameter*, Atom*, Neighbor*);

/* A row holds two i-atoms, one in each half of the register, so the 4 atoms of the
 * i-cluster are CLUSTER_M / 2 rows. Row r holds the i-atoms 2r and 2r + 1, one in each
 * half of the register */
static inline IRows load2xnnIRows(const Atom* atom, const int ci, const PairConstants* pc)
{
    IRows ir;
    const MD_FLOAT* ci_x = &atom->cl_x[CI_VECTOR3_BASE_INDEX(ci)];
    const int sca        = CI_SCALAR_BASE_INDEX(ci);

    for (int r = 0; r < (CLUSTER_M / 2); r++) {
        ir.x.v[r] = simd_real_load_h_dual(&ci_x[CL_X_INDEX_3D(2 * r)]);
        ir.y.v[r] = simd_real_load_h_dual(&ci_x[CL_Y_INDEX_3D(2 * r)]);
        ir.z.v[r] = simd_real_load_h_dual(&ci_x[CL_Z_INDEX_3D(2 * r)]);
#if COULOMB_RULE != COULOMB_NONE
        ir.q.v[r] = simd_real_mul(pc->cs.epsfac,
            simd_real_load_h_dual(&atom->cl_q[sca + 2 * r]));
#endif
#if LJ_COMB_RULE == LJ_COMB_GEOM
        ir.a6.v[r]  = simd_real_load_h_dual(&atom->cl_sqrt6c6[sca + 2 * r]);
        ir.b12.v[r] = simd_real_load_h_dual(&atom->cl_sqrt12c12[sca + 2 * r]);
#elif LJ_COMB_RULE == LJ_COMB_MATRIX
        ir.type.v[r] = simd_i32_load_h_dual_scaled(&atom->cl_t[sca + 2 * r],
            atom->ntypes);
#endif
#if KERNEL_EXCL
        ir.mol.v[r] = simd_i32_load_h_dual_scaled(&atom->cl_mol[sca + 2 * r], 1);
#endif
        ir.id.v[r] = simd_i32_load_h_dual_scaled(&atom->cl_id[sca + 2 * r], 1);
    }

    (void)sca;
    (void)pc;
    return ir;
}

// Coordinates of the j-cluster, duplicated into both halves of the register
static inline void load2xnnJCoords(JData* jd, const Atom* atom, const int cj)
{
    MD_FLOAT* cj_x = &atom->cl_x[CJ_VECTOR3_BASE_INDEX(cj)];
    jd->x          = simd_real_load_h_duplicate(&cj_x[CL_X_INDEX_3D(0)]);
    jd->y          = simd_real_load_h_duplicate(&cj_x[CL_Y_INDEX_3D(0)]);
    jd->z          = simd_real_load_h_duplicate(&cj_x[CL_Z_INDEX_3D(0)]);
}

// Everything of the j-cluster but the coordinates
static inline void load2xnnJRest(JData* jd, const Atom* atom, const int cj)
{
    const int sca = CJ_SCALAR_BASE_INDEX(cj);
#if COULOMB_RULE != COULOMB_NONE
    jd->q = simd_real_load_h_duplicate(&atom->cl_q[sca]);
#endif
#if LJ_COMB_RULE == LJ_COMB_GEOM
    jd->a6  = simd_real_load_h_duplicate(&atom->cl_sqrt6c6[sca]);
    jd->b12 = simd_real_load_h_duplicate(&atom->cl_sqrt12c12[sca]);
#elif LJ_COMB_RULE == LJ_COMB_MATRIX
    jd->type = simd_i32_load_h_duplicate(&atom->cl_t[sca]);
#endif
#if KERNEL_EXCL
    jd->mol = simd_i32_load_h_duplicate(&atom->cl_mol[sca]);
#endif
    jd->id = simd_i32_load_h_duplicate(&atom->cl_id[sca]);
    (void)sca;
}

// Coordinates and the rest of the j-cluster in one call (used by iClusterFull2xnn)
static inline JData load2xnnJData(const Atom* atom, const int cj)
{
    JData jd;
    load2xnnJCoords(&jd, atom, cj);
    load2xnnJRest(&jd, atom, cj);
    return jd;
}

/* Rows of one entry of the diagonal mask table (the entries are selected by which
 * of the i-cluster halves is the j-cluster). */
#define DIAG_MASK_ROWS (CLUSTER_M / 2)

/* Masks of the pairs to skip in a pair of clusters that is, or overlaps with, the
 * cluster itself, see the 4xN kernels */
static inline RowMasks load2xnnDiagMasks(
    const unsigned int* table, const int ci, const int cj)
{
    RowMasks diag;
    unsigned int idx;
#if CLUSTER_M == CLUSTER_N
    idx = (unsigned int)(cj == CJ0_FROM_CI(ci)) * DIAG_MASK_ROWS;
#elif CLUSTER_M < CLUSTER_N
    idx = (unsigned int)((cj << 1) + 0 == ci) * (2 * DIAG_MASK_ROWS) +
          (unsigned int)((cj << 1) + 1 == ci) * DIAG_MASK_ROWS;
#else
    idx = (unsigned int)(cj == CJ0_FROM_CI(ci)) * (2 * DIAG_MASK_ROWS) +
          (unsigned int)(cj == CJ1_FROM_CI(ci)) * DIAG_MASK_ROWS;
#endif
    for (int r = 0; r < (CLUSTER_M / 2); r++) {
        diag.v[r] = simd_mask_from_u32(table[idx + r]);
    }
    return diag;
}

/* Reaction force on the atoms of the j-cluster */
static inline void decrementJForces(MD_FLOAT* cj_f, const PairForces* p)
{
    simd_real_h_decr3(cj_f,
        rowsSum((CLUSTER_M / 2), p->tx),
        rowsSum((CLUSTER_M / 2), p->ty),
        rowsSum((CLUSTER_M / 2), p->tz));
}

static inline void incrementIForces(
    MD_FLOAT* ci_f, const Rows* fx, const Rows* fy, const Rows* fz)
{
    simd_real_h_dual_incr_reduced_sum(&ci_f[CL_X_INDEX_3D(0)], fx->v[0], fx->v[1]);
    simd_real_h_dual_incr_reduced_sum(&ci_f[CL_Y_INDEX_3D(0)], fy->v[0], fy->v[1]);
    simd_real_h_dual_incr_reduced_sum(&ci_f[CL_Z_INDEX_3D(0)], fz->v[0], fz->v[1]);
}

// j-loop in 4 stages: [1] index, [2] coords, [3] math, [4] tail; jStep() pipelines them

#define NROWS (CLUSTER_M / 2)

// Constants of the j-loop of one i-cluster
typedef struct {
    const Atom* atom;
    const Neighbor* neighbor;
    const PairConstants* pc;
    MD_FLOAT* f;                    // i-forces and (half list) j-forces
    MD_FLOAT* jf_dummy;             // reaction force of ghost j-clusters, never read
    const unsigned int* diag_table; // diagonal masks of the masked entries
    int ci, nbM, nlocal_cj, method;
    int n;      // positions: inner masked entries first, then inner unmasked ones
    int nm;     // inner masked entries, positions [0, nm)
    int masked; // list index of the first unmasked entry
} JLoop;

// Accumulators and pipeline registers of the j-loop
typedef struct {
    Rows fx, fy, fz;
    RowEnergies e, e_half; // e_half: ghost j-clusters, the pair is also computed there
    int cj, cj_next;       // [1] of positions p and p+1
    JData jd;              // [2] of position p
    PairForces prev;       // [3] of position p-1, waiting for its [4]
    MD_FLOAT* prev_jf;     // where the reaction force of p-1 goes
    int prev_jlocal;       // p-1 is a local j-cluster
} JState;

// j-cluster of local process: gets a reaction force and counts fully in the energies
MD_ALWAYS_INLINE int jLocal(const JLoop* l, const int cj, const int half)
{
    return !half || cj < l->nlocal_cj || l->method;
}

MD_ALWAYS_INLINE MD_FLOAT* jForces(const JLoop* l, const int cj, const int half)
{
    return jLocal(l, cj, half) ? &l->f[CJ_VECTOR3_BASE_INDEX(cj)] : l->jf_dummy;
}

// [1] index: j-cluster at position p, past the end the last one stands in
MD_ALWAYS_INLINE int stageIndex(const JLoop* l, const int p)
{
    const int q = p < l->n ? p : l->n - 1;
    const int k = q < l->nm ? q : q - l->nm + l->masked;
    return neighs(l->neighbor->neighbors, l->ci, k, l->nbM, l->neighbor);
}

// [2] coords: coordinates of j-cluster cj
MD_ALWAYS_INLINE void stageCoords(const JLoop* l, JData* jd, const int cj)
{
    load2xnnJCoords(jd, l->atom, cj);
}

// [3] math: rest of the j-data, pair math up to force / r (masked: diagonal, exclusions)
MD_ALWAYS_INLINE PairForces stageMath(const JLoop* l,
    const IRows* ir,
    JData jd,
    const int cj,
    const int masked,
    const int nrlj,
    const int energy)
{
    load2xnnJRest(&jd, l->atom, cj);
    if (masked) {
        const RowMasks diag = load2xnnDiagMasks(l->diag_table, l->ci, cj);
        return pairForcesUnscaled(
            NROWS, nrlj, energy, ir, &jd, &diag, KERNEL_EXCL, l->pc, l->atom);
    }
    return pairForcesUnscaled(NROWS, nrlj, energy, ir, &jd, NULL, 0, l->pc, l->atom);
}

// [4] tail: distances * force / r into the i-forces, j-forces (half list) and energies
MD_ALWAYS_INLINE void stageTail(JState* s,
    PairForces* pf,
    MD_FLOAT* jf,
    const int jlocal,
    const int half,
    const int energy)
{
    scalePairForces(NROWS, pf);
    accumulateForces(NROWS, &s->fx, &s->fy, &s->fz, pf);
    if (half) decrementJForces(jf, pf);
    if (energy) accumulateEnergies(NROWS, jlocal ? &s->e : &s->e_half, pf);
}

// Fills the pipeline: [1] of positions 0 and 1, [2] of position 0, an empty [4]
MD_ALWAYS_INLINE void pipelineFill(const JLoop* l, JState* s)
{
#ifndef NO_CLUSTER_PIPELINE
    s->prev.tx = s->prev.ty = s->prev.tz = s->prev.fs = rowsZero();
    s->prev.vc = s->prev.vlj = rowsZero();
    s->prev_jf               = l->jf_dummy;
    s->prev_jlocal           = 1;
    s->cj = s->cj_next = 0;
    if (l->n > 0) {
        s->cj      = stageIndex(l, 0);
        s->cj_next = stageIndex(l, 1);
        stageCoords(l, &s->jd, s->cj);
    }
#else
    (void)l;
    (void)s;
#endif
}

// One position p of the j-loop
MD_ALWAYS_INLINE void jStep(const JLoop* l,
    JState* s,
    const IRows* ir,
    const int p,
    const int masked,
    const int half,
    const int nrlj,
    const int energy)
{
    prefetchAhead(l->atom, l->neighbor, l->ci, l->nbM, p, l->n, l->masked, l->nm,
        half ? l->f : NULL);
#ifndef NO_CLUSTER_PIPELINE
    // Pipeline: [1] of p+2, [2] of p+1, [3] of p, [4] of p-1
    const int cj   = s->cj; // position p leaves the pipeline registers
    const JData jd = s->jd;
    s->cj          = s->cj_next;
    // [1] and [2] ahead: the address chain leaves the step, [3] finds x, y, z loaded
    s->cj_next = stageIndex(l, p + 2);                                    // [1] p+2
    stageCoords(l, &s->jd, s->cj);                                        // [2] p+1
    const PairForces pf = stageMath(l, ir, jd, cj, masked, nrlj, energy); // [3] p
    // [4] one step late: dispatched when its inputs are nearly ready, it waits less
    stageTail(s, &s->prev, s->prev_jf, s->prev_jlocal, half, energy); // [4] p-1
    s->prev        = pf;
    s->prev_jf     = jForces(l, cj, half);
    s->prev_jlocal = jLocal(l, cj, half);
#else
    // No pipeline: the four stages of position p, one after the other
    const int cj = stageIndex(l, p); // [1]
    JData jd;
    stageCoords(l, &jd, cj);                                        // [2]
    PairForces pf = stageMath(l, ir, jd, cj, masked, nrlj, energy); // [3]
    stageTail(s, &pf, jForces(l, cj, half), jLocal(l, cj, half), half, energy); // [4]
#endif
}

// Drains the pipeline: [4] of the last position
MD_ALWAYS_INLINE void pipelineDrain(JState* s, const int half, const int energy)
{
#ifndef NO_CLUSTER_PIPELINE
    stageTail(s, &s->prev, s->prev_jf, s->prev_jlocal, half, energy);
#else
    (void)s;
    (void)half;
    (void)energy;
#endif
}

// One i-cluster of the half (half = 1) or full list; half, nrlj, energy are constants
MD_ALWAYS_INLINE void iCluster2xnn(Parameter* param,
    Atom* atom,
    Neighbor* neighbor,
    Stats* stats,
    const PairConstants* pc,
    MD_FLOAT* f,
    const int ci,
    const int half,
    const int nrlj,
    const int energy,
    double* ec,
    double* elj)
{
    MD_FLOAT jf_dummy[3 * CLUSTER_N] __attribute__((aligned(64))) = { 0.0 };
    const JLoop l = { .atom = atom,
        .neighbor          = neighbor,
        .pc                = pc,
        .f                 = f,
        .jf_dummy          = jf_dummy,
        .diag_table        = half ? atom->masks_2xnn_hn : atom->masks_2xnn_fn,
        .ci                = ci,
        .nbM               = atom->Nclusters_local,
        .nlocal_cj         = CJ0_FROM_CI(atom->Nclusters_local),
        .method            = param->method,
        .n                 = neighbor->numneigh_inner[ci],
        .nm                = neighbor->numneigh_inner_masked[ci],
        .masked            = neighbor->numneigh_masked[ci] };

    const IRows ir = load2xnnIRows(atom, ci, pc);
    JState s;
    s.fx = s.fy = s.fz = rowsZero();
    s.e = s.e_half = rowEnergiesZero();

    // One pipeline across both loops: masked entries (self, exclusions) first, no refill
    pipelineFill(&l, &s);
    for (int p = 0; p < l.nm; p++) {
        jStep(&l, &s, &ir, p, 1, half, nrlj, energy);
    }
    for (int p = l.nm; p < l.n; p++) {
        jStep(&l, &s, &ir, p, 0, half, nrlj, energy);
    }
    pipelineDrain(&s, half, energy);

    incrementIForces(&f[CI_VECTOR3_BASE_INDEX(ci)], &s.fx, &s.fy, &s.fz);
    if (energy) {
        // A full list has every pair twice
        reduceEnergies(NROWS, &s.e, half ? 1.0 : 0.5, ec, elj);
        if (half) reduceEnergies(NROWS, &s.e_half, 0.5, ec, elj);
    }
}

// Picks the copy of iCluster2xnn() for the energy flag and the half-LJ rows of ci
MD_ALWAYS_INLINE void iClusterAny2xnn(Parameter* param,
    Atom* atom,
    Neighbor* neighbor,
    Stats* stats,
    const PairConstants* pc,
    MD_FLOAT* f,
    const int ci,
    const int half,
    double* ec,
    double* elj)
{
    const int energy  = param->compute_energy;
    const int half_lj = param->half_lj && atom->iclusters[ci].half_lj;
    if (!energy && !half_lj) {
        iCluster2xnn(param, atom, neighbor, stats, pc, f, ci, half, NROWS, 0, ec, elj);
    } else if (!energy) {
        iCluster2xnn(
            param, atom, neighbor, stats, pc, f, ci, half, NROWS / 2, 0, ec, elj);
    } else if (!half_lj) {
        iCluster2xnn(param, atom, neighbor, stats, pc, f, ci, half, NROWS, 1, ec, elj);
    } else {
        iCluster2xnn(
            param, atom, neighbor, stats, pc, f, ci, half, NROWS / 2, 1, ec, elj);
    }
}

double VARIANT_NAME(computeForceLJ2xnnHalfNeigh)(
    Parameter* param, Atom* atom, Neighbor* neighbor, Stats* stats)
{
    DEBUG_MESSAGE("computeForceLJ_2xnn begin\n");
    const PairConstants pc = pairConstants(param);
    double ec = 0.0, elj = 0.0;
#if LJ_COMB_RULE == LJ_COMB_MATRIX
    setupTypePairC6C12(atom);
#endif

    const int nf = threadForcesReserve(atom);
    zeroForces(atom, 1);

    double S = getTimeStamp();

#pragma omp parallel
    {
        LIKWID_MARKER_START("force");
        MD_FLOAT* f = threadForces(atom, nf);

#pragma omp for schedule(runtime) reduction(+ : ec, elj)
        for (int ci = 0; ci < atom->Nclusters_local; ci++) {
            iClusterAny2xnn(param, atom, neighbor, stats, &pc, f, ci, 1, &ec, &elj);
        }
        threadForcesReduce(atom, nf);
        LIKWID_MARKER_STOP("force");
    }

    if (param->compute_energy) {
        storeEnergies(param,
            elj,
            ec,
            localChargeSquaredSum(atom->Nlocal, atom->type, atom->q_per_type));
    }

    // Single threaded: it writes cl_f of the shell clusters without a thread buffer
    if (param->method == eightShell) {
        RULE_VARIANT_NAME(computeForceGhostShell)(param, atom, neighbor);
    }

    double E = getTimeStamp();
    DEBUG_MESSAGE("computeForceLJ_2xnn end\n");
    return E - S;
}

/* One i-cluster of the full-list kernel, see iClusterHalf2xnn() */
MD_ALWAYS_INLINE void iClusterFull2xnn(Atom* atom,
    Neighbor* neighbor,
    Stats* stats,
    const PairConstants* pc,
    const int ci,
    const int nrlj,
    const int energy,
    double* ec,
    double* elj)
{
    const int nbM                    = atom->Nclusters_local;
    const int numneighs              = neighbor->numneigh_inner[ci];
    const int numneighs_masked       = neighbor->numneigh_masked[ci];
    const int numneighs_inner_masked = neighbor->numneigh_inner_masked[ci];
    const int unmasked_inner_end     = numneighs_masked +
                                   (numneighs - numneighs_inner_masked);
    MD_FLOAT* ci_f = &atom->cl_f[CI_VECTOR3_BASE_INDEX(ci)];

    const IRows ir = load2xnnIRows(atom, ci, pc);
    Rows fx        = rowsZero();
    Rows fy        = rowsZero();
    Rows fz        = rowsZero();
    RowEnergies e  = rowEnergiesZero();

    for (int k = 0; k < numneighs_inner_masked; k++) {
        prefetchAhead(atom,
            neighbor,
            ci,
            nbM,
            k,
            numneighs,
            numneighs_masked,
            numneighs_inner_masked,
            NULL);
        const int cj        = neighs(neighbor->neighbors, ci, k, nbM, neighbor);
        const JData jd      = load2xnnJData(atom, cj);
        const RowMasks diag = load2xnnDiagMasks(atom->masks_2xnn_fn, ci, cj);
        const PairForces p  = pairForces((CLUSTER_M / 2),
            nrlj,
            energy,
            &ir,
            &jd,
            &diag,
            KERNEL_EXCL,
            pc,
            atom);

        accumulateForces((CLUSTER_M / 2), &fx, &fy, &fz, &p);
        if (energy) accumulateEnergies((CLUSTER_M / 2), &e, &p);
    }

    for (int k = numneighs_masked; k < unmasked_inner_end; k++) {
        prefetchAhead(atom,
            neighbor,
            ci,
            nbM,
            k - numneighs_masked + numneighs_inner_masked,
            numneighs,
            numneighs_masked,
            numneighs_inner_masked,
            NULL);
        const int cj   = neighs(neighbor->neighbors, ci, k, nbM, neighbor);
        const JData jd = load2xnnJData(atom, cj);
        const PairForces p =
            pairForces((CLUSTER_M / 2), nrlj, energy, &ir, &jd, NULL, 0, pc, atom);

        accumulateForces((CLUSTER_M / 2), &fx, &fy, &fz, &p);
        if (energy) accumulateEnergies((CLUSTER_M / 2), &e, &p);
    }

    incrementIForces(ci_f, &fx, &fy, &fz);
    // A full list has every pair twice
    if (energy) reduceEnergies((CLUSTER_M / 2), &e, 0.5, ec, elj);

}

double VARIANT_NAME(computeForceLJ2xnnFullNeigh)(
    Parameter* param, Atom* atom, Neighbor* neighbor, Stats* stats)
{
    DEBUG_MESSAGE("computeForceLJ_2xnn begin\n");
    const PairConstants pc = pairConstants(param);
    double ec = 0.0, elj = 0.0;
#if LJ_COMB_RULE == LJ_COMB_MATRIX
    setupTypePairC6C12(atom);
#endif

    zeroForces(atom, 0);

    double S = getTimeStamp();

#pragma omp parallel
    {
        LIKWID_MARKER_START("force");

#pragma omp for schedule(runtime) reduction(+ : ec, elj)
        for (int ci = 0; ci < atom->Nclusters_local; ci++) {
            iClusterAny2xnn(
                param, atom, neighbor, stats, &pc, atom->cl_f, ci, 0, &ec, &elj);
        }
        LIKWID_MARKER_STOP("force");
    }

    if (param->compute_energy) {
        storeEnergies(param,
            elj,
            ec,
            localChargeSquaredSum(atom->Nlocal, atom->type, atom->q_per_type));
    }

    double E = getTimeStamp();
    DEBUG_MESSAGE("computeForceLJ_2xnn end\n");
    return E - S;
}

#endif
