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

/* The j-cluster is duplicated into both halves of the register */
static inline JData load2xnnJData(const Atom* atom, const int cj)
{
    JData jd;
    MD_FLOAT* cj_x = &atom->cl_x[CJ_VECTOR3_BASE_INDEX(cj)];
    const int sca  = CJ_SCALAR_BASE_INDEX(cj);

    jd.x = simd_real_load_h_duplicate(&cj_x[CL_X_INDEX_3D(0)]);
    jd.y = simd_real_load_h_duplicate(&cj_x[CL_Y_INDEX_3D(0)]);
    jd.z = simd_real_load_h_duplicate(&cj_x[CL_Z_INDEX_3D(0)]);
#if COULOMB_RULE != COULOMB_NONE
    jd.q = simd_real_load_h_duplicate(&atom->cl_q[sca]);
#endif
#if LJ_COMB_RULE == LJ_COMB_GEOM
    jd.a6  = simd_real_load_h_duplicate(&atom->cl_sqrt6c6[sca]);
    jd.b12 = simd_real_load_h_duplicate(&atom->cl_sqrt12c12[sca]);
#elif LJ_COMB_RULE == LJ_COMB_MATRIX
    jd.type = simd_i32_load_h_duplicate(&atom->cl_t[sca]);
#endif
#if KERNEL_EXCL
    jd.mol = simd_i32_load_h_duplicate(&atom->cl_mol[sca]);
#endif
    jd.id = simd_i32_load_h_duplicate(&atom->cl_id[sca]);

    (void)sca;
    return jd;
}

// Coordinates of the j-cluster only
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

// Software pipeline of the unmasked j-loop: the index is loaded two entries ahead and the
// coordinates one entry ahead, so the pair math of an entry does not wait for its loads
typedef struct {
    int cj, cj_next; // entries k and k + 1
    JData jd;        // coordinates of entry k
} JPipe;

// Index of entry k, the last entry stands in for those past the end of the list
MD_ALWAYS_INLINE int jPipeIndex(
    const Neighbor* neighbor, const int ci, const int nbM, const int k, const int ke)
{
    return neighs(neighbor->neighbors, ci, (k < ke ? k : ke - 1), nbM, neighbor);
}

MD_ALWAYS_INLINE void jPipeStart(JPipe* jp,
    const Atom* atom,
    const Neighbor* neighbor,
    const int ci,
    const int nbM,
    const int kb,
    const int ke)
{
    jp->cj      = 0;
    jp->cj_next = 0;
    if (kb < ke) {
        jp->cj      = jPipeIndex(neighbor, ci, nbM, kb, ke);
        jp->cj_next = jPipeIndex(neighbor, ci, nbM, kb + 1, ke);
        load2xnnJCoords(&jp->jd, atom, jp->cj);
    }
}

// j-data and index (*cj) of entry k; starts the loads of entries k + 1 and k + 2
MD_ALWAYS_INLINE JData jPipeAdvance(JPipe* jp,
    int* cj,
    const Atom* atom,
    const Neighbor* neighbor,
    const int ci,
    const int nbM,
    const int k,
    const int ke)
{
    JData jd = jp->jd;
    *cj      = jp->cj;
    load2xnnJRest(&jd, atom, *cj);
    jp->cj      = jp->cj_next;
    jp->cj_next = jPipeIndex(neighbor, ci, nbM, k + 2, ke);
    load2xnnJCoords(&jp->jd, atom, jp->cj);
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

// One i-cluster of the half list: nrlj LJ rows, energy flag; constants at the call sites
MD_ALWAYS_INLINE void iClusterHalf2xnn(Parameter* param,
    Atom* atom,
    Neighbor* neighbor,
    Stats* stats,
    const PairConstants* pc,
    MD_FLOAT* f,
    const int ci,
    const int nrlj,
    const int energy,
    double* ec,
    double* elj)
{
    const int nbM                    = atom->Nclusters_local;
    const int nlocal_clusters        = CJ0_FROM_CI(atom->Nclusters_local);
    const int numneighs              = neighbor->numneigh_inner[ci];
    const int numneighs_masked       = neighbor->numneigh_masked[ci];
    const int numneighs_inner_masked = neighbor->numneigh_inner_masked[ci];
    const int unmasked_inner_end     = numneighs_masked +
                                   (numneighs - numneighs_inner_masked);
    MD_FLOAT* ci_f = &f[CI_VECTOR3_BASE_INDEX(ci)];

    const IRows ir = load2xnnIRows(atom, ci, pc);
    Rows fx        = rowsZero();
    Rows fy        = rowsZero();
    Rows fz        = rowsZero();
    // e_half: pairs also computed on the process of the ghost j-cluster, they count half
    RowEnergies e      = rowEnergiesZero();
    RowEnergies e_half = rowEnergiesZero();

    for (int k = 0; k < numneighs_inner_masked; k++) {
        prefetchAhead(atom,
            neighbor,
            ci,
            nbM,
            k,
            numneighs,
            numneighs_masked,
            numneighs_inner_masked,
            f);
        const int cj        = neighs(neighbor->neighbors, ci, k, nbM, neighbor);
        const JData jd      = load2xnnJData(atom, cj);
        const RowMasks diag = load2xnnDiagMasks(atom->masks_2xnn_hn, ci, cj);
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
        if (cj < nlocal_clusters || param->method) {
            decrementJForces(&f[CJ_VECTOR3_BASE_INDEX(cj)], &p);
            if (energy) accumulateEnergies((CLUSTER_M / 2), &e, &p);
        } else if (energy) {
            accumulateEnergies((CLUSTER_M / 2), &e_half, &p);
        }
    }

    // Unmasked loop: pipelined loads (JPipe), and the tail of each entry (forces times
    // distances, i-force sums, j-force update) after the pair math of the next entry, so
    // these instructions do not wait in the scheduler for the whole chain of their entry
    PairForces prev;
    prev.tx = rowsZero();
    prev.ty = rowsZero();
    prev.tz = rowsZero();
    prev.fs = rowsZero();
    MD_FLOAT jf_dummy[3 * CLUSTER_N] __attribute__((aligned(64))) = { 0.0 };
    MD_FLOAT* prev_jf = jf_dummy; // ghost j-clusters get no reaction force
    JPipe jp;
    jPipeStart(&jp, atom, neighbor, ci, nbM, numneighs_masked, unmasked_inner_end);
    for (int k = numneighs_masked; k < unmasked_inner_end; k++) {
        prefetchAhead(atom,
            neighbor,
            ci,
            nbM,
            k - numneighs_masked + numneighs_inner_masked,
            numneighs,
            numneighs_masked,
            numneighs_inner_masked,
            f);
        int cj;
        const JData jd = jPipeAdvance(
            &jp, &cj, atom, neighbor, ci, nbM, k, unmasked_inner_end);
        const PairForces p = pairForcesUnscaled(
            (CLUSTER_M / 2), nrlj, energy, &ir, &jd, NULL, 0, pc, atom);

        scalePairForces((CLUSTER_M / 2), &prev);
        accumulateForces((CLUSTER_M / 2), &fx, &fy, &fz, &prev);
        decrementJForces(prev_jf, &prev);

        const int jlocal = cj < nlocal_clusters || param->method;
        if (energy) {
            if (jlocal) {
                accumulateEnergies((CLUSTER_M / 2), &e, &p);
            } else {
                accumulateEnergies((CLUSTER_M / 2), &e_half, &p);
            }
        }
        prev    = p;
        prev_jf = jlocal ? &f[CJ_VECTOR3_BASE_INDEX(cj)] : jf_dummy;
    }
    scalePairForces((CLUSTER_M / 2), &prev);
    accumulateForces((CLUSTER_M / 2), &fx, &fy, &fz, &prev);
    decrementJForces(prev_jf, &prev);

    incrementIForces(ci_f, &fx, &fy, &fz);
    if (energy) {
        reduceEnergies((CLUSTER_M / 2), &e, 1.0, ec, elj);
        reduceEnergies((CLUSTER_M / 2), &e_half, 0.5, ec, elj);
    }

    addStat(stats->calculated_forces, 1);
    addStat(stats->num_neighs, numneighs);
    addStat(stats->force_iters,
        (long long int)((double)numneighs * CLUSTER_M / CLUSTER_N));
}

double VARIANT_NAME(computeForceLJ2xnnHalfNeigh)(
    Parameter* param, Atom* atom, Neighbor* neighbor, Stats* stats)
{
    DEBUG_MESSAGE("computeForceLJ_2xnn begin\n");
    const PairConstants pc = pairConstants(param);
    const int energy       = param->compute_energy;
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
            const int half_lj = param->half_lj && atom->iclusters[ci].half_lj;
            if (!energy) {
                if (!half_lj) {
                    iClusterHalf2xnn(param,
                        atom,
                        neighbor,
                        stats,
                        &pc,
                        f,
                        ci,
                        (CLUSTER_M / 2),
                        0,
                        &ec,
                        &elj);
                } else {
                    iClusterHalf2xnn(param,
                        atom,
                        neighbor,
                        stats,
                        &pc,
                        f,
                        ci,
                        (CLUSTER_M / 2) / 2,
                        0,
                        &ec,
                        &elj);
                }
            } else {
                if (!half_lj) {
                    iClusterHalf2xnn(param,
                        atom,
                        neighbor,
                        stats,
                        &pc,
                        f,
                        ci,
                        (CLUSTER_M / 2),
                        1,
                        &ec,
                        &elj);
                } else {
                    iClusterHalf2xnn(param,
                        atom,
                        neighbor,
                        stats,
                        &pc,
                        f,
                        ci,
                        (CLUSTER_M / 2) / 2,
                        1,
                        &ec,
                        &elj);
                }
            }
        }
        threadForcesReduce(atom, nf);
        LIKWID_MARKER_STOP("force");
    }

    if (energy) {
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

    // Unmasked loop: pipelined loads (JPipe), and the tail of each entry (forces times
    // distances, i-force sums) after the pair math of the next entry
    PairForces prev;
    prev.tx = rowsZero();
    prev.ty = rowsZero();
    prev.tz = rowsZero();
    prev.fs = rowsZero();
    JPipe jp;
    jPipeStart(&jp, atom, neighbor, ci, nbM, numneighs_masked, unmasked_inner_end);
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
        int cj;
        const JData jd = jPipeAdvance(
            &jp, &cj, atom, neighbor, ci, nbM, k, unmasked_inner_end);
        const PairForces p = pairForcesUnscaled(
            (CLUSTER_M / 2), nrlj, energy, &ir, &jd, NULL, 0, pc, atom);
        (void)cj;

        scalePairForces((CLUSTER_M / 2), &prev);
        accumulateForces((CLUSTER_M / 2), &fx, &fy, &fz, &prev);
        if (energy) accumulateEnergies((CLUSTER_M / 2), &e, &p);
        prev = p;
    }
    scalePairForces((CLUSTER_M / 2), &prev);
    accumulateForces((CLUSTER_M / 2), &fx, &fy, &fz, &prev);

    incrementIForces(ci_f, &fx, &fy, &fz);
    // A full list has every pair twice
    if (energy) reduceEnergies((CLUSTER_M / 2), &e, 0.5, ec, elj);

    addStat(stats->calculated_forces, 1);
    addStat(stats->num_neighs, numneighs);
    addStat(stats->force_iters, (long long int)((double)numneighs));
}

double VARIANT_NAME(computeForceLJ2xnnFullNeigh)(
    Parameter* param, Atom* atom, Neighbor* neighbor, Stats* stats)
{
    DEBUG_MESSAGE("computeForceLJ_2xnn begin\n");
    const PairConstants pc = pairConstants(param);
    const int energy       = param->compute_energy;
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
            const int half_lj = param->half_lj && atom->iclusters[ci].half_lj;
            if (!energy) {
                if (!half_lj) {
                    iClusterFull2xnn(atom,
                        neighbor,
                        stats,
                        &pc,
                        ci,
                        (CLUSTER_M / 2),
                        0,
                        &ec,
                        &elj);
                } else {
                    iClusterFull2xnn(atom,
                        neighbor,
                        stats,
                        &pc,
                        ci,
                        (CLUSTER_M / 2) / 2,
                        0,
                        &ec,
                        &elj);
                }
            } else {
                if (!half_lj) {
                    iClusterFull2xnn(atom,
                        neighbor,
                        stats,
                        &pc,
                        ci,
                        (CLUSTER_M / 2),
                        1,
                        &ec,
                        &elj);
                } else {
                    iClusterFull2xnn(atom,
                        neighbor,
                        stats,
                        &pc,
                        ci,
                        (CLUSTER_M / 2) / 2,
                        1,
                        &ec,
                        &elj);
                }
            }
        }

        LIKWID_MARKER_STOP("force");
    }

    if (energy) {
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
