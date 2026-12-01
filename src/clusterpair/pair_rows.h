/*
 * Copyright (C)  NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of MD-Bench.
 * Use of this source code is governed by a LGPL-3.0
 * license that can be found in the LICENSE file.
 */
/* Pair interaction of a cluster pair for the SIMD cluster-pair kernels (4xN, 2xNN, 2xN).
 *
 * A kernel keeps the i-cluster in "rows": each row is a SIMD register pair of i-atom
 * data against the j-atom data of a vector (one atom broadcast in the 4xN and 2xN
 * kernels, two atoms in the two halves of the register in the 2xNN kernel). The kernels
 * only differ in how rows and j-data are loaded and how forces are reduced, the math is
 * the same and lives here:
 *
 *  - one 1/sqrt per pair gives 1/r and 1/r^2, and the cut-off (and, in the masked loop,
 *    the diagonal) mask is applied to 1/r only, which zeroes every term of the pair;
 *  - LJ is evaluated from pre-multiplied 6*C6 and 12*C12 as
 *    (12*C12 * r^-12 - 6*C6 * r^-6) / r^2, with the C6/C12 of a pair obtained as the
 *    product of per-atom values for the geometric combination rule;
 *  - electrostatics (reaction field or real-space Ewald) and molecular exclusions as in
 *    GROMACS' NBNxM kernels, see coulomb.h;
 *  - only the first nrlj rows have LJ (nrlj = nr / 2 for half-LJ i-clusters, -halflj);
 *  - with energies (-energy) the pair energies of every row, masked like the forces;
 *  - everything is computed phase by phase over the rows (all rows finish a phase before
 *    the next one starts), which hands the instruction scheduler independent work to fill
 *    the latency of every phase. The kernels written this way are 15-25% faster than the
 *    row after row formulation.
 *
 * The functions are always inlined, the number of rows, the number of LJ rows and the
 * exclusion and energy flags are compile-time constants at every call site.
 */
#ifndef __PAIR_ROWS_H_
#define __PAIR_ROWS_H_

#include <allocate.h>
#include <atom.h>
#include <coulomb.h>
#include <force.h>
#include <kernel_math.h>
#include <neighbor.h>
#include <parameter.h>
#include <simd.h>

#ifndef USE_REFERENCE_KERNEL

#define ROWS_MAX 4

#if defined(__GNUC__) || defined(__clang__)
#define MD_ALWAYS_INLINE static inline __attribute__((always_inline))
#else
#define MD_ALWAYS_INLINE static inline
#endif

typedef struct {
    MD_SIMD_FLOAT v[ROWS_MAX];
} Rows;

typedef struct {
    MD_SIMD_MASK v[ROWS_MAX];
} RowMasks;

typedef struct {
    MD_SIMD_INT v[ROWS_MAX];
} RowInts;

/* i-cluster data of every row */
typedef struct {
    Rows x, y, z;
    Rows q;       // charge times the Coulomb prefactor
    Rows a6, b12; // sqrt(6 C6) and sqrt(12 C12), geometric combination rule
    RowInts type; // type * ntypes, matrix combination rule
    RowInts mol;  // molecule index, exclusions
    RowInts id;   // original atom index, -1 for padding slots
} IRows;

/* j-cluster data of the vector */
typedef struct {
    MD_SIMD_FLOAT x, y, z;
    MD_SIMD_FLOAT q;
    MD_SIMD_FLOAT a6, b12;
    MD_SIMD_INT type;
    MD_SIMD_INT mol;
    MD_SIMD_INT id;
} JData;

/* Values that stay the same for the whole kernel call */
typedef struct {
    MD_SIMD_FLOAT cutsq;
    MD_SIMD_FLOAT minrsq;         // MIN_DISTANCE_SQ
    MD_SIMD_FLOAT c6, c12;        // 6 C6 and 12 C12 of the single atom type rule
    MD_SIMD_FLOAT sixth, twelfth; // LJ energy from 6 C6 and 12 C12
    CoulombSimd cs;
} PairConstants;

/* Forces of the pairs, already masked, as force * distance, and their energies */
typedef struct {
    Rows tx, ty, tz;
    Rows vc, vlj;
    Rows fs; // pairForcesUnscaled(): force / r, tx/ty/tz hold the distances
} PairForces;

static inline PairConstants pairConstants(const Parameter* param)
{
    PairConstants pc;
    const MD_FLOAT cutsq = param->cutforce * param->cutforce;
    pc.cutsq             = simd_real_broadcast(cutsq);
    pc.minrsq            = simd_real_broadcast(MIN_DISTANCE_SQ);
    // 6 C6 = 24 eps sigma^6, 12 C12 = 48 eps sigma^12
    pc.c6  = simd_real_broadcast(LJ_C6_FACTOR * param->epsilon * param->sigma6);
    pc.c12 = simd_real_broadcast(
        LJ_C12_FACTOR * param->epsilon * param->sigma6 * param->sigma6);
    pc.sixth   = simd_real_broadcast(1.0 / 6.0);
    pc.twelfth = simd_real_broadcast(1.0 / 12.0);
    pc.cs      = coulombSimdInit((Parameter*)param);
    return pc;
}

MD_ALWAYS_INLINE Rows rowsZero(void)
{
    Rows r;
    for (int i = 0; i < ROWS_MAX; i++) {
        r.v[i] = simd_real_zero();
    }
    return r;
}

MD_ALWAYS_INLINE Rows rowsAdd(const int nr, Rows a, Rows b)
{
    for (int i = 0; i < nr; i++) {
        a.v[i] = simd_real_add(a.v[i], b.v[i]);
    }
    return a;
}

/* Sum over the rows */
MD_ALWAYS_INLINE MD_SIMD_FLOAT rowsSum(const int nr, Rows a)
{
    MD_SIMD_FLOAT sum = a.v[0];
    for (int i = 1; i < nr; i++) {
        sum = simd_real_add(sum, a.v[i]);
    }
    return sum;
}

// Turns the result of pairForcesUnscaled() into forces: distance times force / r
MD_ALWAYS_INLINE void scalePairForces(const int nr, PairForces* p)
{
    for (int r = 0; r < nr; r++) {
        p->tx.v[r] = simd_real_mul(p->tx.v[r], p->fs.v[r]);
        p->ty.v[r] = simd_real_mul(p->ty.v[r], p->fs.v[r]);
        p->tz.v[r] = simd_real_mul(p->tz.v[r], p->fs.v[r]);
    }
}

/* Adds the forces of a cluster pair to the i-forces of the rows */
MD_ALWAYS_INLINE void accumulateForces(
    const int nr, Rows* fx, Rows* fy, Rows* fz, const PairForces* p)
{
    for (int r = 0; r < nr; r++) {
        fx->v[r] = simd_real_add(fx->v[r], p->tx.v[r]);
        fy->v[r] = simd_real_add(fy->v[r], p->ty.v[r]);
        fz->v[r] = simd_real_add(fz->v[r], p->tz.v[r]);
    }
}

/* force (positive for repulsion) of the pairs of nr rows of the i-cluster with the
 * j-vector; diag is the mask of the pairs to skip because they are the pair of an atom
 * with itself or already counted from the other side (NULL for none) and excl selects
 * the molecular exclusions */
// nrlj: rows with LJ (half-LJ i-clusters have nr / 2); energy: also compute energies.
// Returns the distances in tx/ty/tz and force / r in fs, scalePairForces() multiplies them
MD_ALWAYS_INLINE PairForces pairForcesUnscaled(const int nr,
    const int nrlj,
    const int energy,
    const IRows* ir,
    const JData* jd,
    const RowMasks* diag,
    const int excl,
    const PairConstants* pc,
    const Atom* atom)
{
    Rows dx, dy, dz, rsq, cutsq, c6, c12, rinv, rinvsq, six, frlj, force;
    RowMasks wm;
    PairForces out;

    for (int r = 0; r < nr; r++) {
        dx.v[r] = simd_real_sub(ir->x.v[r], jd->x);
        dy.v[r] = simd_real_sub(ir->y.v[r], jd->y);
        dz.v[r] = simd_real_sub(ir->z.v[r], jd->z);
    }
    for (int r = 0; r < nr; r++) {
        rsq.v[r] = simd_real_fma(dx.v[r],
            dx.v[r],
            simd_real_fma(dy.v[r], dy.v[r], simd_real_mul(dz.v[r], dz.v[r])));
    }

#if LJ_COMB_RULE == LJ_COMB_MATRIX
    for (int r = 0; r < nr; r++) {
        const MD_SIMD_INT tvec = simd_i32_add(ir->type.v[r], jd->type);
        cutsq.v[r] = simd_real_gather(tvec, atom->cutforcesq, sizeof(MD_FLOAT));
        c6.v[r]    = simd_real_gather(tvec, atom->ljc6x6, sizeof(MD_FLOAT));
        c12.v[r]   = simd_real_gather(tvec, atom->ljc12x12, sizeof(MD_FLOAT));
    }
#elif LJ_COMB_RULE == LJ_COMB_GEOM
    for (int r = 0; r < nr; r++) {
        cutsq.v[r] = pc->cutsq;
        c6.v[r]    = simd_real_mul(ir->a6.v[r], jd->a6);
        c12.v[r]   = simd_real_mul(ir->b12.v[r], jd->b12);
    }
#else
    for (int r = 0; r < nr; r++) {
        cutsq.v[r] = pc->cutsq;
        c6.v[r]    = pc->c6;
        c12.v[r]   = pc->c12;
    }
#endif

    for (int r = 0; r < nr; r++) {
        wm.v[r] = simd_mask_cond_lt(rsq.v[r], cutsq.v[r]);
        if (diag != NULL) {
            wm.v[r] = simd_mask_and(diag->v[r], wm.v[r]);
        }
        const MD_SIMD_MASK valid_i = simd_mask_not(
            simd_mask_i32_cond_eq(ir->id.v[r], simd_i32_broadcast(-1)));
        // Unmasked loop: padding j-atoms sit at CLUSTER_PAD_COORD and fail the cut-off test
        if (diag == NULL) {
            wm.v[r] = simd_mask_and(wm.v[r], valid_i);
            continue;
        }
        const MD_SIMD_MASK valid_j = simd_mask_not(
            simd_mask_i32_cond_eq(jd->id, simd_i32_broadcast(-1)));
        wm.v[r] = simd_mask_and(wm.v[r], simd_mask_and(valid_i, valid_j));
    }

#ifndef NO_CLUSTER_RSQ_CLAMP
    // Clamp after the cut-off check, like GROMACS: two padding atoms are at the same
    // point. The masked lanes are zeroed below, so this only matters for real atoms
    // closer than sqrt(MIN_DISTANCE_SQ) (CLUSTER_RSQ_CLAMP=false removes it).
    for (int r = 0; r < nr; r++) {
        rsq.v[r] = simd_real_max(rsq.v[r], pc->minrsq);
    }
#endif

#if COULOMB_RULE == COULOMB_NONE
    // Without electrostatics only 1/r^2 is needed, which is cheaper than via 1/r
    for (int r = 0; r < nr; r++) {
        rinvsq.v[r] = simd_real_select_by_mask(SIMD_RECIPROCAL(rsq.v[r]), wm.v[r]);
    }
#else
    for (int r = 0; r < nr; r++) {
        rinv.v[r] = simd_real_select_by_mask(SIMD_RSQRT(rsq.v[r]), wm.v[r]);
    }
    for (int r = 0; r < nr; r++) {
        rinvsq.v[r] = simd_real_mul(rinv.v[r], rinv.v[r]);
    }
#endif

    RowMasks interact;
    if (excl) {
        for (int r = 0; r < nr; r++) {
            interact.v[r] = simd_mask_not(simd_mask_i32_cond_eq(ir->mol.v[r], jd->mol));
        }
    }
    for (int r = 0; r < nrlj; r++) {
        six.v[r] = simd_real_mul(rinvsq.v[r], simd_real_mul(rinvsq.v[r], rinvsq.v[r]));
        if (excl) {
            six.v[r] = simd_real_select_by_mask(six.v[r], interact.v[r]);
        }
    }

    for (int r = 0; r < nrlj; r++) {
        frlj.v[r] = simd_real_mul(six.v[r],
            simd_real_sub(simd_real_mul(c12.v[r], six.v[r]), c6.v[r]));
    }
    for (int r = nrlj; r < nr; r++) {
        frlj.v[r] = simd_real_zero();
    }
    if (energy) {
        // (12 C12 r^-12) / 12 - (6 C6 r^-6) / 6
        for (int r = 0; r < nrlj; r++) {
            out.vlj.v[r] = simd_real_mul(six.v[r],
                simd_real_sub(
                    simd_real_mul(simd_real_mul(c12.v[r], pc->twelfth), six.v[r]),
                    simd_real_mul(c6.v[r], pc->sixth)));
        }
        for (int r = nrlj; r < nr; r++) {
            out.vlj.v[r] = simd_real_zero();
        }
    }

#if COULOMB_RULE != COULOMB_NONE
    Rows rinv_coul;
    for (int r = 0; r < nr; r++) {
        rinv_coul.v[r] = excl ? simd_real_select_by_mask(rinv.v[r], interact.v[r])
                              : rinv.v[r];
    }
    Rows fcoul;
#if COULOMB_RULE == COULOMB_RF
    for (int r = 0; r < nr; r++) {
        const MD_SIMD_FLOAT qq = simd_real_select_by_mask(
            simd_real_mul(ir->q.v[r], jd->q),
            wm.v[r]);
        fcoul.v[r] = simd_real_mul(qq,
            simd_real_sub(simd_real_mul(rinv_coul.v[r], rinvsq.v[r]), pc->cs.k_rf2));
        if (energy) {
            // qq (1/r + k_rf r^2 - c_rf), qq is masked
            out.vc.v[r] = simd_real_mul(qq,
                simd_real_sub(simd_real_fma(pc->cs.k_rf, rsq.v[r], rinv_coul.v[r]),
                    pc->cs.c_rf));
        }
    }
#elif COULOMB_RULE == COULOMB_EWALD
    Rows brsq;
    // The correction starts from the unmasked r^2 (the cut-off compare is not on its
    // chain), beta goes into beta^3 r^2 alongside, the force is masked at the end
    for (int r = 0; r < nr; r++) {
        brsq.v[r] = simd_real_mul(pc->cs.beta2, rsq.v[r]);
    }
    for (int r = 0; r < nr; r++) {
        const MD_SIMD_FLOAT bbrsq = simd_real_mul(pc->cs.beta, brsq.v[r]);
        fcoul.v[r]                = simd_real_mul(simd_real_mul(ir->q.v[r], jd->q),
            simd_real_mul(
                simd_real_fma(pmeForceCorrectionSimd(brsq.v[r]), bbrsq, rinv_coul.v[r]),
                rinvsq.v[r]));
        fcoul.v[r] = simd_real_select_by_mask(fcoul.v[r], wm.v[r]);
    }
    if (energy) {
        // qq (1/r - erf(beta r)/r), masked for the cut-off and the diagonal
        for (int r = 0; r < nr; r++) {
            const MD_SIMD_FLOAT vcorr = simd_real_mul(pc->cs.beta,
                pmePotentialCorrectionSimd(brsq.v[r]));
            out.vc.v[r]               = simd_real_select_by_mask(
                simd_real_mul(simd_real_mul(ir->q.v[r], jd->q),
                    simd_real_sub(rinv_coul.v[r], vcorr)),
                wm.v[r]);
        }
    }
#else
    // Tabulated Ewald correction, r = 0 for masked pairs gives no correction
    for (int r = 0; r < nr; r++) {
        const MD_SIMD_FLOAT rr = simd_real_mul(rsq.v[r], rinv.v[r]);
        const MD_SIMD_FLOAT qq = simd_real_mul(ir->q.v[r], jd->q);
        MD_SIMD_FLOAT vcorr;
        const MD_SIMD_FLOAT fc = ewaldTableSimd(&pc->cs, rr, energy ? &vcorr : NULL);
        fcoul.v[r]             = simd_real_mul(qq,
            simd_real_mul(simd_real_sub(rinv_coul.v[r], simd_real_mul(fc, rr)),
                rinvsq.v[r]));
        if (energy) {
            out.vc.v[r] = simd_real_select_by_mask(
                simd_real_mul(qq, simd_real_sub(rinv_coul.v[r], vcorr)),
                wm.v[r]);
        }
    }
#endif
    for (int r = 0; r < nr; r++) {
        force.v[r] = simd_real_fma(frlj.v[r], rinvsq.v[r], fcoul.v[r]);
    }
#else
    for (int r = 0; r < nr; r++) {
        force.v[r] = simd_real_mul(frlj.v[r], rinvsq.v[r]);
    }
    if (energy) {
        for (int r = 0; r < nr; r++) {
            out.vc.v[r] = simd_real_zero();
        }
    }
#endif

    // The padding atoms of a cluster are far away but finite (CLUSTER_PAD_COORD) and the
    // distance is clamped, so the force of a masked pair is exactly zero
    out.tx = dx;
    out.ty = dy;
    out.tz = dz;
    out.fs = force;

    (void)atom;
    (void)excl;
    (void)pc;
    (void)energy;
    return out;
}

// Forces of the pairs (distance times force / r), see pairForcesUnscaled()
MD_ALWAYS_INLINE PairForces pairForces(const int nr,
    const int nrlj,
    const int energy,
    const IRows* ir,
    const JData* jd,
    const RowMasks* diag,
    const int excl,
    const PairConstants* pc,
    const Atom* atom)
{
    PairForces p = pairForcesUnscaled(nr, nrlj, energy, ir, jd, diag, excl, pc, atom);
    scalePairForces(nr, &p);
    return p;
}

// Coulomb and LJ energies of the rows, summed per i-cluster and reduced once
typedef struct {
    Rows vc, vlj;
} RowEnergies;

MD_ALWAYS_INLINE RowEnergies rowEnergiesZero(void)
{
    RowEnergies e;
    e.vc  = rowsZero();
    e.vlj = rowsZero();
    return e;
}

MD_ALWAYS_INLINE void accumulateEnergies(
    const int nr, RowEnergies* e, const PairForces* p)
{
    e->vc  = rowsAdd(nr, e->vc, p->vc);
    e->vlj = rowsAdd(nr, e->vlj, p->vlj);
}

/* Adds the energies of the rows to *ec and *elj, times w */
MD_ALWAYS_INLINE void reduceEnergies(
    const int nr, const RowEnergies* e, const double w, double* ec, double* elj)
{
    *ec += w * simd_real_h_reduce_sum(rowsSum(nr, e->vc));
    *elj += w * simd_real_h_reduce_sum(rowsSum(nr, e->vlj));
}

/* Clears the forces of the local clusters and, for kernels that write reaction forces
 * into them, of the ghost clusters */
static inline void zeroForces(Atom* atom, const int ghosts)
{
    for (int ci = 0; ci < atom->Nclusters_local; ci++) {
        MD_FLOAT* ci_f = &atom->cl_f[CI_VECTOR3_BASE_INDEX(ci)];
        for (int cii = 0; cii < atom->iclusters[ci].natoms; cii++) {
            ci_f[CL_X_INDEX_3D(cii)] = 0.0;
            ci_f[CL_Y_INDEX_3D(cii)] = 0.0;
            ci_f[CL_Z_INDEX_3D(cii)] = 0.0;
        }
    }

    if (ghosts) {
        for (int cg = atom->ncj; cg < atom->ncj + atom->Nclusters_ghost; cg++) {
            MD_FLOAT* cj_f = &atom->cl_f[CJ_VECTOR3_BASE_INDEX(cg)];
            for (int cjj = 0; cjj < atom->jclusters[cg].natoms; cjj++) {
                cj_f[CL_X_INDEX_3D(cjj)] = 0.0;
                cj_f[CL_Y_INDEX_3D(cjj)] = 0.0;
                cj_f[CL_Z_INDEX_3D(cjj)] = 0.0;
            }
        }
    }
}

/* j-cluster data prefetch, a few list entries ahead: the list is an indirection into
 * data that does not fit the L1 cache. The copy of the kernels without it (the
 * *_noprefetch.c wrappers define KERNEL_NO_PREFETCH) runs with --no-prefetch */
#define PREFETCH_READ     0
#define PREFETCH_WRITE    1
#define PREFETCH_LOCALITY 3 // keep in all cache levels
#define CACHE_LINE_BYTES  64

#ifndef KERNEL_PREFETCH_DIST
#define KERNEL_PREFETCH_DIST 3
#endif

/* f: the force array the kernel writes j-forces into (NULL: none, full lists) */
MD_ALWAYS_INLINE void prefetchJ(const Atom* atom, const int cj, const MD_FLOAT* f)
{
#ifndef KERNEL_NO_PREFETCH
    const char* px = (const char*)&atom->cl_x[CJ_VECTOR3_BASE_INDEX(cj)];
    __builtin_prefetch(px, PREFETCH_READ, PREFETCH_LOCALITY);
    __builtin_prefetch(px + CACHE_LINE_BYTES, PREFETCH_READ, PREFETCH_LOCALITY);
    if (f != NULL) {
        const char* pf = (const char*)&f[CJ_VECTOR3_BASE_INDEX(cj)];
        __builtin_prefetch(pf, PREFETCH_WRITE, PREFETCH_LOCALITY);
        __builtin_prefetch(pf + CACHE_LINE_BYTES, PREFETCH_WRITE, PREFETCH_LOCALITY);
    }
#if LJ_COMB_RULE == LJ_COMB_GEOM
    __builtin_prefetch(&atom->cl_sqrt6c6[CJ_SCALAR_BASE_INDEX(cj)],
        PREFETCH_READ,
        PREFETCH_LOCALITY);
    __builtin_prefetch(&atom->cl_sqrt12c12[CJ_SCALAR_BASE_INDEX(cj)],
        PREFETCH_READ,
        PREFETCH_LOCALITY);
#endif
#if COULOMB_RULE != COULOMB_NONE
    __builtin_prefetch(&atom->cl_q[CJ_SCALAR_BASE_INDEX(cj)],
        PREFETCH_READ,
        PREFETCH_LOCALITY);
#endif
#else
    (void)atom;
    (void)cj;
    (void)f;
#endif
}

/* Prefetch the j-cluster KERNEL_PREFETCH_DIST entries after position pos in the order a
 * kernel visits the pruned list: the inner masked entries [0, inner_masked) first, then
 * the inner unmasked entries that start at index masked. The outer (pruned) entries in
 * between are skipped, the prefetch crosses from the masked into the unmasked loop. */
MD_ALWAYS_INLINE void prefetchAhead(const Atom* atom,
    const Neighbor* neighbor,
    const int ci,
    const int nbM,
    const int pos,
    const int numneighs,
    const int masked,
    const int inner_masked,
    const MD_FLOAT* f)
{
#ifndef KERNEL_NO_PREFETCH
    const int p = pos + KERNEL_PREFETCH_DIST;
    if (p < numneighs) {
        const int k = p < inner_masked ? p : p - inner_masked + masked;
        prefetchJ(atom, neighs(neighbor->neighbors, ci, k, nbM, neighbor), f);
    }
#else
    (void)atom;
    (void)neighbor;
    (void)ci;
    (void)nbM;
    (void)pos;
    (void)numneighs;
    (void)masked;
    (void)inner_masked;
    (void)f;
#endif
}

/* Type-pair tables of 6*C6 and 12*C12 of the matrix combination rule, built on first use
 */
#if LJ_COMB_RULE == LJ_COMB_MATRIX
static inline void setupTypePairC6C12(Atom* atom)
{
    if (atom->ljc6x6 != NULL) {
        return;
    }
    const int n2   = atom->ntypes * atom->ntypes;
    atom->ljc6x6   = (MD_FLOAT*)allocate(ALIGNMENT, n2 * sizeof(MD_FLOAT));
    atom->ljc12x12 = (MD_FLOAT*)allocate(ALIGNMENT, n2 * sizeof(MD_FLOAT));
    for (int i = 0; i < n2; i++) {
        const MD_FLOAT s6 = atom->sigma6[i];
        atom->ljc6x6[i]   = LJ_C6_FACTOR * atom->epsilon[i] * s6;
        atom->ljc12x12[i] = LJ_C12_FACTOR * atom->epsilon[i] * s6 * s6;
    }
}
#endif

#endif /* !USE_REFERENCE_KERNEL */

#endif
