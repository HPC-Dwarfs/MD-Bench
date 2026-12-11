/*
 * Copyright (C)  NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of MD-Bench.
 * Use of this source code is governed by a LGPL-3.0
 * license that can be found in the LICENSE file.
 */
#include <stdio.h>
#include <stdlib.h>

#include <atom.h>
#include <device.h>
#include <force.h>
#include <neighbor.h>
#include <parameter.h>
#include <stats.h>
#include <timing.h>
#include <util.h>

#ifdef CUDA_TARGET
// Device copies of the lists and positions (force_lj_cuda_common.cu)
extern MD_FLOAT* cuda_cl_x;
extern int* cuda_neighbors;
extern unsigned int* cuda_neighbors_imask;
extern int* cuda_numneigh_inner;
// Cluster c and atom slot s of the GPU layouts (i- and j-clusters index alike, M == N)
#define POS_X(c, s)    (CJ_VECTOR_BASE_INDEX(c) + CL_X_INDEX(s))
#define POS_Y(c, s)    (CJ_VECTOR_BASE_INDEX(c) + CL_Y_INDEX(s))
#define POS_Z(c, s)    (CJ_VECTOR_BASE_INDEX(c) + CL_Z_INDEX(s))
#define ID_I(c, s)     (CJ_SCALAR_BASE_INDEX(c) + (s))
#define POSI_X(c, s)   POS_X(c, s)
#define POSI_Y(c, s)   POS_Y(c, s)
#define POSI_Z(c, s)   POS_Z(c, s)
#else
#define POSI_X(c, s) (CI_VECTOR3_BASE_INDEX(c) + CL_X_INDEX_3D(s))
#define POSI_Y(c, s) (CI_VECTOR3_BASE_INDEX(c) + CL_Y_INDEX_3D(s))
#define POSI_Z(c, s) (CI_VECTOR3_BASE_INDEX(c) + CL_Z_INDEX_3D(s))
#define POS_X(c, s)  (CJ_VECTOR3_BASE_INDEX(c) + CL_X_INDEX_3D(s))
#define POS_Y(c, s)  (CJ_VECTOR3_BASE_INDEX(c) + CL_Y_INDEX_3D(s))
#define POS_Z(c, s)  (CJ_VECTOR3_BASE_INDEX(c) + CL_Z_INDEX_3D(s))
#define ID_I(c, s)   (CI_SCALAR_BASE_INDEX(c) + (s))
#endif
#define ID_J(c, s) (CJ_SCALAR_BASE_INDEX(c) + (s))

typedef struct {
    long long within, outside;
} PairCount;

// Not a self (or, with half lists, mirrored) pair, the condition of the reference kernels
static inline int offDiagonal(int ci, int cii, int cj, int cjj, int half)
{
#if CLUSTER_M == CLUSTER_N
    return half ? (CJ0_FROM_CI(ci) != cj || cii < cjj)
                : (CJ0_FROM_CI(ci) != cj || cii != cjj);
#elif CLUSTER_M < CLUSTER_N
    const int ii = cii + CLUSTER_M * (ci & 0x1);
    return half ? (CJ0_FROM_CI(ci) != cj || ii < cjj)
                : (CJ0_FROM_CI(ci) != cj || ii != cjj);
#else
    return half ? (CJ0_FROM_CI(ci) != cj || cii < cjj) &&
                      (CJ1_FROM_CI(ci) != cj || cii < cjj + CLUSTER_N)
                : (CJ0_FROM_CI(ci) != cj || cii != cjj) &&
                      (CJ1_FROM_CI(ci) != cj || cii != cjj + CLUSTER_N);
#endif
}

// Counts the pair of one kernel lane; masked pairs (padding, diagonal) count as neither
static inline void countPair(const Atom* atom,
    const MD_FLOAT* cl_x,
    const Parameter* param,
    int ci,
    int cii,
    int cj,
    int cjj,
    int active,
    PairCount* pc)
{
    const int si = ID_I(ci, cii), sj = ID_J(cj, cjj);
    if (!active || atom->cl_id[si] < 0 || atom->cl_id[sj] < 0) {
        return;
    }
    const MD_FLOAT delx = cl_x[POSI_X(ci, cii)] - cl_x[POS_X(cj, cjj)];
    const MD_FLOAT dely = cl_x[POSI_Y(ci, cii)] - cl_x[POS_Y(cj, cjj)];
    const MD_FLOAT delz = cl_x[POSI_Z(ci, cii)] - cl_x[POS_Z(cj, cjj)];
    const MD_FLOAT rsq  = delx * delx + dely * dely + delz * delz;
    const MD_FLOAT cut  = param->lj_comb_rule == LJ_COMB_MATRIX
                              ? atom->cutforcesq[atom->cl_t[si] * atom->ntypes +
                                                 atom->cl_t[sj]]
                              : param->cutforce * param->cutforce;
    if (rsq < cut) {
        pc->within++;
    } else {
        pc->outside++;
    }
}

// The j-cluster list of each i-cluster in visit order, for the overlap of the lists
static void sampleReuse(const Atom* atom,
    const Neighbor* neighbor,
    const int* numneigh,
    Stats* stats)
{
    const int nci     = atom->Nclusters_local;
    long long* rowptr = (long long*)malloc((nci + 1) * sizeof(long long));
    rowptr[0]         = 0;
    for (int ci = 0; ci < nci; ci++) {
        rowptr[ci + 1] = rowptr[ci] + numneigh[ci];
    }
    int* items = (int*)malloc((rowptr[nci] > 0 ? rowptr[nci] : 1) * sizeof(int));
#pragma omp parallel for schedule(static)
    for (int ci = 0; ci < nci; ci++) {
        for (int v = 0; v < numneigh[ci]; v++) {
#if !defined(CUDA_TARGET) && !defined(CLUSTERPAIR_KERNEL_REF)
            const int nim = neighbor->numneigh_inner_masked[ci];
            const int k   = v < nim ? v : neighbor->numneigh_masked[ci] + (v - nim);
#else
            const int k = v;
#endif
            items[rowptr[ci] + v] = neighs(neighbor->neighbors, ci, k, nci, neighbor);
        }
    }

    // i-cluster ci in the j-cluster index space, for the index distance
    int* row_item = (int*)malloc((nci > 0 ? nci : 1) * sizeof(int));
    for (int ci = 0; ci < nci; ci++) {
        row_item[ci] = get_ncj_from_nci(ci);
    }
    computeReuse(&stats->reuse, nci, rowptr, items, row_item, get_ncj_from_nci(nci));
    computeBalance(&stats->balance, nci, rowptr, 1);
    free(row_item);
    stats->reuse.locals += atom->Nlocal;
    stats->reuse.ghosts += atom->Nghost;
    free(rowptr);
    free(items);
}

#define ADD_J(name, load, store)                                                         \
    statsAddData(s->entry_data,                                                          \
        sizeof(s->entry_data),                                                           \
        &s->entry_bytes,                                                                 \
        &s->entry_store,                                                                 \
        name,                                                                            \
        load,                                                                            \
        store)
#define ADD_I(name, load, store)                                                         \
    statsAddData(s->row_data,                                                            \
        sizeof(s->row_data),                                                             \
        &s->row_bytes,                                                                   \
        &s->row_store,                                                                   \
        name,                                                                            \
        load,                                                                            \
        store)

// The data the kernels load and store per list entry (j-cluster) and per i-cluster
static void describeData(
    const Parameter* param, const Atom* atom, const Neighbor* neighbor, Stats* s)
{
    const double F   = sizeof(MD_FLOAT);
    const int I      = sizeof(int);
    const int N      = CLUSTER_N, M = CLUSTER_M;
    const int half   = neighbor->half_neigh;
    const int matrix = param->lj_comb_rule == LJ_COMB_MATRIX;
    const int geom   = param->lj_comb_rule == LJ_COMB_GEOM;
    const int coul   = COULOMB_RULE != COULOMB_NONE;
    const int excl   = atom->molsize > 1;
    s->entry_bytes = s->row_bytes = s->entry_store = s->row_store = 0.0;
    s->entry_data[0] = s->row_data[0] = '\0';
    snprintf(s->entry_kind, sizeof(s->entry_kind), "j-cluster of %d atoms", N);

    ADD_J("index", I, 0);
#ifdef CUDA_TARGET
    ADD_J("interaction mask", param->super_clustering ? I : 0, 0);
#endif
    ADD_J("positions", N * ATOM_DIM * F, 0);
    ADD_J("atom ids", N * I, 0);
    ADD_J("types", matrix ? N * I : 0, 0);
    ADD_J("LJ parameters", geom ? N * 2 * F : 0, 0);
    ADD_J("charges", coul ? N * F : 0, 0);
    ADD_J("molecule ids", excl ? N * I : 0, 0);
    // Half lists update the j forces: a load and a store
    ADD_J("forces (load+store)", half ? N * 3 * F : 0, half ? N * 3 * F : 0);

    ADD_I("positions", M * ATOM_DIM * F, 0);
    ADD_I("atom ids", M * I, 0);
    ADD_I("types", matrix ? M * I : 0, 0);
    ADD_I("LJ parameters", geom ? M * 2 * F : 0, 0);
    ADD_I("charges", coul ? M * F : 0, 0);
    ADD_I("molecule ids", excl ? M * I : 0, 0);
    ADD_I(half ? "forces (load+store)" : "forces (store)",
        half ? M * 3 * F : 0,
        M * 3 * F);
    ADD_I("count", I, 0);

    // Resident bytes per slot: each array once; full lists store no ghost or j forces
    s->atom_bytes  = (ATOM_DIM + 3) * F + I + (matrix ? I : 0) + (geom ? 2 * F : 0) +
                    (coul ? F : 0) + (excl ? I : 0);
    s->ghost_bytes = s->atom_bytes - (half ? 0 : 3 * F);
    s->jitem_bytes = N * s->ghost_bytes;
    s->pos_stride  = N * ATOM_DIM * F;
    // Flops: pairForces() in the SIMD kernels, pairForceScalar() in the others
#if defined(CUDA_TARGET) || defined(CLUSTERPAIR_KERNEL_REF)
    s->flops_pair = param->force_field == FF_LJ ? pairFlops(0, geom, half) : 0;
#else
    s->flops_pair = param->force_field == FF_LJ ? pairFlops(1, geom, half) : 0;
#endif
    s->flops_dist = s->flops_pair > 0 ? 8 : 0;
}

#ifndef CUDA_TARGET
// The ghost-ghost pairs of the eight-shell method (computeForceGhostShell(), scalar)
static void replayShell(
    const Parameter* param, const Atom* atom, const Neighbor* neighbor, Stats* s)
{
    const int matrix     = param->lj_comb_rule == LJ_COMB_MATRIX;
    const MD_FLOAT cutsq = param->cutforce * param->cutforce;
    const MD_FLOAT* cl_x = atom->cl_x;
    const int nshell     = neighbor->Nshell;
    long long entries = 0, pairs = 0, within = 0;
    for (int ic = 0; ic < nshell; ic++) {
        const int cs = neighbor->listshell[ic];
        for (int k = 0; k < neighbor->numNeighShell[ic]; k++) {
            const int cj = neighshell(neighbor->neighshell, ic, k, neighbor->maxneighs);
            for (int css = 0; css < CLUSTER_N; css++) {
                const int si = ID_J(cs, css);
                if (atom->cl_id[si] < 0) {
                    continue;
                }
                for (int cjj = 0; cjj < CLUSTER_N; cjj++) {
                    const int sj = ID_J(cj, cjj);
                    if (atom->cl_id[sj] < 0) {
                        continue;
                    }
                    const MD_FLOAT delx = cl_x[POS_X(cs, css)] - cl_x[POS_X(cj, cjj)];
                    const MD_FLOAT dely = cl_x[POS_Y(cs, css)] - cl_x[POS_Y(cj, cjj)];
                    const MD_FLOAT delz = cl_x[POS_Z(cs, css)] - cl_x[POS_Z(cj, cjj)];
                    const MD_FLOAT rsq  = delx * delx + dely * dely + delz * delz;
                    const MD_FLOAT cut  = matrix
                                              ? atom->cutforcesq[atom->cl_t[si] *
                                                                    atom->ntypes +
                                                                atom->cl_t[sj]]
                                              : cutsq;
                    pairs++;
                    within += rsq < cut;
                }
            }
        }
        entries += neighbor->numNeighShell[ic];
    }
    // A shell cluster is a j-cluster: the data of a list entry, its listshell index
    // instead of the list index, and its count
    const double I = sizeof(int);
    statsAddShell(s,
        nshell,
        entries,
        pairs,
        within,
        (nshell + entries) * s->entry_bytes + nshell * I,
        (nshell + entries) * s->entry_store,
        (entries + 2.0 * nshell) * I,
        param->lj_comb_rule == LJ_COMB_GEOM);
}
#endif

// Replays one force call: the entries the kernel visits and its M x N lanes per pair
void computeStats(
    Parameter* param, Atom* atom, Neighbor* neighbor, Stats* stats, int rebuilt)
{
    // With MPI all ranks start and end the statistics together (see force_wait)
    stats->force_wait += statsBarrier();
    const double S   = getTimeStamp();
    const int nci    = atom->Nclusters_local;
    const int half   = neighbor->half_neigh;
    const int MN     = CLUSTER_M * CLUSTER_N;
    const int* numneigh;
    const int* neighbors;
    const MD_FLOAT* cl_x;
    Neighbor nb = *neighbor;

#ifdef CUDA_TARGET
    // The pruned lists and the positions are on the device
    const int warp      = deviceWarpSize();
    const int super     = param->super_clustering;
    const int ref       = param->ref_kernel;
    const int iter_cp   = (MN + warp - 1) / warp; // warp iterations per cluster pair
    const size_t nlist  = (size_t)nci * neighbor->maxneighs;
    const size_t nslots = ((size_t)nci * SCLUSTER_SIZE + atom->Nclusters_ghost + 1) *
                          CLUSTER_M * ATOM_DIM;
    int* h_numneigh        = (int*)malloc(nci * sizeof(int));
    int* h_neighbors       = (int*)malloc(nlist * sizeof(int));
    unsigned int* h_imask  = super ? (unsigned int*)malloc(nlist * sizeof(unsigned int))
                                   : NULL;
    MD_FLOAT* h_cl_x       = (MD_FLOAT*)malloc(nslots * sizeof(MD_FLOAT));
    memcpyFromGPU(h_numneigh, cuda_numneigh_inner, nci * sizeof(int));
    memcpyFromGPU(h_neighbors, cuda_neighbors, nlist * sizeof(int));
    memcpyFromGPU(h_cl_x, cuda_cl_x, nslots * sizeof(MD_FLOAT));
    if (super) {
        memcpyFromGPU(h_imask, cuda_neighbors_imask, nlist * sizeof(unsigned int));
        nb.neighbors_imask = h_imask;
    }
    nb.neighbors = h_neighbors;
    numneigh     = h_numneigh;
    neighbors    = h_neighbors;
    cl_x         = h_cl_x;
    const int width = warp;
    snprintf(stats->model,
        sizeof(stats->model),
        "GPU %s%s kernel (%dx%d clusters), %d threads per cluster pair, warps of %d "
        "lanes",
        super ? "super-cluster" : "gpusimple",
        ref ? " reference" : "",
        CLUSTER_M,
        CLUSTER_N,
        MN,
        warp);
#else
#ifdef CLUSTERPAIR_KERNEL_REF
    // Plain C: each real i-atom loops over the N atoms of the j-cluster
    const int width   = VECTOR_WIDTH;
    const int iter_jn = (CLUSTER_N + VECTOR_WIDTH - 1) / VECTOR_WIDTH;
    snprintf(stats->model,
        sizeof(stats->model),
        "%s kernel (%dx%d clusters), j-cluster loop auto-vectorized (assuming %s, %d "
        "%s)",
        KERNEL_NAME,
        CLUSTER_M,
        CLUSTER_N,
        STATS_ISA_NAME,
        VECTOR_WIDTH,
        STATS_LANES(VECTOR_WIDTH));
#else
    // SIMD kernels: M x N lanes per cluster pair, VECTOR_WIDTH per instruction
    const int width = VECTOR_WIDTH;
    snprintf(stats->model,
        sizeof(stats->model),
        "%s kernel (%dx%d clusters), %s, %d lanes",
        KERNEL_NAME,
        CLUSTER_M,
        CLUSTER_N,
        STATS_ISA_NAME,
        VECTOR_WIDTH);
#endif
    numneigh  = neighbor->numneigh_inner;
    neighbors = neighbor->neighbors;
    cl_x      = atom->cl_x;
#endif

    long long entries = 0, cpairs = 0, cpairs_within = 0, iters = 0, lanes = 0;
    long long within = 0, outside = 0, nolj_lanes = 0, nolj_within = 0;

#pragma omp parallel for schedule(static) reduction(+ : entries, cpairs, cpairs_within,  \
        iters, lanes, within, outside, nolj_lanes, nolj_within)
    for (int ci = 0; ci < nci; ci++) {
        const Neighbor* neighbor = &nb;
#if !defined(CUDA_TARGET) && !defined(CLUSTERPAIR_KERNEL_REF)
        // Half-LJ i-clusters (-halflj): the SIMD kernels skip LJ for the second half rows
        const int half_lj = param->half_lj && atom->iclusters[ci].half_lj;
#else
        const int half_lj = 0;
#endif
#ifdef CUDA_TARGET
        const int nvisit = numneigh[ci];
#elif defined(CLUSTERPAIR_KERNEL_REF)
        const int nvisit = numneigh[ci];
#else
        // The SIMD kernels visit the inner masked and then the inner unmasked entries
        const int nmasked       = neighbor->numneigh_masked[ci];
        const int ninner_masked = neighbor->numneigh_inner_masked[ci];
        const int nvisit        = numneigh[ci];
#endif

        for (int v = 0; v < nvisit; v++) {
#if !defined(CUDA_TARGET) && !defined(CLUSTERPAIR_KERNEL_REF)
            const int k = v < ninner_masked ? v : nmasked + (v - ninner_masked);
#else
            const int k = v;
#endif
            const int cj = neighs(neighbors, ci, k, nci, neighbor);
            entries++;

#if defined(CUDA_TARGET)
            if (super) {
                // Sub-clusters of super-cluster ci against j-cluster cj
                const unsigned int imask = neighs(neighbor->neighbors_imask,
                    ci,
                    k,
                    nci,
                    neighbor);
                const int ncj_local = nci * SCLUSTER_SIZE;
                const int cj_real   = (half && cj >= ncj_local)
                                          ? atom->border_map[cj - ncj_local]
                                          : cj;
                for (int sci_ci = 0; sci_ci < SCLUSTER_SIZE; sci_ci++) {
                    const int sub = ci * SCLUSTER_SIZE + sci_ci;
                    // Only i-clusters up to the j-cluster with half lists
                    const int on = ((imask >> sci_ci) & 1u) && !(half && sub > cj_real);
                    if (!on && !ref) {
                        continue; // the optimized kernel skips the whole sub-cluster
                    }
                    PairCount pc = { 0, 0 };
                    for (int cii = 0; cii < CLUSTER_M; cii++) {
                        for (int cjj = 0; cjj < CLUSTER_N; cjj++) {
                            const int diag = sub == cj_real &&
                                             (half ? cii >= cjj : cii == cjj);
                            countPair(atom,
                                cl_x,
                                param,
                                sub,
                                cii,
                                cj,
                                cjj,
                                on && !diag,
                                &pc);
                        }
                    }
                    iters += iter_cp;
                    lanes += (long long)iter_cp * width;
                    within += pc.within;
                    outside += pc.outside;
                    cpairs += on;
                    cpairs_within += pc.within > 0;
                }
                continue;
            }
#endif
            PairCount pc = { 0, 0 }, pc_nolj = { 0, 0 };
            for (int cii = 0; cii < CLUSTER_M; cii++) {
                PairCount* dst = half_lj && cii >= CLUSTER_M / 2 ? &pc_nolj : &pc;
#if !defined(CUDA_TARGET) && defined(CLUSTERPAIR_KERNEL_REF)
                // The reference kernel skips the padding i-atoms
                if (atom->cl_id[ID_I(ci, cii)] < 0) {
                    continue;
                }
                iters += iter_jn;
                lanes += (long long)iter_jn * width;
#endif
                for (int cjj = 0; cjj < CLUSTER_N; cjj++) {
                    countPair(atom,
                        cl_x,
                        param,
                        ci,
                        cii,
                        cj,
                        cjj,
                        offDiagonal(ci, cii, cj, cjj, half),
                        dst);
                }
            }
#ifdef CUDA_TARGET
            iters += iter_cp;
            lanes += (long long)iter_cp * width;
#elif !defined(CLUSTERPAIR_KERNEL_REF)
            iters += MN / VECTOR_WIDTH;
            lanes += MN;
#endif
            within += pc.within + pc_nolj.within;
            outside += pc.outside + pc_nolj.outside;
            cpairs++;
            cpairs_within += pc.within + pc_nolj.within > 0;
            nolj_lanes += half_lj ? MN / 2 : 0;
            nolj_within += pc_nolj.within;
        }
    }

    stats->width = width;
    stats->calls++;
    stats->atoms += atom->Nlocal;
    stats->iclusters += (long long)nci * SCLUSTER_SIZE;
    stats->list_entries += entries;
    stats->cluster_pairs += cpairs;
    stats->iters += iters;
    stats->lanes += lanes;
    stats->within += within;
    stats->outside += outside;
    stats->cpairs_within += cpairs_within;

    describeData(param, atom, neighbor, stats);
    stats->bytes += (double)nci * SCLUSTER_SIZE * stats->row_bytes +
                    (double)entries * stats->entry_bytes;
    stats->bytes_store += (double)nci * SCLUSTER_SIZE * stats->row_store +
                          (double)entries * stats->entry_store;
#ifdef CUDA_TARGET
    const int counts = 1;
    const double list_entry = sizeof(int) * (param->super_clustering ? 2 : 1);
#elif defined(CLUSTERPAIR_KERNEL_REF)
    const int counts = 1;
    const double list_entry = sizeof(int);
#else
    const int counts = 3; // inner, masked and inner masked counts
    const double list_entry = sizeof(int);
#endif
    stats->res_local += (double)nci * SCLUSTER_SIZE * CLUSTER_M * stats->atom_bytes;
    stats->res_ghost += (double)atom->Nclusters_ghost * CLUSTER_N * stats->ghost_bytes;
    stats->res_list += (double)entries * list_entry + (double)nci * counts * sizeof(int);
    // Half-LJ rows skip r^-6 and the LJ factor in pairForces() (2 + 3 flops)
    const int lj_flops = stats->flops_pair > 0 ? 5 : 0;
    stats->flops_exec += (double)lanes * stats->flops_pair -
                         (double)nolj_lanes * lj_flops;
    stats->flops_useful += (double)within * stats->flops_pair -
                           (double)nolj_within * lj_flops;
#ifndef CUDA_TARGET
    // The CPU kernels run the eight-shell ghost pass after the i-cluster loop
    if (param->method == eightShell && param->force_field != FF_EAM) {
        replayShell(param, atom, neighbor, stats);
    }
#endif
    if (rebuilt) {
        sampleReuse(atom, &nb, numneigh, stats);
    }

#ifdef CUDA_TARGET
    free(h_numneigh);
    free(h_neighbors);
    free(h_imask);
    free(h_cl_x);
#endif
    statsBarrier();
    stats->time += getTimeStamp() - S;
}
