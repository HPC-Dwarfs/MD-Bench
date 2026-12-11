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

// The j list of each atom in visit order, for the neighbor overlap of consecutive atoms
static void sampleReuse(const Parameter* param,
    const Atom* atom,
    const Neighbor* neighbor,
    const int* numneigh,
    Stats* stats)
{
    const int nlocal     = atom->Nlocal;
    long long* rowptr    = (long long*)malloc((nlocal + 1) * sizeof(long long));
    rowptr[0]            = 0;
    for (int i = 0; i < nlocal; i++) {
        rowptr[i + 1] = rowptr[i] + numneigh[i];
    }
    int* items = (int*)malloc((rowptr[nlocal] > 0 ? rowptr[nlocal] : 1) * sizeof(int));
#pragma omp parallel for schedule(static)
    for (int i = 0; i < nlocal; i++) {
        for (int k = 0; k < numneigh[i]; k++) {
            items[rowptr[i] + k] = neighs(neighbor->neighbors, i, k, nlocal, neighbor);
        }
    }

    computeReuse(&stats->reuse, nlocal, rowptr, items, NULL, nlocal);
    // The EAM loops use the default schedule, the others schedule(runtime)
    computeBalance(&stats->balance, nlocal, rowptr, param->force_field != FF_EAM);
    stats->reuse.locals += nlocal;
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

// The data the kernels load and store per list entry and per i atom (all passes)
static void describeData(
    const Parameter* param, const Atom* atom, const Neighbor* neighbor, Stats* s)
{
    const double F   = sizeof(MD_FLOAT);
    const int I      = sizeof(int);
    const int half   = neighbor->half_neigh;
    const int matrix = param->lj_comb_rule == LJ_COMB_MATRIX;
    const int geom   = param->lj_comb_rule == LJ_COMB_GEOM;
    const int coul   = COULOMB_RULE != COULOMB_NONE;
    const int excl   = atom->molsize > 1;
    s->entry_bytes = s->row_bytes = s->entry_store = s->row_store = 0.0;
    s->entry_data[0] = s->row_data[0] = '\0';
    snprintf(s->entry_kind, sizeof(s->entry_kind), "j-atom");

    if (param->force_field == FF_EAM) {
        // Density pass: index, positions, types; force pass: the same and fp
        ADD_J("index", 2 * I, 0);
        ADD_J("positions", 2 * 3 * F, 0);
        ADD_J("types", 2 * I, 0);
        ADD_J("fp", F, 0);
        ADD_I("positions", 2 * 3 * F, 0);
        ADD_I("types", 2 * I, 0);
        ADD_I("fp (store+load)", F, F);
    } else {
        ADD_J("index", I, 0);
        ADD_J("positions", 3 * F, 0);
        ADD_J("types", matrix ? I : 0, 0);
        ADD_J("LJ parameters", geom ? 2 * F : 0, 0);
        ADD_J("charges", coul ? F : 0, 0);
        ADD_J("molecule ids", excl ? I : 0, 0);
        ADD_I("positions", 3 * F, 0);
        ADD_I("types", matrix ? I : 0, 0);
        ADD_I("LJ parameters", geom ? 2 * F : 0, 0);
        ADD_I("charges", coul ? F : 0, 0);
        ADD_I("molecule ids", excl ? I : 0, 0);
    }
    // Half lists update the j forces: a load and a store
    ADD_J("forces (load+store)", half ? 3 * F : 0, half ? 3 * F : 0);
    ADD_I(half ? "forces (load+store)" : "forces (store)", half ? 3 * F : 0, 3 * F);
    ADD_I("count", I, 0);

    // Resident bytes per atom: each array once; full lists store no ghost or j forces
    const int eam   = param->force_field == FF_EAM;
    s->atom_bytes   = 2 * 3 * F + (matrix || eam ? I : 0) + (geom && !eam ? 2 * F : 0) +
                    (coul && !eam ? F : 0) + (excl && !eam ? I : 0) + (eam ? F : 0);
    s->ghost_bytes  = s->atom_bytes - (half ? 0 : 3 * F);
    s->jitem_bytes  = s->ghost_bytes;
#ifdef ATOM_POSITION_AOS
    s->pos_stride = 3 * F;
#else
    s->pos_stride = F;
#endif
    // Flops are counted for the LJ kernels (the formula of pairForceScalar())
    s->flops_pair = param->force_field == FF_LJ ? pairFlops(0, geom, half) : 0;
    s->flops_dist = s->flops_pair > 0 ? 8 : 0;
}

#ifndef CUDA_TARGET
// The ghost-ghost pairs of the eight-shell method (computeForceGhostShell(), scalar)
static void replayShell(
    const Parameter* param, const Atom* atom, const Neighbor* neighbor, Stats* s)
{
    const int matrix     = param->lj_comb_rule == LJ_COMB_MATRIX;
    const MD_FLOAT cutsq = param->cutforce * param->cutforce;
    const int nshell     = neighbor->Nshell;
    long long entries = 0, within = 0;
    for (int i = 0; i < nshell; i++) {
        const int ia        = neighbor->listshell[i];
        const MD_FLOAT xtmp = atom_x(ia);
        const MD_FLOAT ytmp = atom_y(ia);
        const MD_FLOAT ztmp = atom_z(ia);
        const int tbase_i   = matrix ? atom->type[ia] * atom->ntypes : 0;
        for (int k = 0; k < neighbor->numNeighShell[i]; k++) {
            const int j = neighshell(neighbor->neighshell, i, k, neighbor->maxneighs);
            const MD_FLOAT delx = xtmp - atom_x(j);
            const MD_FLOAT dely = ytmp - atom_y(j);
            const MD_FLOAT delz = ztmp - atom_z(j);
            const MD_FLOAT rsq  = delx * delx + dely * dely + delz * delz;
            const MD_FLOAT cut  = matrix ? atom->cutforcesq[tbase_i + atom->type[j]]
                                         : cutsq;
            within += rsq < cut;
        }
        entries += neighbor->numNeighShell[i];
    }
    // Per ghost i: its index in listshell and the data of an i atom (half list)
    const double I = sizeof(int);
    statsAddShell(s,
        nshell,
        entries,
        entries,
        within,
        nshell * (s->row_bytes + I) + entries * s->entry_bytes,
        nshell * s->row_store + entries * s->entry_store,
        (entries + 2.0 * nshell) * I,
        param->lj_comb_rule == LJ_COMB_GEOM);
}
#endif

// Replays one force call: G atoms x T lanes per iteration (CPU: 1 x SIMD width)
void computeStats(
    Parameter* param, Atom* atom, Neighbor* neighbor, Stats* stats, int rebuilt)
{
    // With MPI all ranks start and end the statistics together (see force_wait)
    stats->force_wait += statsBarrier();
    const double S   = getTimeStamp();
    const int nlocal = atom->Nlocal;
    const int matrix = param->lj_comb_rule == LJ_COMB_MATRIX;
    int lanes_atom = VECTOR_WIDTH, group = 1, passes = 1, compress = 0;
    Atom view      = *atom;
    Neighbor nb    = *neighbor;
    const int* numneigh;

#ifdef CUDA_TARGET
    // The lists, positions and (sorted) types are on the device
    const int warp = deviceWarpSize();
    const int half = neighbor->half_neigh;
    const int tpa  = param->force_field == FF_LJ && !param->ref_kernel
                         ? 1 << (half ? VL_TPA_LOG2_HALF : VL_TPA_LOG2_FULL)
                         : 1;
    lanes_atom     = tpa;
    group          = warp / tpa;
    snprintf(stats->model,
        sizeof(stats->model),
        "GPU %s kernel, %d %s per atom, %d atoms per warp of %d lanes",
        tpa > 1 ? "optimized" : "one thread per atom",
        tpa,
        STATS_LANES(tpa),
        group,
        warp);

    const size_t nall   = (size_t)atom->Nlocal + atom->Nghost;
    const size_t nlist  = (size_t)nlocal * neighbor->d_neighbor.maxneighs;
    int* h_numneigh     = (int*)malloc(nlocal * sizeof(int));
    int* h_neighbors    = (int*)malloc(nlist * sizeof(int));
    MD_FLOAT* h_x       = (MD_FLOAT*)malloc(nall * 3 * sizeof(MD_FLOAT));
    int* h_type         = matrix ? (int*)malloc(nall * sizeof(int)) : NULL;
    // The GPU kernels read the counts of the whole list (numneigh), not numneigh_inner
    memcpyFromGPU(h_numneigh, neighbor->d_neighbor.numneigh, nlocal * sizeof(int));
    memcpyFromGPU(h_neighbors, neighbor->d_neighbor.neighbors, nlist * sizeof(int));
#ifdef ATOM_POSITION_AOS
    memcpyFromGPU(h_x, atom->d_atom.x, nall * 3 * sizeof(MD_FLOAT));
    view.x = h_x;
#else
    memcpyFromGPU(h_x, atom->d_atom.x, nall * sizeof(MD_FLOAT));
    memcpyFromGPU(h_x + nall, atom->d_atom.y, nall * sizeof(MD_FLOAT));
    memcpyFromGPU(h_x + 2 * nall, atom->d_atom.z, nall * sizeof(MD_FLOAT));
    view.x = h_x;
    view.y = h_x + nall;
    view.z = h_x + 2 * nall;
#endif
    if (matrix) {
        memcpyFromGPU(h_type, atom->d_atom.type, nall * sizeof(int));
        view.type = h_type;
    }
    nb.neighbors = h_neighbors;
    nb.maxneighs = neighbor->d_neighbor.maxneighs;
    nb.tpa_log2  = neighbor->d_neighbor.tpa_log2;
    numneigh     = h_numneigh;
#else
    // EAM reads the whole list (numneigh) twice: density and force pass
    numneigh = param->force_field == FF_EAM ? neighbor->numneigh
                                            : neighbor->numneigh_inner;
    if (param->force_field == FF_EAM) {
        passes = 2;
    }
    if (param->force_field == FF_LJ && param->force_simd != SIMD_MODE_AUTOVEC) {
        compress = param->force_simd == SIMD_MODE_INTRINSICS_COMPRESS;
        snprintf(stats->model,
            sizeof(stats->model),
            "%s, %s, %d %s",
            compress ? "intrinsics-compress (distance pass, compressed force pass)"
                     : "intrinsics",
            STATS_ISA_NAME,
            VECTOR_WIDTH,
            STATS_LANES(VECTOR_WIDTH));
    } else {
        snprintf(stats->model,
            sizeof(stats->model),
            "%s, auto-vectorized over the neighbors (assuming %s, %d %s)",
            param->force_field == FF_EAM        ? "EAM (2 passes)"
            : param->force_field == FF_LJ_TABLE ? "tabulated LJ"
                                                : "plain C",
            STATS_ISA_NAME,
            VECTOR_WIDTH,
            STATS_LANES(VECTOR_WIDTH));
    }
#endif

    {
        const Atom* atom         = &view;
        const Neighbor* neighbor = &nb;
        const int* neighbors     = neighbor->neighbors;
        const MD_FLOAT cutsq     = param->cutforce * param->cutforce;
        const int ngroups        = (nlocal + group - 1) / group;
        long long entries = 0, iters = 0, within = 0, outside = 0, force_iters = 0;

#pragma omp parallel for schedule(static)                                               \
    reduction(+ : entries, iters, within, outside, force_iters)
        for (int g = 0; g < ngroups; g++) {
            int longest = 0;
            for (int i = g * group; i < (g + 1) * group && i < nlocal; i++) {
                const int numneighs = numneigh[i];
                const MD_FLOAT xtmp = atom_x(i);
                const MD_FLOAT ytmp = atom_y(i);
                const MD_FLOAT ztmp = atom_z(i);
                const int tbase_i   = matrix ? atom->type[i] * atom->ntypes : 0;
                long long in        = 0;

                for (int k = 0; k < numneighs; k++) {
                    const int j         = neighs(neighbors, i, k, nlocal, neighbor);
                    const MD_FLOAT delx = xtmp - atom_x(j);
                    const MD_FLOAT dely = ytmp - atom_y(j);
                    const MD_FLOAT delz = ztmp - atom_z(j);
                    const MD_FLOAT rsq  = delx * delx + dely * dely + delz * delz;
                    const MD_FLOAT cut  = matrix
                                              ? atom->cutforcesq[tbase_i + atom->type[j]]
                                              : cutsq;
                    in += rsq < cut;
                }

                const int n = (numneighs + lanes_atom - 1) / lanes_atom;
                longest     = n > longest ? n : longest;
                entries += numneighs;
                within += in;
                outside += numneighs - in;
                force_iters += (in + VECTOR_WIDTH - 1) / VECTOR_WIDTH;
            }
            iters += longest;
        }

        const int width = group * lanes_atom;
        stats->width    = width;
        stats->passes   = passes;
        stats->calls++;
        stats->atoms += nlocal;
        stats->list_entries += entries;
        // The compressed force pass is a second SIMD loop over the pairs within cut-off
        stats->iters += passes * iters + (compress ? force_iters : 0);
        stats->lanes += passes * iters * width +
                        (compress ? force_iters * VECTOR_WIDTH : 0);
        stats->within += within;
        stats->outside += outside;
        if (compress) {
            stats->force_iters += force_iters;
        }

        describeData(param, atom, neighbor, stats);
        stats->bytes += (double)nlocal * stats->row_bytes +
                        (double)entries * stats->entry_bytes;
        stats->bytes_store += (double)nlocal * stats->row_store +
                              (double)entries * stats->entry_store;
        stats->res_local += (double)nlocal * stats->atom_bytes;
        stats->res_ghost += (double)atom->Nghost * stats->ghost_bytes;
        stats->res_list += ((double)entries + nlocal) * sizeof(int);
        // Every lane computes the distance, the force only the lanes of the force pass
        const double flane = compress ? (double)force_iters * VECTOR_WIDTH
                                      : (double)iters * width;
        // The compressed force pass recomputes rsq from the deltas (2 FMA, 1 mul)
        const int frsq = compress && stats->flops_pair > 0 ? 5 : 0;
        stats->flops_exec += (double)iters * width * stats->flops_dist +
                             flane * (stats->flops_pair - stats->flops_dist + frsq);
        stats->flops_useful += (double)within * stats->flops_pair;
#ifndef CUDA_TARGET
        // Only the plain C LJ kernel (a half list) runs the eight-shell ghost pass
        if (param->method == eightShell && param->force_field == FF_LJ &&
            param->force_simd == SIMD_MODE_AUTOVEC) {
            replayShell(param, atom, neighbor, stats);
        }
#endif
        if (rebuilt) {
            sampleReuse(param, atom, neighbor, numneigh, stats);
        }
    }

#ifdef CUDA_TARGET
    free(h_numneigh);
    free(h_neighbors);
    free(h_x);
    free(h_type);
#endif
    statsBarrier();
    stats->time += getTimeStamp() - S;
}
