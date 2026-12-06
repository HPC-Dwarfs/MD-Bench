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
#include <neighbor.h>
#include <parameter.h>
#include <stats.h>
#include <timers.h>

#ifdef _MPI
#include <mpi.h>
#endif

void initStats(Stats* s)
{
    s->total_force_neighs   = 0;
    s->total_force_iters    = 0;
    s->atoms_within_cutoff  = 0;
    s->atoms_outside_cutoff = 0;
}

// Collects the statistics of one force computation from the neighbor lists, outside of
// the (timed) force kernels, so that every kernel variant reports the same numbers
void computeStats(Parameter* param, Atom* atom, Neighbor* neighbor, Stats* stats)
{
    const int nlocal = atom->Nlocal;
    long long int neighs_sum = 0, iters_sum = 0;
    long long int within_sum = 0, outside_sum = 0;

#ifdef CUDA_TARGET
    // GPU builds keep the neighbor lists on the device: copy only the counts
    int* numneigh = (int*)malloc(nlocal * sizeof(int));
    memcpyFromGPU(numneigh, neighbor->d_neighbor.numneigh_inner, nlocal * sizeof(int));
    for (int i = 0; i < nlocal; i++) {
        neighs_sum += numneigh[i];
        iters_sum += (numneigh[i] + VECTOR_WIDTH - 1) / VECTOR_WIDTH;
    }
    free(numneigh);
#else
    const int* numneigh      = neighbor->numneigh_inner;
    const int* neighbors     = neighbor->neighbors;
    const int matrix         = param->lj_comb_rule == LJ_COMB_MATRIX;
    const MD_FLOAT cutsq     = param->cutforce * param->cutforce;
    const int pad_as_outside = !neighbor->half_neigh;

#pragma omp parallel for schedule(static) \
    reduction(+ : neighs_sum, iters_sum, within_sum, outside_sum)
    for (int i = 0; i < nlocal; i++) {
        const int numneighs = numneigh[i];
        const MD_FLOAT xtmp = atom_x(i);
        const MD_FLOAT ytmp = atom_y(i);
        const MD_FLOAT ztmp = atom_z(i);
        const int tbase_i   = matrix ? atom->type[i] * atom->ntypes : 0;
        long long int within = 0;

        for (int k = 0; k < numneighs; k++) {
            const int j         = neighs(neighbors, i, k, nlocal, neighbor);
            const MD_FLOAT delx = xtmp - atom_x(j);
            const MD_FLOAT dely = ytmp - atom_y(j);
            const MD_FLOAT delz = ztmp - atom_z(j);
            const MD_FLOAT rsq  = delx * delx + dely * dely + delz * delz;
            const MD_FLOAT cut  = matrix ? atom->cutforcesq[tbase_i + atom->type[j]]
                                         : cutsq;
            within += rsq < cut;
        }

        neighs_sum += numneighs;
        iters_sum += (numneighs + VECTOR_WIDTH - 1) / VECTOR_WIDTH;
        within_sum += within;
        outside_sum += numneighs - within;
        // Padding lanes of the last SIMD iteration
        if (pad_as_outside && numneighs % VECTOR_WIDTH > 0) {
            outside_sum += VECTOR_WIDTH - (numneighs % VECTOR_WIDTH);
        }
    }
#endif

    stats->total_force_neighs += neighs_sum;
    stats->total_force_iters += iters_sum;
    stats->atoms_within_cutoff += within_sum;
    stats->atoms_outside_cutoff += outside_sum;
}

void displayStatistics(Atom* atom, Parameter* param, Stats* stats, double* timer)
{
    int me                   = 0;
    long long int neigh_sum  = 0;
    long long int forces_sum = 0;
    long long int iters_sum  = 0;

#ifdef _MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &me);
    MPI_Reduce(&stats->total_force_neighs,
        &neigh_sum,
        1,
        MPI_LONG_LONG_INT,
        MPI_SUM,
        0,
        MPI_COMM_WORLD);
    MPI_Reduce(&stats->total_force_iters,
        &iters_sum,
        1,
        MPI_LONG_LONG_INT,
        MPI_SUM,
        0,
        MPI_COMM_WORLD);

    stats->total_force_neighs = neigh_sum;
    stats->total_force_iters  = iters_sum;
#endif

#ifdef COMPUTE_STATS

    double force_useful_volume = 1e-9 * ((double)(atom->Natoms * (param->ntimes + 1)) *
                                                (sizeof(MD_FLOAT) * 6 + sizeof(int)) +
                                            (double)(stats->total_force_neighs) *
                                                (sizeof(MD_FLOAT) * 3 + sizeof(int)));
    double avg_neigh           = stats->total_force_neighs /
                       (double)(atom->Natoms * (param->ntimes + 1));
    double avg_simd = stats->total_force_iters /
                      (double)(atom->Natoms * (param->ntimes + 1));

    if (param->lj_comb_rule != LJ_COMB_SINGLE) {
        force_useful_volume += 1e-9 *
                               (double)((atom->Natoms * (param->ntimes + 1)) +
                                        stats->total_force_neighs) *
                               sizeof(int);
    }
    if (me == 0) {
        printf("Statistics:\n");
        printf("\tVector width: %d, Processor frequency: %.4f GHz\n",
            VECTOR_WIDTH,
            param->proc_freq);
        printf("\tAverage neighbors per atom: %.4f\n", avg_neigh);
        printf("\tAverage SIMD iterations per atom: %.4f\n", avg_simd);
        printf("\tTotal number of computed pair interactions: %lld\n",
            stats->total_force_neighs);
        printf("\tTotal number of SIMD iterations: %lld\n", stats->total_force_iters);
        printf("\tUseful read data volume for force computation: %.2fGB\n",
            force_useful_volume);
        printf("\tCycles/SIMD iteration: %.4f\n",
            timer[FORCE] * param->proc_freq * 1e9 / stats->total_force_iters);
    }

    long long int within_cutoff_sum  = 0;
    long long int outside_cutoff_sum = 0;

#ifdef _MPI
    MPI_Reduce(&stats->atoms_within_cutoff,
        &within_cutoff_sum,
        1,
        MPI_LONG_LONG_INT,
        MPI_SUM,
        0,
        MPI_COMM_WORLD);
    MPI_Reduce(&stats->atoms_outside_cutoff,
        &outside_cutoff_sum,
        1,
        MPI_LONG_LONG_INT,
        MPI_SUM,
        0,
        MPI_COMM_WORLD);
    stats->atoms_within_cutoff  = within_cutoff_sum;
    stats->atoms_outside_cutoff = outside_cutoff_sum;
#endif

    const double eff_pct = (double)stats->atoms_within_cutoff /
                           (double)(stats->atoms_within_cutoff +
                                    stats->atoms_outside_cutoff) *
                           100.0;
    if (me == 0 && stats->atoms_within_cutoff + stats->atoms_outside_cutoff > 0) {
        printf("\tAtoms within/outside cutoff radius: %lld/%lld (%.2f%%)\n",
            stats->atoms_within_cutoff,
            stats->atoms_outside_cutoff,
            eff_pct);
    }

#endif
}
