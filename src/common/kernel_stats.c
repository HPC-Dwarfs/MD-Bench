/*
 * Copyright (C)  NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of MD-Bench.
 * Use of this source code is governed by a LGPL-3.0
 * license that can be found in the LICENSE file.
 */
#include <stdio.h>
#include <string.h>

#include <kernel_stats.h>
#include <parameter.h>
#include <timers.h>

#ifdef _MPI
#include <mpi.h>
#endif

void initStats(Stats* s)
{
    memset(s, 0, sizeof(Stats));
    s->width  = 1;
    s->passes = 1;
}

static double pct(long long part, long long total)
{
    return total > 0 ? 100.0 * (double)part / (double)total : 0.0;
}

void displayStatistics(Parameter* param, Stats* stats, double* timer)
{
#ifdef COMPUTE_STATS
    int me = 0;
    long long c[11] = { stats->calls,
        stats->atoms,
        stats->iclusters,
        stats->list_entries,
        stats->cluster_pairs,
        stats->iters,
        stats->lanes,
        stats->within,
        stats->outside,
        stats->cpairs_within,
        stats->force_iters };
    double bytes = stats->bytes, time = stats->time;

#ifdef _MPI
    long long csum[11];
    double bytes_sum, time_max;
    int nranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &me);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);
    MPI_Reduce(c, csum, 11, MPI_LONG_LONG_INT, MPI_SUM, 0, MPI_COMM_WORLD);
    csum[0] /= nranks; // every rank does the same force calls
    MPI_Reduce(&bytes, &bytes_sum, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&time, &time_max, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    memcpy(c, csum, sizeof(c));
    bytes = bytes_sum;
    time  = time_max;
#endif

    if (me != 0) {
        return;
    }

    const long long atoms = c[1], iclusters = c[2], entries = c[3], cpairs = c[4];
    const long long iters = c[5], lanes = c[6], within = c[7], outside = c[8];
    const long long cpairs_within = c[9], force_iters = c[10];
    // Lanes of one pass over the lists
    const long long lanes_pass = lanes / stats->passes;
    const long long masked     = lanes_pass - within - outside;
    const double natoms           = atoms > 0 ? (double)atoms : 1.0;

    printf("Statistics:\n");
    printf("\tKernel model: %s\n", stats->model);
    printf("\tLanes per SIMD iteration: %d, Processor frequency: %.4f GHz\n",
        stats->width,
        param->proc_freq);
    printf("\tForce calls: %lld\n", c[0]);
    if (iclusters > 0) {
        printf("\tAverage atoms per i-cluster: %.4f\n", (double)atoms / iclusters);
        printf("\tAverage j-clusters per i-cluster: %.4f\n", (double)cpairs / iclusters);
    } else {
        printf("\tAverage neighbors per atom (list): %.4f\n", (double)entries / natoms);
    }
    printf("\tAverage neighbors per atom (within cut-off): %.4f\n", within / natoms);
    printf("\tAverage SIMD iterations per atom: %.4f\n", iters / natoms);
    printf("\tTotal number of computed pair interactions (lanes): %lld\n", lanes);
    printf("\tTotal number of SIMD iterations: %lld\n", iters);
    printf("\tLanes within/outside cut-off/masked: %lld/%lld/%lld "
           "(%.2f%%/%.2f%%/%.2f%%)\n",
        within,
        outside,
        masked,
        pct(within, lanes_pass),
        pct(outside, lanes_pass),
        pct(masked, lanes_pass));
    if (iclusters > 0) {
        printf("\tCluster pairs within/outside cut-off: %lld/%lld (%.2f%%)\n",
            cpairs_within,
            cpairs - cpairs_within,
            pct(cpairs_within, cpairs));
    }
    if (force_iters > 0) {
        printf("\tForce pass SIMD iterations: %lld (%.2f%% lanes within cut-off)\n",
            force_iters,
            pct(within, force_iters * stats->width));
    }
    printf("\tUseful read data volume for force computation: %.2fGB\n", bytes * 1e-9);
    if (iters > 0) {
        printf("\tCycles/SIMD iteration: %.4f\n",
            timer[FORCE] * param->proc_freq * 1e9 / iters);
    }
    if (force_iters > 0) {
        printf("\tCycles/force pass SIMD iteration: %.4f\n",
            timer[FORCE] * param->proc_freq * 1e9 / force_iters);
    }
    if (cpairs > 0 && iclusters > 0) {
        printf("\tCycles/cluster pair: %.4f\n",
            timer[FORCE] * param->proc_freq * 1e9 / cpairs);
    }
    printf("\tStatistics computation time (not in the timers): %.2fs\n", time);
#else
    (void)param;
    (void)stats;
    (void)timer;
#endif
}
