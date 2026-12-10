/*
 * Copyright (C)  NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of MD-Bench.
 * Use of this source code is governed by a LGPL-3.0
 * license that can be found in the LICENSE file.
 */
#include <stdio.h>
#include <stdlib.h>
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

// Appends a data item ("name bytes") to desc and its bytes to total, if any
void statsAddData(char* desc, size_t n, double* total, const char* name, double bytes)
{
    if (bytes <= 0) {
        return;
    }
    const size_t len = strlen(desc);
    snprintf(desc + len, n - len, "%s%s %g", len > 0 ? ", " : "", name, bytes);
    *total += bytes;
}

static const char* fmtBytes(char* out, size_t n, double bytes)
{
    if (bytes < 1024.0) {
        snprintf(out, n, "%.0f B", bytes);
    } else if (bytes < 1024.0 * 1024.0) {
        snprintf(out, n, "%.2f KiB", bytes / 1024.0);
    } else {
        snprintf(out, n, "%.2f MiB", bytes / (1024.0 * 1024.0));
    }
    return out;
}

// Data per list entry, per i row and per atom, loaded and stored per force call
static void displayData(
    const Stats* stats, long long atoms, long long rows, long long entries)
{
    char a[32], b[32], c[32];
    const double per_row  = rows > 0 ? (double)entries / rows : 0.0;
    const double per_atom = atoms > 0 ? (double)entries / atoms : 0.0;
    const double row_atom = atoms > 0 ? (double)rows / atoms : 0.0;
    printf("\tData per list entry (%s): %g B (%s)\n",
        stats->entry_kind,
        stats->entry_bytes,
        stats->entry_data);
    printf("\ti data per %s: %g B (%s)\n",
        rows != atoms ? "i-cluster" : "atom",
        stats->row_bytes,
        stats->row_data);
    if (rows != atoms) {
        printf("\tData per i-cluster: %s (%.4f entries x %g B, i data %g B)\n",
            fmtBytes(a, sizeof(a), per_row * stats->entry_bytes + stats->row_bytes),
            per_row,
            stats->entry_bytes,
            stats->row_bytes);
    }
    printf("\tData per atom: %s (list entries %s, i data %s)\n",
        fmtBytes(a,
            sizeof(a),
            per_atom * stats->entry_bytes + row_atom * stats->row_bytes),
        fmtBytes(b, sizeof(b), per_atom * stats->entry_bytes),
        fmtBytes(c, sizeof(c), row_atom * stats->row_bytes));
}

static inline int ceilLog2(long long d)
{
    return d <= 1 ? 0 : 64 - __builtin_clzll((unsigned long long)(d - 1));
}

// For each j entry: the i distance to the last row that had the same j in its list
void computeReuse(ReuseStats* r, int nrows, const long long* rowptr, const int* items)
{
    int nitems = 0;
    for (long long k = 0; k < rowptr[nrows]; k++) {
        nitems = items[k] >= nitems ? items[k] + 1 : nitems;
    }
    int* last_row = (int*)malloc((size_t)(nitems > 0 ? nitems : 1) * sizeof(int));
    for (int j = 0; j < nitems; j++) last_row[j] = -1;

    for (int i = 0; i < nrows; i++) {
        for (long long k = rowptr[i]; k < rowptr[i + 1]; k++) {
            const int j = items[k];
            if (last_row[j] < 0) {
                r->first++;
            } else {
                const int b = ceilLog2(i - last_row[j]);
                r->dist[b < REUSE_DBINS ? b : REUSE_DBINS - 1]++;
            }
            last_row[j] = i;
        }
    }
    r->samples++;
    r->rows += nrows;
    r->refs += rowptr[nrows];
    free(last_row);
}

static void displayReuse(const ReuseStats* r, int clusters)
{
    const char* row  = clusters ? "i-cluster" : "atom";
    const double rows = r->rows > 0 ? (double)r->rows : 1.0;
    printf("\tNeighbor overlap across consecutive %ss (%lld list build%s):\n",
        row,
        r->samples,
        r->samples == 1 ? "" : "s");
    printf("\t\tj entries also in the previous %s's list: %.2f%% (%.4f of %.4f per %s)\n",
        row,
        pct(r->dist[0], r->refs),
        (double)r->dist[0] / rows,
        (double)r->refs / rows,
        row);
    printf("\t\tj entries also in one of the previous k %ss' lists (cumulative):", row);
    long long cum = 0;
    for (int b = 0; b < REUSE_DBINS; b++) {
        cum += r->dist[b];
        if (b <= 4 || b == 6 || b == 8 || b == 10) {
            printf(" k=%lld %.1f%%%s", 1LL << b, pct(cum, r->refs), b < 10 ? "," : "");
        }
    }
    printf("\n\t\tj entries in no earlier list (first use): %.2f%%\n",
        pct(r->first, r->refs));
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
    ReuseStats reuse = stats->reuse;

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
    const int nr = (int)(sizeof(ReuseStats) / sizeof(long long));
    MPI_Reduce(&stats->reuse, &reuse, nr, MPI_LONG_LONG_INT, MPI_SUM, 0, MPI_COMM_WORLD);
    reuse.samples /= nranks;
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
    if (stats->entry_bytes > 0) {
        displayData(stats, atoms, iclusters > 0 ? iclusters : atoms, entries);
    }
    printf("\tUseful data volume for force computation (loads and stores): %.2fGB\n",
        bytes * 1e-9);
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
    if (reuse.samples > 0) {
        displayReuse(&reuse, iclusters > 0);
    }
    printf("\tStatistics computation time (not in the timers): %.2fs\n", time);
#else
    (void)param;
    (void)stats;
    (void)timer;
#endif
}
