/*
 * Copyright (C)  NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of MD-Bench.
 * Use of this source code is governed by a LGPL-3.0
 * license that can be found in the LICENSE file.
 */
#include <parameter.h>

#ifndef __KERNEL_STATS_H_
#define __KERNEL_STATS_H_

#define REUSE_DBINS 24 // i-distance bins: 1, 2, 3-4, 5-8, ... (last: farther)

// Overlap of the neighbor lists of consecutive i, sampled once per neighbor list build
typedef struct {
    long long samples;           // list builds sampled
    long long rows;              // i rows (atoms or i-clusters)
    long long refs;              // j entries
    long long first;             // j entries in no earlier list
    long long dist[REUSE_DBINS]; // the others by i distance to the last list with that j
} ReuseStats;

// Kernel statistics (COMPUTE_STATS), filled by computeStats() outside of the kernels
typedef struct {
    long long calls;         // force calls the statistics were collected for
    long long atoms;         // local atoms, summed over the calls
    long long iclusters;     // local i-clusters (cluster pairs), summed over the calls
    long long list_entries;  // list entries visited (j-atoms or j-clusters)
    long long cluster_pairs; // i-cluster/j-cluster pairs computed (cluster pairs)
    long long iters;         // SIMD iterations, warp iterations on the GPU (all passes)
    long long lanes;         // lanes of these iterations (iters * width)
    long long within;        // lanes with an atom pair inside the cut-off (one pass)
    long long outside;       // lanes with an atom pair outside the cut-off (one pass)
    long long cpairs_within; // cluster pairs with an atom pair inside the cut-off
    long long force_iters;   // iterations of the force pass (verlet-list compress)
    double bytes;            // useful data volume read by the kernel
    double time;             // time spent in computeStats()
    int width;               // lanes per iteration
    int passes;              // passes of the kernel over the lists (EAM: 2)
    char model[192];         // how the kernel's work is counted
    double entry_bytes;      // data loaded/stored per list entry (all passes)
    double row_bytes;        // data loaded/stored per i row (atom or i-cluster)
    char entry_kind[32];     // what a list entry is (j-atom, j-cluster)
    char entry_data[192];    // the data items of a list entry, in bytes
    char row_data[192];      // the data items of an i row, in bytes
    ReuseStats reuse;        // neighbor list overlap across consecutive i
} Stats;

// The instruction set the build targets, what auto-vectorized code is assumed to use
#if defined(__ISA_AVX512__)
#define STATS_ISA_NAME "AVX512"
#elif defined(__ISA_AVX2__)
#define STATS_ISA_NAME "AVX2"
#elif defined(__ISA_AVX_FMA__)
#define STATS_ISA_NAME "AVX+FMA"
#elif defined(__ISA_AVX__)
#define STATS_ISA_NAME "AVX"
#elif defined(__ISA_SSE__)
#define STATS_ISA_NAME "SSE"
#elif defined(__ISA_SVE2__)
#define STATS_ISA_NAME "SVE2"
#elif defined(__ISA_SVE__)
#define STATS_ISA_NAME "SVE"
#elif defined(__ISA_NEON__)
#define STATS_ISA_NAME "NEON"
#else
#define STATS_ISA_NAME "scalar"
#endif
#define STATS_LANES(n) ((n) == 1 ? "lane" : "lanes")

void initStats(Stats* s);
void statsAddData(char* desc, size_t n, double* total, const char* name, double bytes);
void computeReuse(ReuseStats* r, int nrows, const long long* rowptr, const int* items);
void displayStatistics(Parameter* param, Stats* stats, double* timer);

#endif
