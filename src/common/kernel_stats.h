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
#define REUSE_WBINS 11 // working-set windows of d = 1, 2, 4, ..., 1024 consecutive i
#define REUSE_IBINS 32 // index distance bins: |j - i| <= 1, 2, 4, 8, ...

// Overlap of the neighbor lists of consecutive i, sampled once per neighbor list build
typedef struct {
    long long samples;           // list builds sampled
    long long rows;              // i rows (atoms or i-clusters)
    long long refs;              // j entries
    long long first;             // j entries in no earlier list
    long long dist[REUSE_DBINS]; // the others by i distance to the last list with that j
    long long ghost_refs;        // j entries pointing to a ghost
    long long locals, ghosts;    // local and ghost atoms
    long long wsum[REUSE_WBINS]; // distinct j summed over the windows of d consecutive i
    long long wcnt[REUSE_WBINS]; // windows of d consecutive i
    long long idist[REUSE_IBINS]; // j entries by index distance |j - i| (log2 bins)
    long long consec;            // j entries whose j is the previous entry's j + 1
} ReuseStats;

// Work per OpenMP thread (static schedule chunks of the i loop), summed over list builds
typedef struct {
    long long samples;
    int threads;                     // threads of the force loop (0: not estimated)
    int schedule;                    // 0: static, 1: static with a chunk size, -1: other
    int chunk;                       // chunk size of a static schedule (0: none)
    double rows_min, rows_max, rows_avg; // i rows (atoms or i-clusters) per thread
    double ent_min, ent_max, ent_avg;    // list entries per thread
} BalanceStats;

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
    long long shell_rows;    // ghost i (atoms or j-clusters) of the eight-shell pass
    long long shell_entries; // list entries of the eight-shell pass
    long long shell_pairs;   // atom pairs it computes (scalar, one per iteration)
    long long shell_within;  // those inside the cut-off
    double bytes;            // useful data volume of the kernel (loads and stores)
    double bytes_store;      // the stored part of it
    double time;             // time spent in computeStats()
    double force_wait;       // MPI wait for the slowest force call before the statistics
    int width;               // lanes per iteration
    int passes;              // passes of the kernel over the lists (EAM: 2)
    char model[192];         // how the kernel's work is counted
    double entry_bytes;      // data loaded/stored per list entry (all passes)
    double row_bytes;        // data loaded/stored per i row (atom or i-cluster)
    double entry_store;      // the stored part of entry_bytes
    double row_store;        // the stored part of row_bytes
    double atom_bytes;       // resident bytes per local atom (cluster slot)
    double ghost_bytes;      // resident bytes per ghost atom (cluster slot)
    double jitem_bytes;      // resident bytes of one j item (j-atom or j-cluster)
    double res_local;        // resident data of the local atoms, summed over the calls
    double res_ghost;        // resident data of the ghost atoms, summed over the calls
    double res_list;         // resident data of the neighbor lists, summed over the calls
    double pos_stride;       // bytes between consecutive j items in the position array
    int flops_pair;          // flops of one pair force (source formula, 0: not counted)
    int flops_dist;          // the distance part of it, done for every lane
    double flops_exec;       // flops of all computed lanes, summed over the calls
    double flops_useful;     // flops of the pairs within the cut-off, summed over calls
    BalanceStats balance;    // OpenMP work per thread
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
void statsAddData(char* desc,
    size_t n,
    double* total,
    double* stored,
    const char* name,
    double load,
    double store);
void computeReuse(ReuseStats* r,
    int nrows,
    const long long* rowptr,
    const int* items,
    const int* row_item,
    int ghost_start);
void computeBalance(BalanceStats* b, int nrows, const long long* rowptr, int runtime);
double statsBarrier(void);
void statsAddShell(Stats* s,
    long long rows,
    long long entries,
    long long pairs,
    long long within,
    double bytes,
    double store,
    double list,
    int geom);
int pairFlops(int cluster_simd, int geom, int half);
void displayStatistics(Parameter* param, Stats* stats, double* timer);

#endif
