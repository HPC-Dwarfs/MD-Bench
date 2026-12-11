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
#include <timing.h>

#ifdef _MPI
#include <mpi.h>
#endif
#ifdef _OPENMP
#include <omp.h>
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

// Appends a data item ("name bytes") to desc, its bytes to total and its stores to stored
void statsAddData(char* desc,
    size_t n,
    double* total,
    double* stored,
    const char* name,
    double load,
    double store)
{
    const double bytes = load + store;
    if (bytes <= 0) {
        return;
    }
    const size_t len = strlen(desc);
    snprintf(desc + len, n - len, "%s%s %g", len > 0 ? ", " : "", name, bytes);
    *total += bytes;
    *stored += store;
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

#define MAX3(a, b, c) ((a) > (b) ? ((a) > (c) ? (a) : (c)) : ((b) > (c) ? (b) : (c)))

static inline int ceilLog2(long long d)
{
    return d <= 1 ? 0 : 64 - __builtin_clzll((unsigned long long)(d - 1));
}

// Per j entry: i distance to the last row with that j, ghost use, distinct j per window
void computeReuse(ReuseStats* r,
    int nrows,
    const long long* rowptr,
    const int* items,
    const int* row_item,
    int ghost_start)
{
    int nitems = 0;
    for (long long k = 0; k < rowptr[nrows]; k++) {
        nitems = items[k] >= nitems ? items[k] + 1 : nitems;
    }
    // Last row with j, and the last row before it (for j repeated in the same row)
    const size_t nalloc = (size_t)(nitems > 0 ? nitems : 1);
    int* last_row       = (int*)malloc(nalloc * sizeof(int));
    int* prev_row       = (int*)malloc(nalloc * sizeof(int));
    for (int j = 0; j < nitems; j++) {
        last_row[j] = -1;
        prev_row[j] = -1;
    }

    for (int i = 0; i < nrows; i++) {
        for (long long k = rowptr[i]; k < rowptr[i + 1]; k++) {
            const int j      = items[k];
            const int repeat = last_row[j] == i;
            const int p      = repeat ? prev_row[j] : last_row[j];
            r->ghost_refs += j >= ghost_start;
            // Index distance to i (in the j index space) and runs of consecutive j
            const long long base = row_item != NULL ? row_item[i] : i;
            const long long dj   = j > base ? j - base : base - j;
            const int bi         = ceilLog2(dj);
            r->idist[bi < REUSE_IBINS ? bi : REUSE_IBINS - 1]++;
            r->consec += k > rowptr[i] && j == items[k - 1] + 1;
            // j is new in the windows [s, s + d) with p < s <= i that fit in the rows
            for (int b = 0; b < REUSE_WBINS && !repeat; b++) {
                const int d  = 1 << b;
                const int lo = MAX3(p + 1, i - d + 1, 0);
                const int hi = i < nrows - d ? i : nrows - d;
                r->wsum[b] += hi >= lo ? hi - lo + 1 : 0;
            }
            if (p < 0) {
                r->first++;
            } else {
                const int b = ceilLog2(i - p);
                r->dist[b < REUSE_DBINS ? b : REUSE_DBINS - 1]++;
            }
            if (!repeat) {
                prev_row[j] = last_row[j];
                last_row[j] = i;
            }
        }
    }
    for (int b = 0; b < REUSE_WBINS; b++) {
        r->wcnt[b] += nrows >= (1 << b) ? nrows - (1 << b) + 1 : 0;
    }
    r->samples++;
    r->rows += nrows;
    r->refs += rowptr[nrows];
    free(last_row);
    free(prev_row);
}

// Rows and list entries per thread of a static schedule (chunk 0: one block per thread)
void computeBalance(BalanceStats* b, int nrows, const long long* rowptr, int runtime)
{
#if defined(_OPENMP) && !defined(CUDA_TARGET)
    // Kernels without schedule(runtime) get the default schedule, static in libgomp/LLVM
    omp_sched_t kind = omp_sched_static;
    int chunk        = 0;
    if (runtime) {
        omp_get_schedule(&kind, &chunk);
    }
    const int nt = omp_get_max_threads();
    b->threads   = nt;
    b->chunk     = 0;
    // A runtime schedule the kernels get: only static ones can be replayed
    if (((int)kind & ~(int)omp_sched_monotonic) != (int)omp_sched_static) {
        b->schedule = -1;
        return;
    }
    b->schedule = chunk > 0 ? 1 : 0;
    b->chunk    = chunk > 0 ? chunk : 0;
    long long* rows = (long long*)calloc(nt, sizeof(long long));
    long long* ents = (long long*)calloc(nt, sizeof(long long));
    if (chunk > 0) {
        for (int i = 0; i < nrows; i++) {
            const int t = (i / chunk) % nt;
            rows[t]++;
            ents[t] += rowptr[i + 1] - rowptr[i];
        }
    } else {
        // libgomp/LLVM: the first nrows % nt threads get one row more
        const int q = nrows / nt, rem = nrows % nt;
        for (int t = 0, start = 0; t < nt; t++) {
            const int n = q + (t < rem);
            rows[t]     = n;
            ents[t]     = rowptr[start + n] - rowptr[start];
            start += n;
        }
    }
    double rmin = 1e300, rmax = 0, emin = 1e300, emax = 0, rsum = 0, esum = 0;
    for (int t = 0; t < nt; t++) {
        rmin = rows[t] < rmin ? rows[t] : rmin;
        rmax = rows[t] > rmax ? rows[t] : rmax;
        emin = ents[t] < emin ? ents[t] : emin;
        emax = ents[t] > emax ? ents[t] : emax;
        rsum += rows[t];
        esum += ents[t];
    }
    b->rows_min += rmin;
    b->rows_max += rmax;
    b->rows_avg += rsum / nt;
    b->ent_min += emin;
    b->ent_max += emax;
    b->ent_avg += esum / nt;
    b->samples++;
    free(rows);
    free(ents);
#else
    (void)b;
    (void)nrows;
    (void)rowptr;
    (void)runtime;
#endif
}

// Waits for all ranks and returns the time it took (0 without MPI)
double statsBarrier(void)
{
#ifdef _MPI
    const double S = getTimeStamp();
    MPI_Barrier(MPI_COMM_WORLD);
    return getTimeStamp() - S;
#else
    return 0.0;
#endif
}

// The scalar ghost-ghost pass of the eight-shell method: pairForceScalar() with j forces
void statsAddShell(Stats* s,
    long long rows,
    long long entries,
    long long pairs,
    long long within,
    double bytes,
    double store,
    double list,
    int geom)
{
    s->shell_rows += rows;
    s->shell_entries += entries;
    s->shell_pairs += pairs;
    s->shell_within += within;
    s->bytes += bytes;
    s->bytes_store += store;
    s->res_list += list;
    if (s->flops_pair > 0) {
        // The scalar code computes the force only for the pairs within the cut-off
        const int f = pairFlops(0, geom, 1);
        s->flops_exec += (double)pairs * 8 + (double)within * (f - 8);
        s->flops_useful += (double)within * f;
    }
}

// Flops of one pair force from the source formula: div/rcp/rsqrt one flop, FMA two
int pairFlops(int cluster_simd, int geom, int half)
{
    // distance 8, reciprocal 1, r^-6 2-3, LJ factor 3-5, i force 6 (SIMD: 3 mul + 3 add)
    int f = cluster_simd ? 21 : 23;
    f += geom ? 2 : 0;                    // the combined C6/C12 or sigma6/epsilon
    f += half ? (cluster_simd ? 3 : 6) : 0; // j force update
#if COULOMB_RULE == COULOMB_RF
    f += 6;
#elif COULOMB_RULE == COULOMB_EWALD
    f += PRECISION == 1 ? 31 : 41; // 9 plus the rational force correction
#elif COULOMB_RULE == COULOMB_EWALD_TABLE
    f += 13;
#endif
    return f;
}

static void displayReuse(const ReuseStats* r, int clusters, double jitem_bytes)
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
    printf("\t\tj entries in no earlier list (first use): %.2f%%\n",
        pct(r->first, r->refs));
    // Per d: share of j entries in one of the previous d lists, distinct j in d rows
    printf("\t\tWindows of d consecutive %ss:\n", row);
    printf("\t\t%8s %14s %12s %12s %12s\n",
        "d",
        "P(delta<=d)",
        clusters ? "W(d) [j-cl]" : "W(d) [j]",
        "W(d)/d",
        "W(d) data");
    long long cum = 0;
    for (int b = 0; b < REUSE_DBINS; b++) {
        cum += r->dist[b];
        if (b >= REUSE_WBINS || (b > 4 && b % 2 == 1)) {
            continue;
        }
        const int d = 1 << b;
        if (r->wcnt[b] > 0) {
            char sz[32];
            const double w = (double)r->wsum[b] / r->wcnt[b];
            printf("\t\t%8d %13.2f%% %12.1f %12.2f %12s\n",
                d,
                pct(cum, r->refs),
                w,
                w / d,
                fmtBytes(sz, sizeof(sz), w * jitem_bytes));
        } else {
            printf("\t\t%8d %13.2f%% %12s %12s %12s\n",
                d,
                pct(cum, r->refs),
                "-",
                "-",
                "-");
        }
    }
}

// Atoms and list data a force call touches, and how much of the lists points to ghosts
static void displayResident(const Stats* stats,
    const ReuseStats* r,
    long long calls,
    double res_local,
    double res_ghost,
    double res_list)
{
    char a[32], b[32], c[32], d[32];
    const double n = calls > 0 ? (double)calls : 1.0;
    printf("\tResident data per force call: %s (local atoms %s, ghost atoms %s, "
           "neighbor lists %s)\n",
        fmtBytes(a, sizeof(a), (res_local + res_ghost + res_list) / n),
        fmtBytes(b, sizeof(b), res_local / n),
        fmtBytes(c, sizeof(c), res_ghost / n),
        fmtBytes(d, sizeof(d), res_list / n));
    printf("\tResident bytes per atom: local=%g, ghost=%g\n",
        stats->atom_bytes,
        stats->ghost_bytes);
    if (r->samples > 0) {
        printf("\tGhost atoms per local atom: %.4f, list entries pointing to ghosts: "
               "%.2f%%\n",
            r->locals > 0 ? (double)r->ghosts / r->locals : 0.0,
            pct(r->ghost_refs, r->refs));
    }
}

static void printMinMaxAvg(const char* what, double mn, double mx, double avg)
{
    printf("\t\t%-24s %14.1f %14.1f %14.1f %10.4f\n",
        what,
        mn,
        mx,
        avg,
        avg > 0 ? mx / avg : 0.0);
}

// Work per OpenMP thread (replayed static schedule) and per MPI rank, if more than one
static void displayBalance(const BalanceStats* b,
    int nranks,
    const double rank_min[2],
    const double rank_max[2],
    const double rank_avg[2],
    int clusters)
{
    const char* rows = clusters ? "i-clusters" : "atoms";
    char label[48];
    if (b->threads > 1) {
        if (b->schedule < 0) {
            printf("\tOpenMP work per thread: not estimated, the schedule (OMP_SCHEDULE) "
                   "is not static\n");
        } else if (b->samples > 0) {
            const double n = (double)b->samples;
            if (b->schedule == 1) {
                printf("\tOpenMP work per thread (%d threads, static schedule, chunk %d, "
                       "%lld list build%s):\n",
                    b->threads,
                    b->chunk,
                    b->samples,
                    b->samples == 1 ? "" : "s");
            } else {
                printf("\tOpenMP work per thread (%d threads, static schedule, %lld list "
                       "build%s):\n",
                    b->threads,
                    b->samples,
                    b->samples == 1 ? "" : "s");
            }
            printf("\t\t%-24s %14s %14s %14s %10s\n", "", "min", "max", "avg", "max/avg");
            snprintf(label, sizeof(label), "%s", rows);
            printMinMaxAvg(label, b->rows_min / n, b->rows_max / n, b->rows_avg / n);
            printMinMaxAvg("list entries",
                b->ent_min / n,
                b->ent_max / n,
                b->ent_avg / n);
        }
    }
    if (nranks > 1) {
        printf("\tMPI work per rank (%d ranks, per force call):\n", nranks);
        printf("\t\t%-24s %14s %14s %14s %10s\n", "", "min", "max", "avg", "max/avg");
        snprintf(label, sizeof(label), "%s", rows);
        printMinMaxAvg(label, rank_min[0], rank_max[0], rank_avg[0]);
        printMinMaxAvg("list entries", rank_min[1], rank_max[1], rank_avg[1]);
    }
}

// Distance in memory of each j to its i, and runs of j next to each other in memory
static void displayLocality(const ReuseStats* r, int clusters, double pos_stride)
{
    const char* row = clusters ? "i-cluster" : "atom";
    printf("\tNeighbor index distance |j - i| (%s, j index space):\n",
        clusters ? "j-clusters" : "atoms");
    printf("\t\t%10s %14s %16s\n", "|j-i| <= d", "entries (cum.)", "position bytes");
    long long cum = 0;
    for (int b = 0; b < REUSE_IBINS; b++) {
        cum += r->idist[b];
        if (b % 2 == 0 || cum == r->refs) {
            char sz[32];
            printf("\t\t%10lld %13.2f%% %16s\n",
                1LL << b,
                pct(cum, r->refs),
                fmtBytes(sz, sizeof(sz), (double)(1LL << b) * pos_stride));
            if (cum == r->refs) {
                break;
            }
        }
    }
    const long long runs = r->refs - r->consec;
    printf("\t\tj entries following j - 1 of the same %s's list (consecutive in memory): "
           "%.2f%%, average run length %.2f\n",
        row,
        pct(r->consec, r->refs),
        runs > 0 ? (double)r->refs / runs : 0.0);
}

void displayStatistics(Parameter* param, Stats* stats, double* timer)
{
#ifdef COMPUTE_STATS
    long long c[15] = { stats->calls,
        stats->atoms,
        stats->iclusters,
        stats->list_entries,
        stats->cluster_pairs,
        stats->iters,
        stats->lanes,
        stats->within,
        stats->outside,
        stats->cpairs_within,
        stats->force_iters,
        stats->shell_rows,
        stats->shell_entries,
        stats->shell_pairs,
        stats->shell_within };
    double bytes = stats->bytes, store = stats->bytes_store, time = stats->time;
    double wait = stats->force_wait;
    double res[3] = { stats->res_local, stats->res_ghost, stats->res_list };
    double flops[2] = { stats->flops_exec, stats->flops_useful };
    BalanceStats bal = stats->balance;
    int nranks       = 1;
    // Rows (atoms or i-clusters) and list entries of this rank per force call
    const double ncalls = stats->calls > 0 ? (double)stats->calls : 1.0;
    const long long nrows = stats->iclusters > 0 ? stats->iclusters : stats->atoms;
    double rank_val[2]    = { nrows / ncalls, stats->list_entries / ncalls };
    double rank_min[2]  = { rank_val[0], rank_val[1] };
    double rank_max[2]  = { rank_val[0], rank_val[1] };
    double rank_avg[2]  = { rank_val[0], rank_val[1] };
    ReuseStats reuse = stats->reuse;

#ifdef _MPI
    int me = 0;
    long long csum[15];
    double bytes_sum, store_sum, time_max, wait_max;
    MPI_Comm_rank(MPI_COMM_WORLD, &me);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);
    MPI_Reduce(c, csum, 15, MPI_LONG_LONG_INT, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&wait, &wait_max, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&bytes, &bytes_sum, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&store, &store_sum, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&time, &time_max, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    double res_sum[3], flops_sum[2];
    MPI_Reduce(res, res_sum, 3, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(flops, flops_sum, 2, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(rank_val, rank_min, 2, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
    MPI_Reduce(rank_val, rank_max, 2, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(rank_val, rank_avg, 2, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    // OpenMP balance over the ranks: lowest minimum, highest maximum, mean average
    double bmin[2] = { bal.rows_min, bal.ent_min };
    double bmax[2] = { bal.rows_max, bal.ent_max };
    double bavg[2] = { bal.rows_avg, bal.ent_avg }, rmin[2], rmax[2], ravg[2];
    MPI_Reduce(bmin, rmin, 2, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD);
    MPI_Reduce(bmax, rmax, 2, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(bavg, ravg, 2, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    const int nr = (int)(sizeof(ReuseStats) / sizeof(long long));
    MPI_Reduce(&stats->reuse, &reuse, nr, MPI_LONG_LONG_INT, MPI_SUM, 0, MPI_COMM_WORLD);

    // The receive buffers are only defined on the root
    if (me != 0) {
        return;
    }
    csum[0] /= nranks; // every rank does the same force calls
    memcpy(c, csum, sizeof(c));
    memcpy(res, res_sum, sizeof(res));
    memcpy(flops, flops_sum, sizeof(flops));
    rank_avg[0] /= nranks;
    rank_avg[1] /= nranks;
    bal.rows_min = rmin[0];
    bal.ent_min  = rmin[1];
    bal.rows_max = rmax[0];
    bal.ent_max  = rmax[1];
    bal.rows_avg = ravg[0] / nranks;
    bal.ent_avg  = ravg[1] / nranks;
    reuse.samples /= nranks;
    bytes = bytes_sum;
    store = store_sum;
    time  = time_max;
    wait  = wait_max;
#endif

    const long long atoms = c[1], iclusters = c[2], entries = c[3], cpairs = c[4];
    const long long iters = c[5], lanes = c[6], within = c[7], outside = c[8];
    const long long cpairs_within = c[9], force_iters = c[10];
    const long long shell_rows = c[11], shell_entries = c[12];
    const long long shell_pairs = c[13], shell_within = c[14];
    // Lanes of one pass over the lists (without the compressed force pass)
    const long long lanes_pass = (lanes - force_iters * stats->width) / stats->passes;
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
    if (shell_entries > 0) {
        printf("\tEight-shell ghost pass (scalar, in the force time, data volume and "
               "flops, not in the counters above): %lld ghost %s, %lld list entries, "
               "%lld pairs (%.2f%% within cut-off)\n",
            shell_rows,
            iclusters > 0 ? "j-clusters" : "atoms",
            shell_entries,
            shell_pairs,
            pct(shell_within, shell_pairs));
    }
    if (stats->entry_bytes > 0) {
        displayData(stats, atoms, iclusters > 0 ? iclusters : atoms, entries);
    }
    printf("\tUseful data volume for force computation: %.2fGB (loads %.2fGB, stores "
           "%.2fGB)\n",
        bytes * 1e-9,
        (bytes - store) * 1e-9,
        store * 1e-9);
    if (stats->flops_pair > 0 && bytes > 0) {
        printf("\tFlops per pair: %d (force only, from the source formula, assuming "
               "div/rcp/rsqrt as one flop and FMA as two)\n",
            stats->flops_pair);
        printf("\tArithmetic intensity: executed %.4f flop/B (%.2f GFlop, all computed "
               "lanes), useful %.4f flop/B (%.2f GFlop, pairs within the cut-off)\n",
            flops[0] / bytes,
            flops[0] * 1e-9,
            flops[1] / bytes,
            flops[1] * 1e-9);
    }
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
    if (stats->atom_bytes > 0) {
        displayResident(stats, &reuse, c[0], res[0], res[1], res[2]);
    }
    displayBalance(&bal, nranks, rank_min, rank_max, rank_avg, iclusters > 0);
    if (reuse.samples > 0) {
        displayReuse(&reuse, iclusters > 0, stats->jitem_bytes);
        displayLocality(&reuse, iclusters > 0, stats->pos_stride);
    }
    printf("\tStatistics computation time (not in the timers): %.2fs\n", time);
    if (nranks > 1) {
        printf("\tMPI wait for the slowest force call before the statistics: %.2fs (max "
               "over ranks, counted in the reverse communication time)\n",
            wait);
    }
#else
    (void)param;
    (void)stats;
    (void)timer;
#endif
}
