/*
 * Copyright (C)  NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of MD-Bench.
 * Use of this source code is governed by a LGPL-3.0
 * license that can be found in the LICENSE file.
 */
#include <math.h>
#include <stdio.h>
#include <string.h>
//---
#include <likwid-marker.h>
//---
#include <allocate.h>
#include <atom.h>
#include <device.h>
#include <eam.h>
#include <force.h>
#include <neighbor.h>
#ifdef NBLIST_CSR
#error                                                                                   \
    "main-stub is not supported with NBLIST_DATA_LAYOUT=CSR (neighbor list initialization requires two-pass build)"
#endif
#include <parameter.h>
#include <pbc.h>
#include <stats.h>
#include <thermo.h>
#include <timers.h>
#include <timing.h>
#include <util.h>

#define HLINE                                                                            \
    "----------------------------------------------------------------------------\n"

// Patterns
#define P_SEQ  0
#define P_FIX  1
#define P_RAND 2

extern void copyDataToCUDADevice(Parameter*, Atom*, Neighbor*);
extern void copyDataFromCUDADevice(Parameter*, Atom*);
extern void cudaDeviceFree(Parameter*);

void init(Parameter* param)
{
    initParameter(param);
    param->input_file  = NULL;
    param->force_field = FF_LJ;
    param->epsilon     = 1.0;
    param->sigma6      = 1.0;
    param->rho         = 0.8442;
    param->ntypes      = 4;
    param->ntimes      = 200;
    param->nx          = 1;
    param->ny          = 1;
    param->nz          = 1;
    param->lattice     = 1.0;
    param->cutforce    = 1000000.0;
    param->cutneigh    = param->cutforce;
    param->mass        = 1.0;
    param->half_neigh  = 0;
    // Unused
    param->dt            = 0.005;
    param->dtforce       = 0.5 * param->dt;
    param->nstat         = 100;
    param->temp          = 1.44;
    param->reneigh_every = 20;
    param->proc_freq     = 2.4;
    param->eam_file      = NULL;
    // param->super_clustering is left as set by initParameter(), which derives
    // it from CLUSTERPAIR_KERNEL_GPU_SUPERCLUSTERS; -sc can still override it.
}

void createNeighbors(
    Atom* atom, Neighbor* neighbor, int pattern, int nneighs, int nreps, int masked)
{
    const int maxneighs      = nneighs * nreps;
    const int ncj            = get_ncj_from_nci(atom->Nclusters_local);
    const unsigned int imask = NBNXN_INTERACTION_MASK_ALL;
    neighbor->maxneighs      = maxneighs;
    neighbor->numneigh = (int*)allocate(ALIGNMENT, atom->Nclusters_max * sizeof(int));
    neighbor->numneigh_masked       = (int*)allocate(ALIGNMENT,
        atom->Nclusters_max * sizeof(int));
    neighbor->numneigh_inner        = (int*)allocate(ALIGNMENT,
        atom->Nclusters_max * sizeof(int));
    neighbor->numneigh_inner_masked = (int*)allocate(ALIGNMENT,
        atom->Nclusters_max * sizeof(int));
    neighbor->neighbors             = (int*)allocate(ALIGNMENT,
        atom->Nclusters_max * maxneighs * sizeof(int));
    neighbor->neighbors_imask       = (unsigned int*)allocate(ALIGNMENT,
        atom->Nclusters_max * maxneighs * sizeof(unsigned int));

    if (pattern == P_RAND && ncj <= nneighs) {
        fprintf(stderr,
            "Error: P_RAND: Number of j-clusters should be higher than number of "
            "j-cluster neighbors per i-cluster!\n");
        exit(-1);
    }

    for (int ci = 0; ci < atom->Nclusters_local; ci++) {
        int j         = (pattern == P_SEQ) ? CJ0_FROM_CI(ci) : 0;
        int m         = (pattern == P_SEQ) ? ncj : nneighs;
        const int nbM = atom->Nclusters_local;

        for (int k = 0; k < nneighs; k++) {
            if (pattern == P_RAND) {
                int found = 0;
                do {
                    int cj                                            = rand() % ncj;
                    neighs(neighbor->neighbors, ci, k, nbM, neighbor) = cj;
                    neighs(neighbor->neighbors_imask, ci, k, nbM, neighbor) = imask;
                    found                                                   = 0;
                    for (int l = 0; l < k; l++) {
                        if (neighs(neighbor->neighbors, ci, l, nbM, neighbor) == cj) {
                            found = 1;
                        }
                    }
                } while (found == 1);
            } else {
                neighs(neighbor->neighbors, ci, k, nbM, neighbor)       = j;
                neighs(neighbor->neighbors_imask, ci, k, nbM, neighbor) = imask;
                j                                                       = (j + 1) % m;
            }
        }

        for (int r = 1; r < nreps; r++) {
            for (int k = 0; k < nneighs; k++) {
                neighs(neighbor->neighbors,
                    ci,
                    r * nneighs + k,
                    nbM,
                    neighbor) = neighs(neighbor->neighbors, ci, k, nbM, neighbor);
                neighs(neighbor->neighbors_imask,
                    ci,
                    r * nneighs + k,
                    nbM,
                    neighbor) = neighs(neighbor->neighbors_imask, ci, k, nbM, neighbor);
            }
        }

        neighbor->numneigh[ci]              = nneighs * nreps;
        neighbor->numneigh_masked[ci]       = (masked == 1) ? (nneighs * nreps) : 0;
        neighbor->numneigh_inner[ci]        = nneighs * nreps;
        neighbor->numneigh_inner_masked[ci] = (masked == 1) ? (nneighs * nreps) : 0;
    }
}

int main(int argc, const char* argv[])
{
    Eam eam;
    Atom atom_data;
    Atom* atom = (Atom*)(&atom_data);
    Neighbor neighbor;
    Stats stats;
    Parameter param;
    char* pattern_str    = NULL;
    int pattern          = P_SEQ;
    int niclusters       = 256;       // Number of local i-clusters
    int iclusters_natoms = CLUSTER_M; // Number of valid atoms within i-clusters
    int nneighs          = 9;         // Number of j-cluster neighbors per i-cluster
    int masked           = 0;         // Use masked loop
    int nreps            = 1;
    int csv              = 0;

#ifdef CUDA_TARGET
    // Must run before growClusters() below allocates pinned host memory;
    // see the matching call in main.c.
    initDeviceContext();
#endif
    LIKWID_MARKER_INIT;
    LIKWID_MARKER_REGISTER("force");
    DEBUG_MESSAGE("Initializing parameters...\n");
    init(&param);

    for (int i = 0; i < argc; i++) {
        if ((strcmp(argv[i], "-f") == 0)) {
            if ((param.force_field = str2ff(argv[++i])) < 0) {
                fprintf(stderr, "Invalid force field!\n");
                exit(-1);
            }
            continue;
        }
        if ((strcmp(argv[i], "-p") == 0)) {
            pattern_str = strdup(argv[++i]);
            if (strncmp(pattern_str, "seq", 3) == 0) {
                pattern = P_SEQ;
            } else if (strncmp(pattern_str, "fix", 3) == 0) {
                pattern = P_FIX;
            } else if (strncmp(pattern_str, "rand", 3) == 0) {
                pattern = P_RAND;
            } else {
                fprintf(stderr, "Invalid pattern!\n");
                exit(-1);
            }
            continue;
        }
        if ((strcmp(argv[i], "-e") == 0)) {
            param.eam_file = strdup(argv[++i]);
            continue;
        }
        if ((strcmp(argv[i], "-m") == 0)) {
            masked = 1;
            continue;
        }
        if ((strcmp(argv[i], "-sc") == 0) ||
            (strcmp(argv[i], "--super-clustering") == 0)) {
            param.super_clustering = atoi(argv[++i]);
            continue;
        }
        if ((strcmp(argv[i], "-n") == 0) || (strcmp(argv[i], "--nsteps") == 0)) {
            param.ntimes = atoi(argv[++i]);
            continue;
        }
        if ((strcmp(argv[i], "-ni") == 0)) {
            niclusters = atoi(argv[++i]);
            continue;
        }
        if ((strcmp(argv[i], "-na") == 0)) {
            iclusters_natoms = atoi(argv[++i]);
            continue;
        }
        if ((strcmp(argv[i], "-nn") == 0)) {
            nneighs = atoi(argv[++i]);
            continue;
        }
        if ((strcmp(argv[i], "-nr") == 0)) {
            nreps = atoi(argv[++i]);
            continue;
        }
        if ((strcmp(argv[i], "--freq") == 0)) {
            param.proc_freq = atof(argv[++i]);
            continue;
        }
        if ((strcmp(argv[i], "--csv") == 0)) {
            csv = 1;
            continue;
        }
        if ((strcmp(argv[i], "-h") == 0) || (strcmp(argv[i], "--help") == 0)) {
            printf("MD Bench: A minimalistic re-implementation of miniMD\n");
            printf(HLINE);
            printf("-f <string>:          force field (lj or eam), default lj\n");
            printf(
                "-p <string>:          pattern for data accesses (seq, fix or rand)\n");
            printf("-n / --nsteps <int>:  number of timesteps for simulation\n");
            printf("-ni <int>:            number of i-clusters (default 256)\n");
            printf("-na <int>:            number of atoms per i-cluster (default %d)\n",
                CLUSTER_M);
            printf("-nn <int>:            number of j-cluster neighbors per i-cluster "
                   "(default 9)\n");
            printf("-nr <int>:            number of times neighbor lists should be "
                   "replicated (default 1)\n");
            printf("-sc <0|1>:            override super-clustering (default: derived "
                   "from the build's CLUSTER_PAIR_KERNEL)\n");
            printf("--freq <real>:        set CPU frequency (GHz) and display average "
                   "cycles per atom and neighbors\n");
            printf("--csv:                set output as CSV style\n");
            printf(HLINE);
            exit(EXIT_SUCCESS);
        }
    }

    if (pattern_str == NULL) {
        pattern_str = strdup("seq\0");
    }

    if (param.force_field == FF_EAM) {
        DEBUG_MESSAGE("Initializing EAM parameters...\n");
        initEam(&param);
    }

    DEBUG_MESSAGE("Initializing atoms...\n");
    initAtom(atom);
    initStats(&stats);

    atom->ntypes  = param.ntypes;
    atom->epsilon = allocate(ALIGNMENT, atom->ntypes * atom->ntypes * sizeof(MD_FLOAT));
    atom->sigma6  = allocate(ALIGNMENT, atom->ntypes * atom->ntypes * sizeof(MD_FLOAT));
    atom->cutforcesq = allocate(ALIGNMENT,
        atom->ntypes * atom->ntypes * sizeof(MD_FLOAT));
    atom->cutneighsq = allocate(ALIGNMENT,
        atom->ntypes * atom->ntypes * sizeof(MD_FLOAT));
    for (int i = 0; i < atom->ntypes * atom->ntypes; i++) {
        atom->epsilon[i]    = param.epsilon;
        atom->sigma6[i]     = param.sigma6;
        atom->cutneighsq[i] = param.cutneigh * param.cutneigh;
        atom->cutforcesq[i] = param.cutforce * param.cutforce;
    }

    DEBUG_MESSAGE("Creating atoms...\n");
    while (atom->Nmax < niclusters * iclusters_natoms) {
        growAtom(atom);
    }

    while (atom->Nclusters_max < niclusters) {
        growClusters(atom, param.super_clustering);
    }

    for (int ci = 0; ci < niclusters; ++ci) {
        int ci_sca_base        = CI_SCALAR_BASE_INDEX(ci);
        int ci_vec_base        = CI_VECTOR3_BASE_INDEX(ci);
        MD_FLOAT* ci_x         = &atom->cl_x[ci_vec_base];
        MD_FLOAT* ci_v         = &atom->cl_v[ci_vec_base];
        int* ci_t              = &atom->cl_t[ci_sca_base];
        MD_FLOAT* ci_sqrt_eps  = &atom->cl_sqrt_epsilon[ci_sca_base];
        MD_FLOAT* ci_sigma3    = &atom->cl_sigma3[ci_sca_base];
        MD_FLOAT* ci_sqrt6c6   = &atom->cl_sqrt6c6[ci_sca_base];
        MD_FLOAT* ci_sqrt12c12 = &atom->cl_sqrt12c12[ci_sca_base];

        for (int cii = 0; cii < iclusters_natoms; ++cii) {
            ci_x[CL_X_INDEX_3D(cii)] = (MD_FLOAT)(ci * iclusters_natoms + cii) * 0.00001;
            ci_x[CL_Y_INDEX_3D(cii)] = (MD_FLOAT)(ci * iclusters_natoms + cii) * 0.00001;
            ci_x[CL_Z_INDEX_3D(cii)] = (MD_FLOAT)(ci * iclusters_natoms + cii) * 0.00001;
            ci_v[CL_X_INDEX_3D(cii)] = 0.0;
            ci_v[CL_Y_INDEX_3D(cii)] = 0.0;
            ci_v[CL_Z_INDEX_3D(cii)] = 0.0;
            ci_t[cii]                = rand() % atom->ntypes;
            // All types share the same LJ parameters here, so the geometric
            // combination rule's per-atom sqrt(epsilon)/sigma^3 are uniform too.
            ci_sqrt_eps[cii]  = sqrt(param.epsilon);
            ci_sigma3[cii]    = sqrt(param.sigma6);
            ci_sqrt6c6[cii]   = LJ_SQRT_6C6_COEF * ci_sqrt_eps[cii] * ci_sigma3[cii];
            ci_sqrt12c12[cii] = LJ_SQRT_12C12_COEF * ci_sqrt_eps[cii] * ci_sigma3[cii] *
                                ci_sigma3[cii];
            atom->Nlocal++;
        }

        for (int cii = iclusters_natoms; cii < CLUSTER_M; cii++) {
            ci_x[CL_X_INDEX_3D(cii)] = CLUSTER_PAD_COORD;
            ci_x[CL_Y_INDEX_3D(cii)] = CLUSTER_PAD_COORD;
            ci_x[CL_Z_INDEX_3D(cii)] = CLUSTER_PAD_COORD;
            clearClusterAtom(atom, ci_sca_base + cii);
        }

        atom->iclusters[ci].natoms = iclusters_natoms;
        atom->Nclusters_local++;
    }

    // Resident data of a force call: cluster arrays (padding included) and the lists
    const int types       = param.lj_comb_rule == LJ_COMB_MATRIX;
    const int geom        = param.lj_comb_rule == LJ_COMB_GEOM;
    const double slots    = (double)atom->Nclusters_local * CLUSTER_M;
    const double atom_bytes = (ATOM_DIM + 3) * sizeof(MD_FLOAT) + sizeof(int) +
                              (types ? sizeof(int) : 0) +
                              (geom ? 2 * sizeof(MD_FLOAT) : 0);
#if defined(CUDA_TARGET) || defined(CLUSTERPAIR_KERNEL_REF)
    const int counts = 1;
#else
    const int counts = 3; // inner, masked and inner masked counts
#endif
    const double entry_bytes = sizeof(int) * (param.super_clustering ? 2 : 1);
    const double estim_atom_volume      = slots * atom_bytes;
    const double estim_neighbors_volume = (double)atom->Nclusters_local *
                                          ((double)nneighs * nreps * entry_bytes +
                                              counts * sizeof(int));
    const double estim_volume           = estim_atom_volume + estim_neighbors_volume;

    if (!csv) {
        printf("Kernel: %s, MxN: %dx%d, Vector width: %d\n",
            KERNEL_NAME,
            CLUSTER_M,
            CLUSTER_N,
            VECTOR_WIDTH);
        printf("Floating-point precision: %s\n", PRECISION_STRING);
        printf("Super-clustering: %s\n", (param.super_clustering) ? "yes" : "no");
        printf("Pattern: %s\n", pattern_str);
        printf("Number of timesteps: %d\n", param.ntimes);
        printf("Number of i-clusters: %d\n", niclusters);
        printf("Number of atoms per i-cluster: %d\n", iclusters_natoms);
        printf("Number of j-cluster neighbors per i-cluster: %d\n", nneighs);
        printf("Number of times to replicate neighbor lists: %d\n", nreps);
        printf("Estimated resident data (KiB): %.4f\n", estim_volume / 1024.0);
        printf("Estimated atom data (KiB): %.4f (%g B per atom slot: positions, forces, "
               "atom ids%s%s)\n",
            estim_atom_volume / 1024.0,
            atom_bytes,
            types ? ", types" : "",
            geom ? ", LJ parameters" : "");
        printf("Estimated neighbor list data (KiB): %.4f (%d entries per i-cluster, "
               "counts)\n",
            estim_neighbors_volume / 1024.0,
            nneighs * nreps);
    }

    DEBUG_MESSAGE("Defining j-clusters...\n");
    defineJClusters(&param, atom);
    DEBUG_MESSAGE("Initializing neighbor lists...\n");
    initNeighbor(&neighbor, &param);
    DEBUG_MESSAGE("Creating neighbor lists...\n");
    createNeighbors(atom, &neighbor, pattern, nneighs, nreps, masked);
    initDevice(&param, atom, &neighbor);
#ifdef CUDA_TARGET
    copyDataToCUDADevice(&param, atom, &neighbor);
#endif
    initForce(&param);
    DEBUG_MESSAGE("Computing forces...\n");

    double T_accum = 0.0;
    for (int i = 0; i < param.ntimes; i++) {
#if defined(MEM_TRACER) || defined(INDEX_TRACER)
        traceAddresses(&param, atom, &neighbor, i + 1);
#endif

        T_accum += computeForce(&param, atom, &neighbor, &stats);
#ifdef COMPUTE_STATS
        computeStats(&param, atom, &neighbor, &stats, i == 0);
#endif
    }

#ifdef CUDA_TARGET
    copyDataFromCUDADevice(&param, atom);
    cudaDeviceFree(&param);
#endif

    double freq_hz                     = param.proc_freq * 1.e9;
    const double atoms_updates_per_sec = (double)(atom->Nlocal) / T_accum *
                                         (double)(param.ntimes);
    const double cycles_per_atom = T_accum / (double)(atom->Nlocal) /
                                   (double)(param.ntimes) * freq_hz;
    const double cycles_per_neigh = cycles_per_atom / (double)(nneighs);

    if (!csv) {
        printf("Total time: %.4f, Mega atom updates/s: %.4f\n",
            T_accum,
            atoms_updates_per_sec / 1.e6);
        if (param.proc_freq > 0.0) {
            printf("Cycles per atom: %.4f, Cycles per neighbor: %.4f\n",
                cycles_per_atom,
                cycles_per_neigh);
        }
    } else {
        printf("steps,pattern,niclusters,iclusters_natoms,nneighs,nreps,total "
               "vol.(KiB),atoms vol.(KiB),neigh vol.(KiB),time(s),atom upds/s(M)");
        if (param.proc_freq > 0.0) {
            printf(",cy/atom,cy/neigh");
        }
        printf("\n");

        printf("%d,%s,%d,%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f",
            param.ntimes,
            pattern_str,
            niclusters,
            iclusters_natoms,
            nneighs,
            nreps,
            estim_volume / 1024.0,
            estim_atom_volume / 1024.0,
            estim_neighbors_volume / 1024.0,
            T_accum,
            atoms_updates_per_sec / 1.e6);

        if (param.proc_freq > 0.0) {
            printf(",%.4f,%.4f", cycles_per_atom, cycles_per_neigh);
        }
        printf("\n");
    }

    double timer[NUMTIMER];
    timer[FORCE] = T_accum;
    displayStatistics(&param, &stats, timer);
    LIKWID_MARKER_CLOSE;
    return EXIT_SUCCESS;
}
