/*
 * Copyright (C)  NHR@FAU, University Erlangen-Nuremberg.
 * All rights reserved. This file is part of MD-Bench.
 * Use of this source code is governed by a LGPL-3.0
 * license that can be found in the LICENSE file.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <allocate.h>
#include <atom.h>
#include <force.h>
#include <parameter.h>
#include <util.h>
// simd.h needs a SIMD instruction set (VECTOR_WIDTH is 1 without SIMD and on GPUs)
#if VECTOR_WIDTH > 1
#include <simd.h>
#endif
// Fallback for SIMD_INTRINSICS when simd.h not included
#ifndef SIMD_INTRINSICS
#define SIMD_INTRINSICS "scalar"
#endif
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef _MPI
#include <mpi.h>
#endif

// Compute per-type sqrt(epsilon) and sigma^3 for geometric combination rule
void computePerTypeLJParameters(
    int ntypes, Parameter* param, MD_FLOAT* sqrt_epsilon, MD_FLOAT* sigma3)
{
    int param_ntypes = param->ntypes;
    for (int t = 0; t < ntypes; t++) {
        MD_FLOAT eps    = (t < param_ntypes && param->epsilon_per_type)
                              ? param->epsilon_per_type[t]
                              : param->epsilon;
        MD_FLOAT sig    = (t < param_ntypes && param->sigma_per_type)
                              ? param->sigma_per_type[t]
                              : param->sigma;
        sqrt_epsilon[t] = sqrt(eps);
        sigma3[t]       = sig * sig * sig;
    }
}

// Compute type-pair matrix from per-type arrays (for scalar kernels)
// epsilon[i*ntypes+j] = sqrt_epsilon[i] * sqrt_epsilon[j]
// sigma6[i*ntypes+j] = sigma3[i] * sigma3[j]
void computeTypePairLJParameters(int ntypes,
    MD_FLOAT* sqrt_epsilon_per_type,
    MD_FLOAT* sigma3_per_type,
    MD_FLOAT* epsilon,
    MD_FLOAT* sigma6)
{
    // Geometric combination of all pairs, the matrix of every combination rule
    for (int i = 0; i < ntypes; i++) {
        for (int j = 0; j < ntypes; j++) {
            int idx      = i * ntypes + j;
            epsilon[idx] = sqrt_epsilon_per_type[i] * sqrt_epsilon_per_type[j];
            sigma6[idx]  = sigma3_per_type[i] * sigma3_per_type[j];
        }
    }
}

int str2ljcomb(const char* name)
{
    if (strcmp(name, "single") == 0) return LJ_COMB_SINGLE;
    if (strcmp(name, "geometric") == 0) return LJ_COMB_GEOM;
    if (strcmp(name, "matrix") == 0) return LJ_COMB_MATRIX;
    if (strcmp(name, "auto") == 0) return LJ_COMB_AUTO;
    return -1;
}

const char* ljcomb2str(int rule)
{
    switch (rule) {
    case LJ_COMB_SINGLE:
        return "single";
    case LJ_COMB_GEOM:
        return "geometric";
    case LJ_COMB_MATRIX:
        return "matrix";
    case LJ_COMB_AUTO:
        return "auto";
    default:
        return "invalid";
    }
}

int str2simdmode(const char* name)
{
    if (strcmp(name, "autovec") == 0) return SIMD_MODE_AUTOVEC;
    if (strcmp(name, "intrinsics") == 0) return SIMD_MODE_INTRINSICS;
    if (strcmp(name, "intrinsics-compress") == 0) return SIMD_MODE_INTRINSICS_COMPRESS;
    return -1;
}

const char* simdmode2str(int mode)
{
    switch (mode) {
    case SIMD_MODE_AUTOVEC:
        return "autovec";
    case SIMD_MODE_INTRINSICS:
        return "intrinsics";
    case SIMD_MODE_INTRINSICS_COMPRESS:
        return "intrinsics-compress";
    default:
        return "invalid";
    }
}

int str2ljtableindex(const char* name)
{
    if (strcmp(name, "r") == 0) return LJ_TABLE_INDEX_R;
    if (strcmp(name, "rsq") == 0) return LJ_TABLE_INDEX_RSQ;
    return -1;
}

const char* ljtableindex2str(int index)
{
    return index == LJ_TABLE_INDEX_RSQ ? "rsq" : "r";
}

// auto (0) or a positive number of j-slices, -1 for anything else
int str2jslices(const char* value)
{
    if (strcmp(value, "auto") == 0) return 0;
    char* end;
    long n = strtol(value, &end, 10);
    return (end != value && *end == '\0' && n > 0 && n <= 65535) ? (int)n : -1;
}

/* Resolves --lj-comb auto and checks the rule against the atom types. The type-pair
 * matrix is always the geometric combination of the per-type parameters, so geometric and
 * matrix give the same forces; single needs every type to have the global epsilon and
 * sigma. */
void resolveLJCombRule(Parameter* param,
    int ntypes,
    const MD_FLOAT* sqrt_epsilon_per_type,
    const MD_FLOAT* sigma3_per_type)
{
    const MD_FLOAT sqrt_eps = sqrt(param->epsilon);
    const MD_FLOAT sigma3   = param->sigma * param->sigma * param->sigma;
    // EAM has per-type tables besides epsilon and sigma
    int uniform = param->force_field != FF_EAM || ntypes == 1;
    for (int t = 0; t < ntypes; t++) {
        if (sqrt_epsilon_per_type[t] != sqrt_eps || sigma3_per_type[t] != sigma3) {
            uniform = 0;
        }
    }

    if (param->lj_comb_rule == LJ_COMB_AUTO) {
        param->lj_comb_rule = uniform ? LJ_COMB_SINGLE : LJ_COMB_GEOM;
    } else if (param->lj_comb_rule == LJ_COMB_SINGLE && !uniform) {
        fprintf(stderr,
            "Error: --lj-comb single needs atom types with the same epsilon and sigma, "
            "use "
            "geometric, matrix or auto\n");
        exit(EXIT_FAILURE);
    }
}

void initParameter(Parameter* param)
{
    param->input_file           = NULL;
    param->vtk_file             = NULL;
    param->xtc_file             = NULL;
    param->eam_file             = NULL;
    param->write_atom_file      = NULL;
    param->types_file           = NULL;
    param->force_field          = FF_LJ;
    param->epsilon              = 1.0;
    param->sigma                = 1.0;
    param->sigma6               = 1.0;
    param->rho                  = 0.8442;
    param->ntypes               = 4;
    param->lj_comb_rule         = LJ_COMB_MATRIX;
    param->epsilon_per_type     = NULL;
    param->sigma_per_type       = NULL;
    param->ntimes               = 200;
    param->dt                   = 0.005;
    param->nx                   = 32;
    param->ny                   = 32;
    param->nz                   = 32;
    param->pbc_x                = 1;
    param->pbc_y                = 1;
    param->pbc_z                = 1;
    param->cutforce             = 2.5;
    param->skin                 = 0.3;
    param->outer_skin           = 0.0;
    param->cutneigh             = param->cutforce + param->skin + param->outer_skin;
    param->temp                 = 1.44;
    param->nstat                = 100;
    param->mass                 = 1.0;
    param->dtforce              = 0.5 * param->dt;
    param->reneigh_every        = 20;
    param->displacement_reneigh = 0;
    param->resort_every         = -1; // auto, see parseCommandLine()
    param->prune_every          = 5;
    param->x_out_every          = 20;
    param->v_out_every          = 5;
    param->half_neigh           = 0;
    param->proc_freq            = 2.4;
    param->lj_table_points      = 1000;
#ifdef CLUSTERPAIR_KERNEL_GPU_SUPERCLUSTERS
    param->super_clustering = 1;
#else
    param->super_clustering = 0;
#endif
    param->ref_kernel = 0;
    // MPI
    param->balance       = 0;
    param->method        = 0;
    param->balance_every = param->reneigh_every;
    param->setup         = 1;
    param->verbose       = 0;
    // gmx benchmark
    param->gmxbenchmark = false;
    param->size         = 1;
    // electrostatics
    param->epsfac              = 1.0;
    param->ewald_rtol          = 1e-5;
    param->ewald_beta          = 0.0;
    param->ewald_table_scale   = 0.0;
    param->ewald_table_size    = 0;
    param->ewald_table_f       = NULL;
    param->ewald_table_v       = NULL;
    param->ewald_table_fdv0    = NULL;
    param->kernel_bench        = 0;
    param->dump_forces_file    = NULL;
    param->compute_energy      = false;
    param->energy_lj           = 0.0;
    param->energy_coul         = 0.0;
    param->half_lj             = false;
    param->molsize             = 0;
    param->accurate_reciprocal = 1;
    param->kernel_prefetch     = 1;
    param->force_simd          = SIMD_MODE_AUTOVEC;
    param->neighbor_simd       = SIMD_MODE_AUTOVEC;
    param->lj_table_index      = LJ_TABLE_INDEX_RSQ;
    param->gpu_j_slices        = 0;
    param->pinned_memory       = 1;
#ifdef _OPENMP
    // Use static scheduling as default
    if (getenv("OMP_SCHEDULE") == NULL) {
        omp_set_schedule(omp_sched_static, 0);
    }
#endif
}

void readTypesFile(Parameter* param)
{
    FILE* fp = fopen(param->types_file, "r");
    char line[MAXLINE];

    if (!fp) {
        fprintf(stderr, "Could not open types file: %s\n", param->types_file);
        exit(-1);
    }

    // First pass: count data lines
    int count = 0;
    while (fgets(line, MAXLINE, fp) != NULL) {
        int i;
        for (i = 0; line[i] != '\0' && line[i] != '#'; i++)
            ;
        line[i] = '\0';
        if (strtok(line, " \t\n") != NULL) {
            count++;
        }
    }

    if (count == 0) {
        fprintf(stderr, "Types file contains no data: %s\n", param->types_file);
        fclose(fp);
        exit(-1);
    }

    param->ntypes           = count;
    param->epsilon_per_type = (MD_FLOAT*)allocate(ALIGNMENT, count * sizeof(MD_FLOAT));
    param->sigma_per_type   = (MD_FLOAT*)allocate(ALIGNMENT, count * sizeof(MD_FLOAT));

    // Second pass: read values
    rewind(fp);
    int t = 0;
    while (fgets(line, MAXLINE, fp) != NULL && t < count) {
        int i;
        for (i = 0; line[i] != '\0' && line[i] != '#'; i++)
            ;
        line[i]     = '\0';
        char* s_eps = strtok(line, " \t\n");
        if (s_eps == NULL) {
            continue;
        }
        char* s_sig = strtok(NULL, " \t\n");
        if (s_sig == NULL) {
            fprintf(stderr,
                "Types file line %d: expected 'epsilon sigma', got only one value\n",
                t + 1);
            fclose(fp);
            exit(-1);
        }
        param->epsilon_per_type[t] = atof(s_eps);
        param->sigma_per_type[t]   = atof(s_sig);
        t++;
    }

    fclose(fp);
}

void readParameter(Parameter* param, const char* filename)
{
    FILE* fp = fopen(filename, "r");
    char line[MAXLINE];
    int i;
    int explicit_epsilon = 0, explicit_sigma = 0, explicit_ntypes = 0;

    if (!fp) {
        fprintf(stderr, "Could not open parameter file: %s\n", filename);
        exit(-1);
    }

    while (fgets(line, MAXLINE, fp) != NULL) {
        for (i = 0; line[i] != '\0' && line[i] != '#'; i++)
            ;
        line[i] = '\0';

        char* tok = strtok(line, " \t\n\r");
        char* val = strtok(NULL, " \t\n\r");

#define PARAM_MATCH(tok, p) STR_EQ((tok), #p)
#define PARSE_PARAM(p, f)                                                                \
    if (PARAM_MATCH(tok, p)) {                                                           \
        param->p = f(val);                                                               \
    }
#define PARSE_PARAM_FLAG(p, f, flag)                                                     \
    if (PARAM_MATCH(tok, p)) {                                                           \
        param->p = f(val);                                                               \
        flag     = 1;                                                                    \
    }
#define PARSE_STRING(p) PARSE_PARAM(p, strdup)
#define PARSE_INT(p)    PARSE_PARAM(p, atoi)
#define PARSE_REAL(p)   PARSE_PARAM(p, atof)

        if (tok != NULL && val != NULL) {
            PARSE_PARAM(force_field, str2ff);
            PARSE_STRING(input_file);
            PARSE_STRING(eam_file);
            PARSE_STRING(vtk_file);
            PARSE_STRING(xtc_file);
            PARSE_STRING(types_file);
            PARSE_PARAM_FLAG(epsilon, atof, explicit_epsilon);
            PARSE_PARAM_FLAG(sigma, atof, explicit_sigma);
            PARSE_REAL(rho);
            PARSE_REAL(dt);
            PARSE_REAL(cutforce);
            PARSE_REAL(skin);
            PARSE_REAL(outer_skin);
            PARSE_REAL(temp);
            PARSE_REAL(mass);
            PARSE_REAL(proc_freq);
            PARSE_PARAM_FLAG(ntypes, atoi, explicit_ntypes);
            PARSE_INT(ntimes);
            PARSE_INT(nx);
            PARSE_INT(ny);
            PARSE_INT(nz);
            PARSE_INT(pbc_x);
            PARSE_INT(pbc_y);
            PARSE_INT(pbc_z);
            PARSE_INT(nstat);
            PARSE_INT(reneigh_every);
            PARSE_INT(resort_every);
            PARSE_INT(prune_every);
            PARSE_INT(x_out_every);
            PARSE_INT(v_out_every);
            PARSE_INT(half_neigh);
            PARSE_INT(lj_table_points);
            PARSE_INT(method);
            PARSE_INT(balance);
            PARSE_INT(balance_every);
            PARSE_INT(super_clustering);
            PARSE_PARAM(lj_comb_rule, str2ljcomb);
            PARSE_INT(accurate_reciprocal);
            PARSE_INT(kernel_prefetch);
            PARSE_PARAM(force_simd, str2simdmode);
            PARSE_PARAM(neighbor_simd, str2simdmode);
            PARSE_PARAM(lj_table_index, str2ljtableindex);
            PARSE_PARAM(gpu_j_slices, str2jslices);
            PARSE_INT(pinned_memory);
            PARSE_INT(ref_kernel);
        }
    }

    if (param->lj_comb_rule < 0) {
        fprintf(stderr,
            "Error: lj_comb_rule must be one of single, geometric, matrix or auto\n");
        exit(-1);
    }
    if (param->force_simd < 0 || param->neighbor_simd < 0) {
        fprintf(stderr,
            "Error: force_simd and neighbor_simd must be one of autovec, intrinsics or "
            "intrinsics-compress\n");
        exit(-1);
    }
    if (param->lj_table_index < 0) {
        fprintf(stderr, "Error: lj_table_index must be r or rsq\n");
        exit(-1);
    }
    if (param->gpu_j_slices < 0) {
        fprintf(stderr, "Error: gpu_j_slices must be auto or a positive integer\n");
        exit(-1);
    }

    if (param->types_file != NULL &&
        (explicit_epsilon || explicit_sigma || explicit_ntypes)) {
        fprintf(stderr,
            "Error: 'types_file' cannot be combined with 'epsilon', 'sigma', or 'ntypes'."
            " Per-type parameters must be specified exclusively in the types file.\n");
        exit(-1);
    }

    if (param->types_file != NULL) {
        readTypesFile(param);
    }

    // Update dtforce
    param->dtforce = 0.5 * param->dt;

    // Update sigma6 parameter
    MD_FLOAT s2   = param->sigma * param->sigma;
    param->sigma6 = s2 * s2 * s2;

    // Update balance parameter, 10 could be change
    param->balance_every *= param->reneigh_every;

    // Clamp outer skin parameter to 0.0 if required
    param->outer_skin = MAX(param->outer_skin, 0.0);

    param->cutneigh = param->cutforce + param->skin + param->outer_skin;
    fclose(fp);
}

// Ewald splitting coefficient such that erfc(beta * cutoff) == rtol
// (same bisection as GROMACS' calc_ewaldcoeff_q)
double computeEwaldCoefficient(double cutoff, double rtol)
{
    double beta = 5.0, low, high;
    int n, i = 0;

    do {
        i++;
        beta *= 2.0;
    } while (erfc(beta * cutoff) > rtol);

    n    = i + 60;
    low  = 0.0;
    high = beta;
    for (i = 0; i < n; i++) {
        beta = (low + high) / 2.0;
        if (erfc(beta * cutoff) > rtol) {
            low = beta;
        } else {
            high = beta;
        }
    }
    return beta;
}

void printParameter(Parameter* param)
{
    fprintf(stdout, "SIMULATION PARAMETERS\n");
    fprintf(stdout,
        "-------------------------------------------------------------------------------"
        "\n");

    // Computational kernel
    fprintf(stdout, "  Computational Kernel:\n");
    fprintf(stdout,
        "    Force field:                       %s\n",
        ff2str(param->force_field));
#if !defined(CLUSTER_PAIR) && !defined(CUDA_TARGET)
    // Verlet-list CPU kernels (--force-simd)
    fprintf(stdout,
        "    Kernel:                            %s\n",
        simdmode2str(param->force_simd));
#elif defined(CLUSTER_M)
    fprintf(stdout,
        "    Kernel:                            %s (MxN: %dx%d, Vector width: %d)\n",
        KERNEL_NAME,
        CLUSTER_M,
        CLUSTER_N,
        VECTOR_WIDTH);
#else
    fprintf(stdout, "    Kernel:                            %s\n", KERNEL_NAME);
#endif

#ifdef CUDA_TARGET
    fprintf(stdout, "    SIMD/Architecture:                 CUDA\n");
    fprintf(stdout,
        "    Super-clustering:                  %s\n",
        (param->super_clustering) ? "yes" : "no");
    fprintf(stdout,
        "    Force kernel version:              %s\n",
        param->ref_kernel ? "ref" : "optimized");
    if (param->gpu_j_slices > 0) {
        fprintf(stdout,
            "    GPU j-slices:                      %d\n",
            param->gpu_j_slices);
    } else {
        fprintf(stdout, "    GPU j-slices:                      auto\n");
    }
    fprintf(stdout,
        "    Pinned host memory:                %s\n",
        param->pinned_memory ? "yes" : "no");
#else
    fprintf(stdout, "    SIMD/Architecture:                 %s\n", SIMD_INTRINSICS);
#endif
#if defined(CLUSTER_PAIR) && !defined(USE_REFERENCE_KERNEL) && !defined(CUDA_TARGET)
    fprintf(stdout,
        "    Accurate 1/r and 1/r^2:            %s\n",
        ACCURATE_RECIP_STR(param));
    fprintf(stdout,
        "    j-cluster prefetch:                %s\n",
        param->kernel_prefetch ? "yes" : "no");
#ifdef NO_CLUSTER_RSQ_CLAMP
    fprintf(stdout, "    Minimum r^2 clamp:                 no\n");
#else
    fprintf(stdout, "    Minimum r^2 clamp:                 yes\n");
#endif
#elif !defined(CLUSTER_PAIR) && !defined(CUDA_TARGET)
    if (param->force_simd != SIMD_MODE_AUTOVEC) {
        fprintf(stdout,
            "    Accurate 1/r^2:                    %s\n",
            ACCURATE_RECIP_STR(param));
    }
#elif defined(CUDA_TARGET)
    fprintf(stdout,
        "    Accurate 1/r and 1/r^2:            %s\n",
        param->accurate_reciprocal ? "yes (IEEE)" : "no (fast division/rsqrt)");
#endif
    fprintf(stdout, "    Atom data layout:                  %s\n", POS_DATA_LAYOUT);
    fprintf(stdout, "    Neighbor-list layout:              %s\n", NBLIST_DATA_LAYOUT);
#if !defined(CLUSTER_PAIR) && !defined(CUDA_TARGET)
    fprintf(stdout,
        "    Neighbor-list build:               %s\n",
        simdmode2str(param->neighbor_simd));
#endif
    fprintf(stdout, "    FP precision:                      %s\n", PRECISION_STRING);

    // System configuration
    fprintf(stdout, "\n  System Configuration:\n");
    if (param->input_file != NULL) {
        fprintf(stdout, "    Input file:                        %s\n", param->input_file);
    }
    if (param->vtk_file != NULL) {
        fprintf(stdout, "    VTK file:                          %s\n", param->vtk_file);
    }
    if (param->xtc_file != NULL) {
        fprintf(stdout, "    XTC file:                          %s\n", param->xtc_file);
    }
    if (param->eam_file != NULL) {
        fprintf(stdout, "    EAM file:                          %s\n", param->eam_file);
    }
    if (param->types_file != NULL) {
        fprintf(stdout, "    Types file:                        %s\n", param->types_file);
    }
    fprintf(stdout,
        "    Unit cells (nx,ny,nz):             %d x %d x %d\n",
        param->nx,
        param->ny,
        param->nz);
    fprintf(stdout,
        "    Domain box sizes:                  %.2e x %.2e x %.2e\n",
        param->xprd,
        param->yprd,
        param->zprd);
    fprintf(stdout,
        "    Periodic boundary:                 %s %s %s\n",
        param->pbc_x ? "x" : "-",
        param->pbc_y ? "y" : "-",
        param->pbc_z ? "z" : "-");

    // Physical parameters
    fprintf(stdout, "\n  Physical Parameters:\n");
    fprintf(stdout, "    Lattice constant:                  %.6e\n", param->lattice);
    fprintf(stdout, "    Temperature:                       %.6e\n", param->temp);
    fprintf(stdout, "    Density:                           %.6e\n", param->rho);
    fprintf(stdout, "    Mass:                              %.6e\n", param->mass);
    fprintf(stdout, "    Epsilon:                           %.6e\n", param->epsilon);
    fprintf(stdout, "    Sigma:                             %.6e\n", param->sigma);
    fprintf(stdout, "    Number of types:                   %d\n", param->ntypes);
    fprintf(stdout,
        "    LJ combination rule:               %s\n",
        ljcomb2str(param->lj_comb_rule));
    fprintf(stdout, "    Coulomb:                           %s\n", COULOMB_RULE_NAME);
#if COULOMB_IS_EWALD
    fprintf(stdout, "    Ewald coefficient:                 %.6e\n", param->ewald_beta);
#endif
#if COULOMB_RULE == COULOMB_EWALD_TABLE
    fprintf(stdout,
        "    Ewald table:                       %d points, spacing %.4e\n",
        param->ewald_table_size,
        1.0 / param->ewald_table_scale);
#endif
    fprintf(stdout,
        "    Energies:                          %s\n",
        param->compute_energy ? "yes" : "no");
    fprintf(stdout,
        "    Half-LJ i-clusters:                %s\n",
        param->half_lj ? "yes" : "no");
    if (param->molsize > 1) {
        fprintf(stdout,
            "    Molecular exclusions:              yes (%d atoms per molecule)\n",
            param->molsize);
    }
    if (param->lj_comb_rule != LJ_COMB_SINGLE && param->epsilon_per_type != NULL) {
        fprintf(stdout, "    Per-type epsilon:                  ");
        for (int i = 0; i < param->ntypes; i++) {
            fprintf(stdout, "[%d]=%.4e ", i, param->epsilon_per_type[i]);
        }
        fprintf(stdout, "\n");
    }
    if (param->lj_comb_rule != LJ_COMB_SINGLE && param->sigma_per_type != NULL) {
        fprintf(stdout, "    Per-type sigma:                    ");
        for (int i = 0; i < param->ntypes; i++) {
            fprintf(stdout, "[%d]=%.4e ", i, param->sigma_per_type[i]);
        }
        fprintf(stdout, "\n");
    }

    // Simulation parameters
    fprintf(stdout, "\n  Simulation Control:\n");
    fprintf(stdout, "    Timesteps:                         %d\n", param->ntimes);
    fprintf(stdout, "    Timestep (dt):                     %.6e\n", param->dt);
    fprintf(stdout, "    Cutoff radius:                     %.6e\n", param->cutforce);
    fprintf(stdout, "    Skin distance:                     %.6e\n", param->skin);
    fprintf(stdout, "    Outer skin (additive):             %.6e\n", param->outer_skin);
    fprintf(stdout,
        "    Half neighbor-lists:               %s\n",
        param->half_neigh ? "yes" : "no");
    fprintf(stdout, "    Reneighbor interval:               %d\n", param->reneigh_every);
    fprintf(stdout,
        "    Displacement reneighbor:           %s\n",
        param->displacement_reneigh ? "enabled" : "disabled");
    fprintf(stdout, "    Report stats every:                %d steps\n", param->nstat);
    if (param->resort_every > 0) {
        fprintf(stdout,
            "    Resort atoms every:                %d steps\n",
            param->resort_every);
    } else if (param->resort_every < 0) {
        fprintf(stdout,
            "    Resort atoms:                      at every neighbor-list build\n");
    }
    fprintf(stdout,
        "    Prune every:                       %d steps\n",
        param->prune_every);
    fprintf(stdout,
        "    Output positions:                  every %d steps\n",
        param->x_out_every);
    fprintf(stdout,
        "    Output velocities:                 every %d steps\n",
        param->v_out_every);
    fprintf(stdout,
        "    Processor freq:                    %.2f GHz\n",
        param->proc_freq);

    // Parallel configuration
    fprintf(stdout, "\n  Parallel Configuration:\n");
#ifdef _MPI
    int nranks = 1;
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);
    fprintf(stdout, "    MPI ranks:                         %d\n", nranks);
    char str[20];
    strcpy(str,
        (param->method == 1)   ? "Half Shell"
        : (param->method == 2) ? "Eight Shell"
        : (param->method == 3) ? "Half Stencil"
                               : "Full Shell");
    fprintf(stdout, "    MPI method:                        %s\n", str);
    strcpy(str,
        (param->balance == 1)   ? "mean RCB"
        : (param->balance == 2) ? "mean Time RCB"
        : (param->balance == 3) ? "Staggered"
                                : "cartesian");
    fprintf(stdout, "    Domain partition:                  %s\n", str);
    if (param->balance)
        fprintf(stdout,
            "    Rebalancing every:                 %d steps\n",
            param->balance_every);
#else
    fprintf(stdout, "    MPI ranks:                         1 (not compiled)\n");
#endif

#ifdef _OPENMP
    int nthreads  = 0;
    int chunkSize = 0;
    omp_sched_t schedKind;
    char schedType[10];
#pragma omp parallel
#pragma omp master
    {
        omp_get_schedule(&schedKind, &chunkSize);

        switch ((omp_sched_t)((int)schedKind & ~(int)omp_sched_monotonic)) {
        case omp_sched_static:
            strcpy(schedType, "static");
            break;
        case omp_sched_dynamic:
            strcpy(schedType, "dynamic");
            break;
        case omp_sched_guided:
            strcpy(schedType, "guided");
            break;
        case omp_sched_auto:
            strcpy(schedType, "auto");
            break;
        case omp_sched_monotonic:
            strcpy(schedType, "auto");
            break;
        }

        nthreads = omp_get_max_threads();
    }

    fprintf(stdout, "    OpenMP threads:                    %d\n", nthreads);
    fprintf(stdout,
        "    OpenMP schedule:                   (%s,%d)\n",
        schedType,
        chunkSize);
#else
    fprintf(stdout, "    OpenMP threads:                    1 (not compiled)\n");
#endif

    fprintf(stdout,
        "-------------------------------------------------------------------------------"
        "\n");
    fflush(stdout);
}
