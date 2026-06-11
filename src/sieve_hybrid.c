/*
 * sieve_hybrid.c  –  Hybrid MPI + OpenMP Sieve of Eratosthenes
 *
 * Usage:  mpirun -np <P> ./sieve_hybrid <N> [threads_per_proc]
 *   P                number of MPI processes
 *   N                upper bound (inclusive)
 *   threads_per_proc OpenMP threads per MPI process (default: OMP_NUM_THREADS)
 *
 * Algorithm:
 *   Same three-phase strategy as sieve_mpi.c, but Phase 2 is further
 *   parallelised within each MPI rank using OpenMP.  Each OMP thread
 *   handles a sub-segment of the rank's segment, giving a two-level
 *   hierarchy: MPI distributes across nodes, OpenMP exploits cores within
 *   a node.
 *
 *   Total parallelism = P (MPI processes) × T (threads per process).
 *
 * MPI thread safety: MPI_THREAD_FUNNELED is requested – only the master
 *   thread makes MPI calls, so the OpenMP region never touches MPI.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>
#include <omp.h>
#include "common.h"

int main(int argc, char *argv[])
{
    int provided;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);

    int rank, nproc;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);

    if (argc < 2) {
        if (rank == 0)
            fprintf(stderr,
                    "Usage: mpirun -np P %s <N> [threads_per_proc]\n", argv[0]);
        MPI_Finalize();
        return 1;
    }

    long long N        = atoll(argv[1]);
    int       nthreads = (argc >= 3) ? atoi(argv[2]) : omp_get_max_threads();
    omp_set_num_threads(nthreads);

    if (N < 2) {
        if (rank == 0) printf("No primes in [2, %lld].\n", N);
        MPI_Finalize();
        return 0;
    }

    /* ── synchronise before timing ── */
    if (rank == 0) print_timestamp("Start time");
    MPI_Barrier(MPI_COMM_WORLD);
    double t0 = MPI_Wtime();

    /* ── Phase 1: every rank computes small sieve [2, sqrt(N)] (serial) ── */
    long long sqrtN = (long long)sqrt((double)N);

    char *small = (char *)malloc((size_t)(sqrtN + 1));
    if (!small) { MPI_Abort(MPI_COMM_WORLD, 1); }
    memset(small, 1, (size_t)(sqrtN + 1));
    small[0] = 0;
    if (sqrtN >= 1) small[1] = 0;

    for (long long p = 2; p * p <= sqrtN; p++)
        if (small[p])
            for (long long j = p * p; j <= sqrtN; j += p)
                small[j] = 0;

    long long *sp  = (long long *)malloc((sqrtN + 2) * sizeof(long long));
    long long  nsp = 0;
    for (long long i = 2; i <= sqrtN; i++)
        if (small[i]) sp[nsp++] = i;
    free(small);

    /* ── Phase 2: MPI rank owns a segment; OpenMP threads sub-divide it ── */
    long long chunk    = (N - 1 + nproc - 1) / nproc;
    long long lo       = 2 + (long long)rank * chunk;
    long long hi       = lo + chunk - 1;
    if (hi > N) hi = N;
    long long seg_size = (lo <= N) ? (hi - lo + 1) : 0;

    char *seg = NULL;
    if (seg_size > 0) {
        seg = (char *)malloc((size_t)seg_size);
        if (!seg) { MPI_Abort(MPI_COMM_WORLD, 1); }
        memset(seg, 1, (size_t)seg_size);
    }

    /* each OMP thread owns a disjoint sub-segment of [lo, hi] */
    #pragma omp parallel if(seg_size > 0)
    {
        int       tid   = omp_get_thread_num();
        int       nt    = omp_get_num_threads();
        long long oseg  = (seg_size + nt - 1) / nt;
        long long o_lo  = lo + (long long)tid * oseg;
        long long o_hi  = o_lo + oseg - 1;
        if (o_hi > hi) o_hi = hi;

        if (o_lo <= hi) {
            for (long long k = 0; k < nsp; k++) {
                long long p = sp[k];
                long long s = ((o_lo + p - 1) / p) * p;
                if (s == p) s += p;
                for (long long j = s; j <= o_hi; j += p)
                    seg[j - lo] = 0;
            }
        }
    }
    free(sp);

    /* ── Phase 3: reduce count and gather display data (master thread only) ── */
    long long local_cnt = 0;
    for (long long i = 0; i < seg_size; i++) local_cnt += seg[i];

    double local_t = MPI_Wtime() - t0;
    double elapsed;
    MPI_Reduce(&local_t, &elapsed, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    long long total_cnt = 0;
    MPI_Reduce(&local_cnt, &total_cnt, 1, MPI_LONG_LONG_INT, MPI_SUM, 0, MPI_COMM_WORLD);

    /* collect local first/last SHOW primes, padded with -1 */
    long long pf[SHOW], pl[SHOW];
    int nf = 0, nl = 0;
    for (int i = 0; i < SHOW; i++) pf[i] = pl[i] = -1LL;

    if (seg_size > 0) {
        for (long long i = 0; i < seg_size && nf < SHOW; i++)
            if (seg[i]) pf[nf++] = lo + i;
        for (long long i = seg_size - 1; i >= 0 && nl < SHOW; i--)
            if (seg[i]) pl[nl++] = lo + i;
        for (int i = 0, j = nl - 1; i < j; i++, j--) {
            long long t = pl[i]; pl[i] = pl[j]; pl[j] = t;
        }
    }

    long long *af = NULL, *al = NULL;
    int *anf = NULL, *anl = NULL;
    if (rank == 0) {
        af  = (long long *)malloc(nproc * SHOW * sizeof(long long));
        al  = (long long *)malloc(nproc * SHOW * sizeof(long long));
        anf = (int *)malloc(nproc * sizeof(int));
        anl = (int *)malloc(nproc * sizeof(int));
    }

    MPI_Gather(pf,  SHOW, MPI_LONG_LONG_INT, af,  SHOW, MPI_LONG_LONG_INT, 0, MPI_COMM_WORLD);
    MPI_Gather(pl,  SHOW, MPI_LONG_LONG_INT, al,  SHOW, MPI_LONG_LONG_INT, 0, MPI_COMM_WORLD);
    MPI_Gather(&nf, 1,    MPI_INT,            anf, 1,    MPI_INT,            0, MPI_COMM_WORLD);
    MPI_Gather(&nl, 1,    MPI_INT,            anl, 1,    MPI_INT,            0, MPI_COMM_WORLD);

    if (rank == 0) {
        long long gf[SHOW], gld[SHOW];
        int ngf = 0, ngl = 0;

        for (int r = 0; r < nproc && ngf < SHOW; r++)
            for (int i = 0; i < anf[r] && ngf < SHOW; i++)
                gf[ngf++] = af[r * SHOW + i];

        for (int r = nproc - 1; r >= 0 && ngl < SHOW; r--)
            for (int i = anl[r] - 1; i >= 0 && ngl < SHOW; i--)
                gld[ngl++] = al[r * SHOW + i];
        for (int i = 0, j = ngl - 1; i < j; i++, j--) {
            long long t = gld[i]; gld[i] = gld[j]; gld[j] = t;
        }

        char label[80];
        snprintf(label, sizeof(label),
                 "Hybrid MPI+OpenMP Sieve (%d proc%s × %d thread%s = %d total)",
                 nproc,    nproc    == 1 ? "" : "s",
                 nthreads, nthreads == 1 ? "" : "s",
                 nproc * nthreads);
        print_timestamp("End time  ");
        print_results(label, N, total_cnt, elapsed, gf, ngf, gld, ngl);

        free(af); free(al); free(anf); free(anl);
    }

    free(seg);
    MPI_Finalize();
    return 0;
}
