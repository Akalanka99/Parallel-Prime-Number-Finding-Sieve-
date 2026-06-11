/*
 * sieve_mpi.c  –  MPI distributed Sieve of Eratosthenes
 *
 * Usage:  mpirun -np <P> ./sieve_mpi <N>
 *   P  number of MPI processes
 *   N  upper bound (inclusive)
 *
 * Algorithm (distributed segmented sieve):
 *   Phase 1: Every rank independently sieves [2, sqrt(N)] – cheap (< 32 KB
 *            for N ≤ 10^9) and avoids broadcast overhead.
 *   Phase 2: [2, N] is divided into P consecutive segments, one per rank.
 *            Each rank marks composites in its segment using the small primes
 *            from Phase 1.  No inter-process communication needed during sieving.
 *   Phase 3: MPI_Reduce collects the total prime count; MPI_Gather collects the
 *            first/last SHOW primes from each rank so rank 0 can display them.
 *
 * Timing uses MPI_Wtime() and reports the maximum across all ranks (wall-clock).
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <mpi.h>
#include "common.h"

int main(int argc, char *argv[])
{
    MPI_Init(&argc, &argv);

    int rank, nproc;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nproc);

    if (argc < 2) {
        if (rank == 0)
            fprintf(stderr, "Usage: mpirun -np P %s <N>\n", argv[0]);
        MPI_Finalize();
        return 1;
    }

    long long N = atoll(argv[1]);
    if (N < 2) {
        if (rank == 0) printf("No primes in [2, %lld].\n", N);
        MPI_Finalize();
        return 0;
    }

    /* ── synchronise before timing ── */
    if (rank == 0) print_timestamp("Start time");
    MPI_Barrier(MPI_COMM_WORLD);
    double t0 = MPI_Wtime();

    /* ── Phase 1: small sieve [2, sqrt(N)] on every rank ── */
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

    /* ── Phase 2: each rank sieves its segment of [2, N] ── */
    long long chunk    = (N - 1 + nproc - 1) / nproc;  /* ceiling */
    long long lo       = 2 + (long long)rank * chunk;
    long long hi       = lo + chunk - 1;
    if (hi > N) hi = N;
    long long seg_size = (lo <= N) ? (hi - lo + 1) : 0;

    char *seg = NULL;
    if (seg_size > 0) {
        seg = (char *)malloc((size_t)seg_size);
        if (!seg) { MPI_Abort(MPI_COMM_WORLD, 1); }
        memset(seg, 1, (size_t)seg_size);

        for (long long k = 0; k < nsp; k++) {
            long long p = sp[k];
            long long s = ((lo + p - 1) / p) * p;
            if (s == p) s += p;   /* do not mark p itself composite */
            for (long long j = s; j <= hi; j += p)
                seg[j - lo] = 0;
        }
    }
    free(sp);

    /* ── Phase 3: reduce count and gather display data ── */
    long long local_cnt = 0;
    for (long long i = 0; i < seg_size; i++) local_cnt += seg[i];

    double local_t = MPI_Wtime() - t0;
    double elapsed;
    MPI_Reduce(&local_t, &elapsed, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    long long total_cnt = 0;
    MPI_Reduce(&local_cnt, &total_cnt, 1, MPI_LONG_LONG_INT, MPI_SUM, 0, MPI_COMM_WORLD);

    /* collect local first/last SHOW primes (ascending), pad with -1 */
    long long pf[SHOW], pl[SHOW];
    int nf = 0, nl = 0;
    for (int i = 0; i < SHOW; i++) pf[i] = pl[i] = -1LL;

    if (seg_size > 0) {
        for (long long i = 0; i < seg_size && nf < SHOW; i++)
            if (seg[i]) pf[nf++] = lo + i;
        for (long long i = seg_size - 1; i >= 0 && nl < SHOW; i--)
            if (seg[i]) pl[nl++] = lo + i;
        /* pl is descending; reverse to ascending */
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

        /* globally first: scan ranks 0 → nproc-1 */
        for (int r = 0; r < nproc && ngf < SHOW; r++)
            for (int i = 0; i < anf[r] && ngf < SHOW; i++)
                gf[ngf++] = af[r * SHOW + i];

        /* globally last (descending first): scan ranks nproc-1 → 0,
           picking from the high end of each rank's ascending array   */
        for (int r = nproc - 1; r >= 0 && ngl < SHOW; r--)
            for (int i = anl[r] - 1; i >= 0 && ngl < SHOW; i--)
                gld[ngl++] = al[r * SHOW + i];

        /* gld is descending; reverse for ascending display */
        for (int i = 0, j = ngl - 1; i < j; i++, j--) {
            long long t = gld[i]; gld[i] = gld[j]; gld[j] = t;
        }

        char label[64];
        snprintf(label, sizeof(label), "MPI Sieve (%d process%s)",
                 nproc, nproc == 1 ? "" : "es");
        print_timestamp("End time  ");
        print_results(label, N, total_cnt, elapsed, gf, ngf, gld, ngl);

        free(af); free(al); free(anf); free(anl);
    }

    free(seg);
    MPI_Finalize();
    return 0;
}
