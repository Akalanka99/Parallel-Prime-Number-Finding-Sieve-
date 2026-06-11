/*
 * sieve_omp.c  –  OpenMP parallel Sieve of Eratosthenes (cache-blocked)
 *
 * Usage:  ./sieve_omp <N> [threads]
 *   N        upper bound (inclusive)
 *   threads  number of OpenMP threads (default: OMP_NUM_THREADS)
 *
 * Algorithm:
 *   Phase 1 (serial):    sieve [2, sqrt(N)] to find all small primes.
 *   Phase 2 (parallel):  divide (sqrt(N), N] into cache-sized blocks
 *                        (BLOCK = 32 KB = typical L1 cache).  Threads
 *                        pick blocks dynamically so each block stays hot
 *                        in L1 cache while all small primes mark it.
 *                        This avoids the memory-bandwidth bottleneck of
 *                        the naive one-big-segment-per-thread approach.
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include "common.h"

/* 32 KB block fits comfortably in L1 cache on most CPUs */
#define BLOCK (1L << 15)

int main(int argc, char *argv[])
{
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <N> [threads]\n", argv[0]);
        return 1;
    }

    long long N        = atoll(argv[1]);
    int       nthreads = (argc >= 3) ? atoi(argv[2]) : omp_get_max_threads();
    omp_set_num_threads(nthreads);

    if (N < 2) { printf("No primes in [2, %lld].\n", N); return 0; }

    char *sieve = (char *)malloc((size_t)(N + 1));
    if (!sieve) { fprintf(stderr, "malloc failed\n"); return 1; }
    memset(sieve, 1, (size_t)(N + 1));
    sieve[0] = sieve[1] = 0;

    long long sqrtN = (long long)sqrt((double)N);

    print_timestamp("Start time");
    double t0 = omp_get_wtime();

    /* ── Phase 1 (serial): sieve [2, sqrtN] ── */
    for (long long p = 2; p <= sqrtN; p++) {
        if (sieve[p]) {
            for (long long j = p * p; j <= sqrtN; j += p)
                sieve[j] = 0;
        }
    }

    /* collect small primes into a compact array */
    long long *sp  = (long long *)malloc((sqrtN + 1) * sizeof(long long));
    if (!sp) { free(sieve); fprintf(stderr, "malloc failed\n"); return 1; }
    long long  nsp = 0;
    for (long long i = 2; i <= sqrtN; i++)
        if (sieve[i]) sp[nsp++] = i;

    /* ── Phase 2 (parallel, cache-blocked): sieve (sqrtN, N] ──
       Each iteration of the omp for loop owns one BLOCK-sized slice.
       schedule(dynamic,1) lets faster threads grab the next block
       immediately — good load balance without false sharing.           */
    #pragma omp parallel for schedule(dynamic, 1)
    for (long long blk_lo = sqrtN + 1; blk_lo <= N; blk_lo += BLOCK) {
        long long blk_hi = blk_lo + BLOCK - 1;
        if (blk_hi > N) blk_hi = N;

        for (long long k = 0; k < nsp; k++) {
            long long p = sp[k];
            long long s = ((blk_lo + p - 1) / p) * p;
            if (s == p) s += p;   /* skip p itself */
            for (long long j = s; j <= blk_hi; j += p)
                sieve[j] = 0;
        }
    }

    double elapsed = omp_get_wtime() - t0;
    print_timestamp("End time  ");
    free(sp);

    /* count – parallelised for large N */
    long long count = 0;
    #pragma omp parallel for reduction(+:count) schedule(static)
    for (long long i = 2; i <= N; i++) count += sieve[i];

    long long first[SHOW], last[SHOW];
    int nfirst = 0, nlast = 0;

    for (long long i = 2; i <= N && nfirst < SHOW; i++)
        if (sieve[i]) first[nfirst++] = i;
    for (long long i = N; i >= 2 && nlast < SHOW; i--)
        if (sieve[i]) last[nlast++] = i;
    for (int i = 0, j = nlast - 1; i < j; i++, j--) {
        long long t = last[i]; last[i] = last[j]; last[j] = t;
    }

    free(sieve);

    char label[64];
    snprintf(label, sizeof(label), "OpenMP Sieve cache-blocked (%d thread%s)",
             nthreads, nthreads == 1 ? "" : "s");
    print_results(label, N, count, elapsed, first, nfirst, last, nlast);
    return 0;
}
