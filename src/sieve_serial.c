/*
 * sieve_serial.c  –  Serial Sieve of Eratosthenes
 *
 * Usage:  ./sieve_serial <N>
 *   N  upper bound (inclusive); finds all primes in [2, N]
 *
 * Algorithm:
 *   Standard sieve: for each prime p <= sqrt(N), cross off multiples of p
 *   starting from p^2.  Time complexity O(N log log N), space O(N).
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "common.h"

int main(int argc, char *argv[])
{
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <N>\n", argv[0]);
        return 1;
    }

    long long N = atoll(argv[1]);
    if (N < 2) {
        printf("No primes in [2, %lld].\n", N);
        return 0;
    }

    /* allocate sieve: sieve[i] == 1  means i is prime */
    char *sieve = (char *)malloc((size_t)(N + 1));
    if (!sieve) {
        fprintf(stderr, "malloc failed: need ~%lld MB\n", (N + 1) >> 20);
        return 1;
    }
    memset(sieve, 1, (size_t)(N + 1));
    sieve[0] = sieve[1] = 0;

    print_timestamp("Start time");
    double t0 = wtime();

    long long sqrtN = (long long)sqrt((double)N);
    for (long long p = 2; p <= sqrtN; p++) {
        if (sieve[p]) {
            for (long long j = p * p; j <= N; j += p)
                sieve[j] = 0;
        }
    }

    double elapsed = wtime() - t0;

    /* count primes and collect boundary samples */
    long long count  = 0;
    long long first[SHOW], last[SHOW];
    int nfirst = 0, nlast = 0;

    for (long long i = 2; i <= N; i++) count += sieve[i];

    for (long long i = 2; i <= N && nfirst < SHOW; i++)
        if (sieve[i]) first[nfirst++] = i;

    for (long long i = N; i >= 2 && nlast < SHOW; i--)
        if (sieve[i]) last[nlast++] = i;

    /* last[] collected in descending order; reverse to ascending */
    for (int i = 0, j = nlast - 1; i < j; i++, j--) {
        long long t = last[i]; last[i] = last[j]; last[j] = t;
    }

    print_timestamp("End time  ");
    free(sieve);
    print_results("Serial Sieve of Eratosthenes", N, count, elapsed,
                  first, nfirst, last, nlast);
    return 0;
}
