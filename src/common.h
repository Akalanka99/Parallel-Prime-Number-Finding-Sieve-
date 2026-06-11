#ifndef COMMON_H
#define COMMON_H

#include <stdio.h>
#include <time.h>

/* print current wall-clock time as  [HH:MM:SS] */
static inline void print_timestamp(const char *label)
{
    time_t now = time(NULL);
    struct tm *tm_info = localtime(&now);
    char buf[16];
    strftime(buf, sizeof(buf), "%H:%M:%S", tm_info);
    printf("%s : %s\n", label, buf);
    fflush(stdout);
}

/* ---------- cross-platform wall-clock timer ---------- */
#ifdef _WIN32
  #include <windows.h>
  static inline double wtime(void) {
      LARGE_INTEGER f, c;
      QueryPerformanceFrequency(&f);
      QueryPerformanceCounter(&c);
      return (double)c.QuadPart / (double)f.QuadPart;
  }
#else
  #include <time.h>
  static inline double wtime(void) {
      struct timespec t;
      clock_gettime(CLOCK_MONOTONIC, &t);
      return (double)t.tv_sec + (double)t.tv_nsec * 1.0e-9;
  }
#endif

/* number of boundary primes to display */
#define SHOW 10

/* print standard result block */
static inline void print_results(const char *label, long long N,
                                  long long count, double elapsed,
                                  long long *first, int nfirst,
                                  long long *last,  int nlast)
{
    printf("\n=== %s ===\n", label);
    printf("  N              : %lld\n", N);
    printf("  Primes found   : %lld\n", count);
    printf("  Time (seconds) : %.6f\n", elapsed);
    printf("  First %2d primes:", nfirst);
    for (int i = 0; i < nfirst; i++) printf(" %lld", first[i]);
    printf("\n  Last  %2d primes:", nlast);
    for (int i = 0; i < nlast;  i++) printf(" %lld", last[i]);
    printf("\n\n");
}

#endif /* COMMON_H */
