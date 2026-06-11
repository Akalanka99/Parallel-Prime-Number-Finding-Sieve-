#!/bin/bash
# ============================================================
#  run_compare.sh  –  Run all 4 sieve versions and print a
#                     side-by-side performance comparison table
#
#  Usage:  bash run_compare.sh [N] [P] [T]
#    N  upper bound          (default: 100000000)
#    P  MPI processes        (default: 4)
#    T  OpenMP threads       (default: 4)
# ============================================================

N=${1:-100000000}
P=${2:-4}
T=${3:-4}

# mpirun flag needed when running as root inside WSL
MPIFLAGS="--allow-run-as-root"

SEP="━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━"

echo ""
echo "$SEP"
echo "  Parallel Prime Sieve  –  N = $N"
echo "$SEP"

# ── helper: extract "Time (seconds) : X" from captured output ──
extract_time() { echo "$1" | grep "Time (seconds)" | awk '{print $NF}'; }
extract_count() { echo "$1" | grep "Primes found"  | awk '{print $NF}'; }

# ── run each version, print its output, save its time ──

echo ""
echo "▶  Running Serial..."
serial_out=$(./sieve_serial "$N" 2>&1)
echo "$serial_out"
T_serial=$(extract_time "$serial_out")
C_serial=$(extract_count "$serial_out")

echo ""
echo "▶  Running OpenMP  ($T threads)..."
omp_out=$(./sieve_omp "$N" "$T" 2>&1)
echo "$omp_out"
T_omp=$(extract_time "$omp_out")
C_omp=$(extract_count "$omp_out")

echo ""
echo "▶  Running MPI  ($P processes)..."
mpi_out=$(mpirun $MPIFLAGS -np "$P" ./sieve_mpi "$N" 2>&1)
echo "$mpi_out"
T_mpi=$(extract_time "$mpi_out")
C_mpi=$(extract_count "$mpi_out")

echo ""
echo "▶  Running Hybrid  ($P processes × $T threads)..."
hyb_out=$(mpirun $MPIFLAGS -np "$P" ./sieve_hybrid "$N" "$T" 2>&1)
echo "$hyb_out"
T_hyb=$(extract_time "$hyb_out")
C_hyb=$(extract_count "$hyb_out")

# ── compute speedups (serial / version) ──
calc() { awk "BEGIN { printf \"%.4f\", $1 }"; }

SP_serial="1.0000"
SP_omp=$(calc "$T_serial / $T_omp")
SP_mpi=$(calc "$T_serial / $T_mpi")
SP_hyb=$(calc "$T_serial / $T_hyb")

EFF_omp=$(awk "BEGIN { printf \"%.1f%%\", ($T_serial / $T_omp) / $T * 100 }")
EFF_mpi=$(awk "BEGIN { printf \"%.1f%%\", ($T_serial / $T_mpi) / $P * 100 }")
EFF_hyb=$(awk "BEGIN { printf \"%.1f%%\", ($T_serial / $T_hyb) / ($P * $T) * 100 }")

# ── print comparison table ──
echo ""
echo "$SEP"
echo "  PERFORMANCE COMPARISON TABLE"
echo "$SEP"
printf "%-26s %-14s %-12s %-10s %-12s\n" \
       "Version" "Procs/Threads" "Time (s)" "Speedup" "Efficiency"
echo "──────────────────────────────────────────────────────────────────"
printf "%-26s %-14s %-12s %-10s %-12s\n" \
       "Serial"  "1" "$T_serial" "${SP_serial}x" "100.0%"
printf "%-26s %-14s %-12s %-10s %-12s\n" \
       "OpenMP ($T threads)"  "${T}t" "$T_omp" "${SP_omp}x" "$EFF_omp"
printf "%-26s %-14s %-12s %-10s %-12s\n" \
       "MPI ($P procs)"  "${P}p" "$T_mpi" "${SP_mpi}x" "$EFF_mpi"
printf "%-26s %-14s %-12s %-10s %-12s\n" \
       "Hybrid (${P}p x ${T}t)" "${P}p x ${T}t" "$T_hyb" "${SP_hyb}x" "$EFF_hyb"
echo "──────────────────────────────────────────────────────────────────"
echo ""

# ── correctness check: all versions must agree on prime count ──
echo -n "  Correctness check (prime counts): "
if [ "$C_serial" = "$C_omp" ] && [ "$C_serial" = "$C_mpi" ] && [ "$C_serial" = "$C_hyb" ]; then
    echo "PASS  (all = $C_serial)"
else
    echo "FAIL"
    echo "    Serial=$C_serial  OMP=$C_omp  MPI=$C_mpi  Hybrid=$C_hyb"
fi
echo ""
echo "$SEP"
