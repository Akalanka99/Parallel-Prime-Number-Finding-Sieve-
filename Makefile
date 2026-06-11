# ============================================================
#  Parallel Prime Number Finding – Sieve of Eratosthenes
#  Targets: serial, OpenMP, MPI, Hybrid (MPI + OpenMP)
# ============================================================
#
# Platform notes
# ──────────────
# Linux / macOS (GCC + OpenMPI):
#   Works as-is.  Adjust MPICC if your installation uses
#   mpich instead of openmpi.
#
# Windows (MSYS2/MinGW-w64 + MSMPI):
#   Set CC=gcc, MPICC=mpicc (or cl for MSVC).
#   Add MSMPI include/lib paths, e.g.:
#     MSMPI_INC = "C:/Program Files (x86)/Microsoft SDKs/MPI/Include"
#     MSMPI_LIB = "C:/Program Files (x86)/Microsoft SDKs/MPI/Lib/x64"
#   Then append -I$(MSMPI_INC) to CFLAGS and
#              -L$(MSMPI_LIB) -lmsmpi to MPI_LINK.
#
# ============================================================

CC       = gcc
MPICC    = mpicc
CFLAGS   = -O2 -Wall -std=gnu99
OMP_FLAG = -fopenmp
LMATH    = -lm
SRC      = src

SERIAL   = sieve_serial
OMP_BIN  = sieve_omp
MPI_BIN  = sieve_mpi
HYB_BIN  = sieve_hybrid

# ── build targets ────────────────────────────────────────────
.PHONY: all serial omp mpi hybrid clean help compare

all: serial omp mpi hybrid

serial: $(SERIAL)
omp:    $(OMP_BIN)
mpi:    $(MPI_BIN)
hybrid: $(HYB_BIN)

$(SERIAL): $(SRC)/sieve_serial.c $(SRC)/common.h
	$(CC) $(CFLAGS) -o $@ $< $(LMATH)

$(OMP_BIN): $(SRC)/sieve_omp.c $(SRC)/common.h
	$(CC) $(CFLAGS) $(OMP_FLAG) -o $@ $< $(LMATH)

$(MPI_BIN): $(SRC)/sieve_mpi.c $(SRC)/common.h
	$(MPICC) $(CFLAGS) -o $@ $< $(LMATH)

$(HYB_BIN): $(SRC)/sieve_hybrid.c $(SRC)/common.h
	$(MPICC) $(CFLAGS) $(OMP_FLAG) -o $@ $< $(LMATH)

clean:
	rm -f $(SERIAL) $(OMP_BIN) $(MPI_BIN) $(HYB_BIN)

# ── quick-run examples ────────────────────────────────────────
#  make run_serial  N=100000000
#  make run_omp     N=100000000 T=4
#  make run_mpi     N=100000000 P=4
#  make run_hybrid  N=100000000 P=2 T=4

N ?= 10000000
P ?= 4
T ?= 4

run_serial: $(SERIAL)
	./$(SERIAL) $(N)

run_omp: $(OMP_BIN)
	./$(OMP_BIN) $(N) $(T)

run_mpi: $(MPI_BIN)
	mpirun -np $(P) ./$(MPI_BIN) $(N)

run_hybrid: $(HYB_BIN)
	mpirun -np $(P) ./$(HYB_BIN) $(N) $(T)

# run all four back-to-back for easy comparison
benchmark: all
	@echo ""; @echo "--- Serial ---"
	./$(SERIAL) $(N)
	@echo "--- OpenMP ($(T) threads) ---"
	./$(OMP_BIN) $(N) $(T)
	@echo "--- MPI ($(P) processes) ---"
	mpirun -np $(P) ./$(MPI_BIN) $(N)
	@echo "--- Hybrid ($(P) procs x $(T) threads) ---"
	mpirun -np $(P) ./$(HYB_BIN) $(N) $(T)

compare: all
	bash run_compare.sh $(N) $(P) $(T)

help:
	@echo "Targets : all serial omp mpi hybrid clean benchmark compare"
	@echo "Params  : N=<limit>  P=<mpi-procs>  T=<omp-threads>"
	@echo "Example : make compare N=100000000 P=4 T=4"
