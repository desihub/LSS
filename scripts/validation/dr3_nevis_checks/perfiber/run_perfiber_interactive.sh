#!/bin/bash
# Run the Krolewski per-fiber chain on a Perlmutter interactive CPU node, resumable.
#   ./run_perfiber_interactive.sh [TRACERS...] [--lrgveto]       default tracers: LRG
# Re-running the same command resumes: finished tracers are skipped, and a
# tracer with an obs_*.fits checkpoint restarts after the datcomb read.
# Uses the desi allocation (interactive QOS, up to 4 h; here 1 h).
cd "$(dirname "$0")"
ARGS=("$@"); [ ${#ARGS[@]} -eq 0 ] && ARGS=(LRG)
salloc -N 1 -C cpu -q interactive -t 01:00:00 -A desi \
    srun -n 1 python3 perfiber.py "${ARGS[@]}" --resume 2>&1 | grep --line-buffered -v "number with" | tee -a log_interactive.txt
