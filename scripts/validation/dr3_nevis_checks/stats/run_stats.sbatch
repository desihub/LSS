#!/bin/bash
#SBATCH -J nevis_stats
#SBATCH -N 1
#SBATCH -C cpu
#SBATCH -A desi
#SBATCH -q debug
#SBATCH -t 00:30:00
#SBATCH -o %x.o%j
#SBATCH -e %x.e%j
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
python3 nevis_stats.py dark1b > log_dark1b.txt 2>&1 &
python3 nevis_stats.py dark   > log_dark.txt 2>&1 &
python3 nevis_stats.py bright > log_bright.txt 2>&1 &
wait
