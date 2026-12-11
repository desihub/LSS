#!/bin/bash
#SBATCH -J perfiber_lrgveto
#SBATCH -N 1
#SBATCH -C cpu
#SBATCH -A desi
#SBATCH -q regular
#SBATCH -t 00:45:00
#SBATCH -o %x.o%j
#SBATCH -e %x.e%j
# Krolewski per-fiber test with LRG imaging veto (lrg_mask==0), nevis-v2.
# Usage: sbatch run_perfiber_lrgveto.sbatch [TRACERS]   (default: LRG)
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
python3 perfiber.py ${@:-LRG} --lrgveto > log_lrgveto.txt 2>&1
