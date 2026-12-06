#!/bin/bash

set -e

source /global/common/software/desi/desi_environment.sh main
module load LSS/main
source /global/common/software/desi/users/adematti/cosmodesi_environment.sh main
#export LSSCODE=$HOME ; do this before script, e.g., export LSSCODE=$HOME/LSScode for desica
#PYTHONPATH=$PYTHONPATH:$LSS/LSS/py


verspec=loa-v1
survey=DA2
version=v2.5
#LSS=$HOME/LSScode
#PYTHONPATH=$LSS/LSS/py:$PYTHONPATH
scriptdir=$HOME/LSScode/LSS/scripts
#srun -N 1 -C cpu -t 02:00:00 --qos interactive --account desi python $scriptdir/validation/validation_sky.py --tracers allda2 --version $version --weight_col WEIGHT_SYS --survey $survey --verspec $verspec 

#srun -N 1 -C cpu -t 02:00:00 --qos interactive --account desi python $scriptdir/validation/validation_focal.py --survey $survey --verspec $verspec --version $version 

#srun -N 1 -C cpu -t 02:00:00 --qos interactive --account desi python $scriptdir/validation/validation_improp_clus.py --survey $survey --verspec $verspec --version $version 

srun -N 1 -C cpu -t 02:00:00 --qos interactive --account desi python $scriptdir/validation/validation_tsnr_zbin.py --survey $survey --verspec $verspec --version $version 