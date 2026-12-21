#!/bin/bash

#pipeline for all, intended for DA2 v2.5

set -e

source /global/common/software/desi/desi_environment.sh main
module load LSS/main
source /global/common/software/desi/users/adematti/cosmodesi_environment.sh main
#export LSSCODE=$HOME ; do this before script, e.g., export LSSCODE=$HOME/LSScode for desica
#PYTHONPATH=$PYTHONPATH:$LSS/LSS/py

verspec=loa-v1
survey=DA2
#LSS=$HOME/LSScode

#clustering catalogs
#10 minutes

#srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python $LSS/scripts/main/mkCat_main.py --type ELG_VLO --notqso y  --fulld n --survey $survey --verspec $verspec --clusd y --clusran y --splitGC y --nz y --par y  --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1 --compmd altmtl --addNtileweight2full y --extra_clus_dir PIP/

#srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python $LSS/scripts/main/mkCat_main.py --type ELG_LOP --notqso y  --fulld n --survey $survey --verspec $verspec --clusd y --clusran y --splitGC y --nz y --par y  --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1 --compmd altmtl --addNtileweight2full y --extra_clus_dir PIP/

#srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python $LSS/scripts/main/mkCat_main.py --type LRG  --fulld n --survey $survey --verspec $verspec --clusd y --clusran y --splitGC y --nz y --par y  --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1 --compmd altmtl --addNtileweight2full y --extra_clus_dir PIP/

#srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python $LSS/scripts/main/mkCat_main.py --type QSO  --fulld n --survey $survey --verspec $verspec --clusd y --clusran y --splitGC y --nz y --par y  --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1 --compmd altmtl --addNtileweight2full y --extra_clus_dir PIP/

srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python $LSS/scripts/main/mkCat_main.py --type BGS_BRIGHT  --fulld n --survey $survey --verspec $verspec  --clusd y --clusran y --splitGC y --nz y --par y  --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1  --addNtileweight2full y --extra_clus_dir PIP/ --maxr 1 --compmd altmtl

srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python $LSS/scripts/main/mkCat_main.py --type BGS_FAINT  --fulld n --survey $survey --verspec $verspec  --clusd y --clusran y --splitGC y --nz y --par y  --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1  --addNtileweight2full y --extra_clus_dir PIP/ --maxr 1 --compmd altmtl

srun -N 1 -C cpu -t 01:00:00 --qos interactive --account desi python scripts/mkCat_subsamp.py --input_tracer BGS_BRIGHT --ccut -21.35 --version $1 --survey $survey --verspec $verspec --outdir /global/cfs/cdirs/desi/survey/catalogs/$survey/LSS/$verspec/LSScats/$1/PIP/  --compmd altmtl --mkfulldat y --clusd y --clusran y --splitGC y --nz y --imsys_clus y --imsys_clus_ran y --nran4imsys 10 

srun -N 1 -C cpu -t 01:00:00 --qos interactive --account desi python scripts/mkCat_subsamp.py --input_tracer BGS_FAINT --ccut -21.35 --version $1 --survey $survey --verspec $verspec --outdir /global/cfs/cdirs/desi/survey/catalogs/$survey/LSS/$verspec/LSScats/$1/PIP/  --compmd altmtl --mkfulldat y --clusd y --clusran y --splitGC y --nz y --imsys_clus y --imsys_clus_ran y --nran4imsys 10 --imsys_zbin hi

srun -N 1 -C cpu -t 01:00:00 --qos interactive --account desi python scripts/mkCat_subsamp.py --input_tracer BGS_BRIGHT --ccut -20.7 --version $1 --survey $survey --verspec $verspec --outdir /global/cfs/cdirs/desi/survey/catalogs/$survey/LSS/$verspec/LSScats/$1/PIP/  --compmd altmtl --mkfulldat y --clusd y --clusran y --splitGC y --nz y --imsys_clus y --imsys_clus_ran y --nran4imsys 10 

#srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python scripts/addsys2clus.py --type QSO --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1 --survey $survey --extra_clus_dir PIP --verspec $verspec --doimlin y --imsys_zbin split --replace_syscol 

#srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python scripts/addsys2clus.py --type LRG --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1 --survey $survey --extra_clus_dir PIP --verspec $verspec --doimlin y --imsys_zbin fine --replace_syscol 

#fix nonKP QSO imsys

#srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python scripts/addsys2clus.py --type QSO_zcmb --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1 --survey $survey --extra_clus_dir nonKP --verspec $verspec --doimlin y --imsys_zbin split --replace_syscol 

#srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python scripts/addsys2clus.py --type QSO --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1 --survey $survey --extra_clus_dir nonKP --verspec $verspec --doimlin y --imsys_zbin split --replace_syscol 


#zcmb

#10 minutes
#srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python $LSS/LSS/scripts/main/mkCat_main.py --type ELG_VLO --notqso y  --fulld n --survey $survey --verspec $verspec --clusd y --clusran y --splitGC y --nz y --par y  --basedir /global/cfs/cdirs/desi/survey/catalogs/ --version $1 --extra_clus_dir 'nonKP/' --zcmb y


