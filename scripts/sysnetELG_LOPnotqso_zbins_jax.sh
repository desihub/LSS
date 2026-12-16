#!/bin/bash
# bash $LSSCODE/LSS/scripts/Y3_sysnetELG_zbins_test.sh v2 ELG y
# bash $LSSCODE/LSS/scripts/Y3_sysnetELG_zbins_test.sh v2 ELG_LOP y
source /global/common/software/desi/users/adematti/cosmodesi_environment.sh main
export OMP_NUM_THREADS=2
PYTHONPATH=$PYTHONPATH:$LSSCODE/py

version=$1
type=$2
BASEDIR=$3
tracer=$type

echo $tracer
echo $notqso

# Some NN parameters for North
LR_N=0.009    # learning rate
NBATCH_N=256  # Powers of 2
NCHAIN_N=5    # chains
NEPOCH_N=100  # number of epochs
NNS_N=(3 10)  # NN structure (# layers, # units)

# Some NN parameters for South
LR_S=0.007    # learning rate
NBATCH_S=1024 # Powers of 2
NCHAIN_S=5    # chains
NEPOCH_S=100  # number of epochs
NNS_S=(4 20)  # NN structure (# layers, # units)

#LSSBASE=/global/cfs/cdirs/desi/survey/catalogs/
#BASEDIR=$LSSBASE/$survey/LSS/$verspec/LSScats/
echo $BASEDIR

# Flags and directories used by SYSNet 
sysnet_app=$LSSCODE/py/LSS/imaging/sysnet_app_mpi.py
sysnet_dir=$BASEDIR/$version/sysnet/
srun_flags="--exact --network=no_vni -c 2 --mem=75G --cpu-bind=cores"
lrfinder_flags="--backend jax -ax all --model dnnp --loss pnll -fl"
train_flags="--backend jax -ax all --model dnnp --loss pnll --eta_min 0.00001 -k"
north_flags="-lr $LR_N -bs $NBATCH_N --nn_structure ${NNS_N[@]} -ne $NEPOCH_N -nc $NCHAIN_N"
south_flags="-lr $LR_S -bs $NBATCH_S --nn_structure ${NNS_S[@]} -ne $NEPOCH_S -nc $NCHAIN_S"

#check files exist
if [ ! -f $sysnet_dir/prep_${tracer}0.8_1.1_N.fits ]; then
    echo "Error: $sysnet_dir/prep_${tracer}0.8_1.1_N.fits does not exist."
    exit 1
fi

if [ ! -f $sysnet_dir/prep_${tracer}1.1_1.6_N.fits ]; then
    echo "Error: $sysnet_dir/prep_${tracer}1.1_1.6_N.fits does not exist."
    exit 1
fi

if [ ! -f $sysnet_dir/prep_${tracer}0.8_1.1_S.fits ]; then
    echo "Error: $sysnet_dir/prep_${tracer}0.8_1.1_S.fits does not exist."
    exit 1
fi

if [ ! -f $sysnet_dir/prep_${tracer}1.1_1.6_S.fits ]; then
    echo "Error: $sysnet_dir/prep_${tracer}1.1_1.6_S.fits does not exist."
    exit 1
fi

# Learning-rate finders: four concurrent one-task steps.
# $! records each background srun's PID so wait can check that pair's exit status.
srun -N 1 -n 1 -t 5 $srun_flags python "$sysnet_app" $lrfinder_flags $north_flags -i "$sysnet_dir/prep_${tracer}0.8_1.1_N.fits" -o "$sysnet_dir/${tracer}0.8_1.1_N" & lr_n08=$!
srun -N 1 -n 1 -t 5 $srun_flags python "$sysnet_app" $lrfinder_flags $north_flags -i "$sysnet_dir/prep_${tracer}1.1_1.6_N.fits" -o "$sysnet_dir/${tracer}1.1_1.6_N" & lr_n11=$!
srun -N 1 -n 1 -t 5 $srun_flags python "$sysnet_app" $lrfinder_flags $south_flags -i "$sysnet_dir/prep_${tracer}0.8_1.1_S.fits" -o "$sysnet_dir/${tracer}0.8_1.1_S" & lr_s08=$!
srun -N 1 -n 1 -t 5 $srun_flags python "$sysnet_app" $lrfinder_flags $south_flags -i "$sysnet_dir/prep_${tracer}1.1_1.6_S.fits" -o "$sysnet_dir/${tracer}1.1_1.6_S" & lr_s11=$!

finder_failed=0
wait "$lr_n08" || { echo "Finder failed: N 0.8_1.1" >&2; finder_failed=1; }
wait "$lr_n11" || { echo "Finder failed: N 1.1_1.6" >&2; finder_failed=1; }
wait "$lr_s08" || { echo "Finder failed: S 0.8_1.1" >&2; finder_failed=1; }
wait "$lr_s11" || { echo "Finder failed: S 1.1_1.6" >&2; finder_failed=1; }
(( finder_failed == 0 )) || exit 1

# Training: four concurrent 25-rank steps.
srun -N 1 -n 25 -t 10 $srun_flags python "$sysnet_app" $train_flags $north_flags -i "$sysnet_dir/prep_${tracer}0.8_1.1_N.fits" -o "$sysnet_dir/${tracer}0.8_1.1_N" & train_n08=$!
srun -N 1 -n 25 -t 10 $srun_flags python "$sysnet_app" $train_flags $north_flags -i "$sysnet_dir/prep_${tracer}1.1_1.6_N.fits" -o "$sysnet_dir/${tracer}1.1_1.6_N" & train_n11=$!
srun -N 1 -n 25 -t 10 $srun_flags python "$sysnet_app" $train_flags $south_flags -i "$sysnet_dir/prep_${tracer}0.8_1.1_S.fits" -o "$sysnet_dir/${tracer}0.8_1.1_S" & train_s08=$!
srun -N 1 -n 25 -t 10 $srun_flags python "$sysnet_app" $train_flags $south_flags -i "$sysnet_dir/prep_${tracer}1.1_1.6_S.fits" -o "$sysnet_dir/${tracer}1.1_1.6_S" & train_s11=$!

train_failed=0
wait "$train_n08" || { echo "Training failed: N 0.8_1.1" >&2; train_failed=1; }
wait "$train_n11" || { echo "Training failed: N 1.1_1.6" >&2; train_failed=1; }
wait "$train_s08" || { echo "Training failed: S 0.8_1.1" >&2; train_failed=1; }
wait "$train_s11" || { echo "Training failed: S 1.1_1.6" >&2; train_failed=1; }
(( train_failed == 0 )) || exit 1
