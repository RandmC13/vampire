#!/bin/bash
#------------------------------------------------------------------------------
#
#   This file is part of the VAMPIRE open source package under the
#   Free BSD licence (see licence file for details).
#
#------------------------------------------------------------------------------
# Submits the validation of one commit on Viking:
#
#   validate     physics validation suite (run_gpu_suite.sh: DP and SP, statistics
#                on GPU and CPU, CPU code path) on one A40 (gpu) and one H100 (gpuplus)
#   mgpu-check   multi-GPU check (mgpu_check.sh) on 1, 2, 3 and 6 A40 GPUs and on
#                1 and 2 H100 GPUs, without the scaling runs
#
# Usage (from the vampire checkout on a Viking login node):
#   test/viking/validate-submit.sh [commit]      (default: e65d112c)
# Environment: WORK (default ~/scratch/vampire-benchmarks/validation), CUDA_MODULE,
# PY_MODULE (validate.job), NODES, MODULES (mgpu-submit.sh).
# Results: $WORK/validation/<partition>/gpu-suite-*.tar.gz and
#          $WORK/mgpu/check/<partition>/mgpu-check-*.tar.gz
#------------------------------------------------------------------------------
set -eu
cd "$(dirname "$0")"
if grep -l VIKING_ACCOUNT validate.job mgpu-check.job; then
   echo "Replace the VIKING_ACCOUNT placeholder in the files above with your project account first."
   exit 1
fi

export REPO=$(git rev-parse --show-toplevel)
export WORK=${WORK:-$HOME/scratch/vampire-benchmarks/validation}
commit=$(git rev-parse ${1:-e65d112c})
mkdir -p $WORK/logs
echo "after $commit" > $WORK/commits.txt
rm -rf $WORK/src-after; mkdir -p $WORK/src-after
git -C $REPO archive $commit | tar -x -C $WORK/src-after
echo "commit $commit"

for partition in gpu gpuplus; do
   sbatch --parsable --export=ALL,REPO=$REPO,WORK=$WORK --partition=$partition \
          --output=$WORK/logs/%x-$partition-%j.log validate.job
done
CHECK_ONLY=1 ./mgpu-submit.sh $commit
