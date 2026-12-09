#!/bin/bash
#------------------------------------------------------------------------------
#
#   This file is part of the VAMPIRE open source package under the
#   Free BSD licence (see licence file for details).
#
#------------------------------------------------------------------------------
# Submits the single-GPU optimisation ladder on Viking: the commits that add
# one single-GPU technique each, timed with hamr-perf on A40 (gpu) and H100
# (gpuplus), double and single precision, 3 repeats, all versions in one array
# so that they run under similar node conditions (48 runs per partition).
#
#   original   02d2cb81  CUDA code before the performance work
#   gpu-stats  3b813127  magnetisation statistics reduced on the GPU
#   fused      b0af25b9  fused exchange and anisotropy kernel
#   sp-noise   91a8acdf  single-precision thermal noise, head field in the
#                        temperature kernel
#
# Usage (from the vampire checkout on Viking): test/viking/ladder-submit.sh
# Environment: WORK (default ~/scratch/vampire-benchmarks/ladder), CUDA_MODULE.
# Collect with: WORK=~/scratch/vampire-benchmarks/ladder test/viking/collect.sh
#------------------------------------------------------------------------------
set -eu
cd "$(dirname "$0")"
if grep -l VIKING_ACCOUNT build.job bench.job; then
   echo "Replace the VIKING_ACCOUNT placeholder in the files above with your project account first."
   exit 1
fi

export REPO=$(git rev-parse --show-toplevel)
export WORK=${WORK:-$HOME/scratch/vampire-benchmarks/ladder}
export CASES=hamr-perf
mkdir -p $WORK/logs
for v in original:02d2cb81 gpu-stats:3b813127 fused:b0af25b9 sp-noise:91a8acdf; do
   echo "${v%%:*} $(git rev-parse ${v#*:})"
done > $WORK/commits.txt
cat $WORK/commits.txt

# eight builds (four commits, two precisions) take longer than the default hour
build=$(sbatch --parsable --output=$WORK/logs/%x-%j.log --time=0-03:00:00 build.job)
for partition in gpu gpuplus; do
   sbatch --parsable --output=$WORK/logs/%x-$partition-%A_%a.log \
          --dependency=afterok:$build --partition=$partition --array=0-23 bench.job
done
echo "Submitted. Monitor with: squeue --me    Collect with: WORK=$WORK test/viking/collect.sh"
