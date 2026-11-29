# GPU benchmarks on Viking (University of York)

Slurm scripts that time the CUDA version of two commits ("before" and "after") on the
A40 (`gpu`) and H100 (`gpuplus`) partitions, profile `hamr-perf` on both GPUs, and record
the software available on the GPU nodes.

1. Replace the Slurm account placeholder with your project code:

       sed -i 's/VIKING_ACCOUNT/<project-code>/' test/viking/*.job

2. Submit (default: before = `02d2cb81`, after = `HEAD`):

       test/viking/submit.sh [before-commit] [after-commit]

3. When all jobs have finished, collect the results into one archive:

       test/viking/collect.sh

Benchmark runs are the validation cases `hamr-perf` and `thermal-perf` (~168k atoms), plus
`thermal-perf` with lateral sizes of 5, 10, 20 and 100 nm (about 3.8k to 1.36M atoms), each
in double and single precision with 3 repeats. `bench.csv` lists, per run, the wall time and
the simulation time reported by vampire (which excludes system generation).

After `submit.sh` has run (it exports the sources), two further jobs can be submitted from the
checkout with `REPO` and `WORK` exported (`export REPO=$PWD WORK=~/scratch/vampire-benchmarks`):

    # physics validation suite on each GPU type (under an hour each)
    sbatch --partition=gpu     --output=$WORK/logs/%x-gpu-%j.log     test/viking/validate.job
    sbatch --partition=gpuplus --output=$WORK/logs/%x-gpuplus-%j.log test/viking/validate.job
    # GPU interconnect and copy bandwidth of a full node
    sbatch --partition=gpu     --gres=gpu:3 --output=$WORK/logs/%x-gpu-%j.log     test/viking/topology.job
    sbatch --partition=gpuplus --gres=gpu:2 --output=$WORK/logs/%x-gpuplus-%j.log test/viking/topology.job

Everything is written to `$WORK` (default `~/scratch/vampire-benchmarks`). The CUDA module
can be chosen with `CUDA_MODULE` (default: the module system's default `CUDA`).

## Multi-GPU version

The multi-GPU version (`make cuda-multigpu`, one MPI rank per GPU) is checked and timed with

    test/viking/mgpu-submit.sh [commit]      # default: HEAD
    test/viking/mgpu-collect.sh              # when all jobs have finished

which submits, on two A40 nodes (6 GPUs; `NODES` changes the number of nodes) and one H100
node (2 GPUs):

- `mgpu-check.job`: `developers/test/validation/mgpu_check.sh` on 1, 2, one node's and all GPUs
  (bit-identical spins on any number of GPUs, comparison with the CPU versions)
- `mgpu-scaling.job` (after the check succeeded): strong scaling of `hamr-perf` and
  `thermal-perf` at 100 x 100 and 200 x 200 nm, and weak scaling of `thermal-perf` at
  100 x 100 nm per GPU, in double and single precision, on 1 GPU up to all GPUs, including 2
  GPUs on two nodes. Results in `$WORK/mgpu/scaling/<partition>.csv`, with the time each run
  spent on halo exchange and the part of it the GPU waited for, i.e. not hidden behind the
  core-atom fields (reported by vampire for every rank).

Ranks are started by `mgpu-launch.sh`, which gives every rank one GPU and binds it to the
CPU cores and memory of that GPU's NUMA node. Modules default to `CUDA/12.9.0`,
`OpenMPI/4.1.5-GCC-12.3.0` and `SciPy-bundle/2023.07-gfbf-2023a`; override with `MODULES`.

## HAMR chain at production size

`h3/` holds the three stages of a HAMR simulation (200 x 60 x 20 nm granular FePt film with a
sensor layer, about 9M atoms): a Monte Carlo relaxation, the HAMR write and a one step dipole
read-back, each restarted from the checkpoint of the previous stage.

    test/viking/h3-submit.sh --dry-run       # first: the whole chain on a small system
    test/viking/h3-collect.sh                # check the archive, then delete $WORK/h3
    test/viking/h3-submit.sh                 # the full chain and its benchmarks
    test/viking/h3-collect.sh

submits the relaxation on 10 CPU nodes (CPU MPI version), then the complete write in single
precision on 6 A40 GPUs (multi-GPU version, `gpu:skip-non-magnetic-atoms`), the read-back on 10
CPU nodes, and benchmarks of the write: restarted from the relaxed state and stopped after 5
minutes of simulation, on 1, 2, 3 and 6 A40 and 1 and 2 H100 GPUs (double and single precision,
with and without skipping the non-magnetic atoms) and with the CPU MPI version on 1, 4 and 10
nodes. `$WORK/h3/bench/bench.csv` lists for each run the set-up time, the time steps per
second, the hours the whole write (4.29M steps) would take, and the peak host and GPU memory
per rank. Every stage after the relaxation loads a checkpoint written on another number of
processes.

All files go to `$WORK/h3`, which must not be on the file system of the home directory (the
complete write saves about 90 GB of spin snapshots); the scripts stop otherwise.
`h3-collect.sh` packs everything except the checkpoints and the spin snapshots other than the
last one of the write.

`h3-profile.job` (submitted by hand once the relaxation has finished, see its header) profiles
the write on the H100 node: the original version (02d2cb81) on `hamr-perf` and timed at
production size, and the multi-GPU version on 1 and 2 GPUs under Nsight Systems (CUDA and MPI
calls of each rank). Its results go to `$WORK/h3/profile` and into the `h3-collect.sh` archive
(without the `.nsys-rep` files, which stay in scratch for the Nsight Systems GUI).

`h3-gpu-relax.job` (also submitted by hand, with `--partition=gpuplus` or `--partition=gpu`) runs
the same relaxation with the GPU Monte Carlo integrator on one GPU, in single precision, built from
the commit it is submitted from, and then a 5 minute write restarted from its checkpoint. Results
in `$WORK/h3/gpu-relax/<partition>`, next to the CPU relaxation in `$WORK/h3/relax` for comparison.

`h3-window.job` (submitted by hand, one H100) runs the complete write with `hamr:active-window`
on one GPU, restarted from the same relaxed state as `h3-write.job`, built from the commit it is
submitted from, after a 5 minute write without the window as the speed reference. Results in
`$WORK/h3/window`, for comparison with `$WORK/h3/write`; the window spin snapshots stay in scratch.

`h3-window-profile.job` (submitted by hand, one H100) profiles the same write with Nsight Systems,
with and without `hamr:active-window`: a 20 s capture of each, the one with the window taken with
the head in the middle of the track. Results in `$WORK/h3/window-profile` (`report.sqlite` and
summary tables of each capture).

## Check of hamrvis at scale

hamrvis (the HAMR visualisation toolkit, https://github.com/RandmC13/hamrvis) is checked against a full-size run of
the chain above, with its raw files still present:

    test/viking/scale-submit.sh --dry-run    # first: the whole check on a small system
    test/viking/scale-collect.sh             # look at the check results, then delete $WORK/h3/scale
    test/viking/scale-submit.sh              # the full-size check
    test/viking/scale-collect.sh

builds the binaries on a CPU node, relaxes the film with the GPU Monte Carlo integrator on one H100,
then runs two writes from that relaxation at the same time, each on one H100 (multi-GPU version,
single precision): one with `hamr:active-window` (window spin snapshots) and one without (complete
spin snapshots, about 90 GB), each followed by the read-back on 2 CPU nodes. Each chain (relax,
write, read) is then reduced to a hamrvis bundle on a CPU node, and every array and number of the
bundle is compared with the raw files by hamrvis's independent reader
(`tests/fidelity/bundle_check.py`); the job fails if any differ. hamrvis is taken from
`main` of its repository (`HAMRVIS_URL`; or the tag or commit given as the second argument), vampire from this
checkout. Results in `$WORK/h3/scale`: `bundle-window/`, `bundle-full/`, `check-*.log` and
`check-*.json`, and the run times (the write times also measure the current version on one H100).
The dry run uses the nodes and gpu partitions with 30 minute limits, as the test and gpu_short
partitions allow too few jobs per user for the chain. `scale-collect.sh` packs the small files and prints the `rsync` commands that copy the bundles
home, where hamrvis's viewer tests pick them up from `bundles/h3-scale-window` and
`bundles/h3-scale-full`.


## Capped three-track HAMR run

A 951 x 99.4 x 17 nm granular FePt film, each grain with a 2 nm Co3Pt-like cap,
and a non-magnetic sensor layer 4 nm above the caps (inputs in `capped/`):
three tracks of 93 bits (PRBS5) written in the order 2, 1, 3 at 22 m/s with
the active window, and the read-back field in the sensor layer after each track.

    test/viking/capped-submit.sh --dry-run    # 40 nm film, fast head, gpu_short and test partitions
    test/viking/capped-submit.sh --test       # two tracks on a 77.6 nm wide film (TEST_LENGTH nm, default 100), physics and output of the run, TEST_GPUS (default h100:2), TEST_HOURS (time limit, default 4)
    test/viking/capped-submit.sh              # the run

- `capped-write.job`: the write on one node with 2 H100 GPUs, multi-GPU version in
  single precision. It is submitted as `SEGMENTS` jobs of 3 days (default 3),
  each depending on the previous one (`afterany`); every segment after the
  first checks that all processes' checkpoints are at the same step and
  continues from them (checkpoints every 250,000 steps). A segment that starts
  after the write has finished does nothing. The time series of each segment
  are kept as `output.segment<n>` and `grain.txt.segment<n>`; the state after
  each track is kept as `vampire<rank>-track<n>.chk` and a spin snapshot.
- `capped-read.job`: for each track, the program `dipole-field` with the
  tensor solver (periodic images, probe cells only) on one CPU node, from that
  track's checkpoint files. Results in `read-track<n>/dipole-field.txt`.
- `capped-collect.sh`: packs logs, time series, grain files, snapshot meta
  files and the read-back fields (not the checkpoints or spin data).

Results in `$WORK/capped`; about 370 GB of scratch at the end (window snapshots every 50 ps).
