# Semilocal effective core potentials in CP2K

Companion material for Thomas D. Kühne, *Reusing Gaussian projections for
semilocal effective core potentials and their analytical forces in periodic
systems*. This repository contains the implementation, inputs, validation
scripts and numerical results.

## Check the results

Run `python3 verify.py` from this directory. The script uses the Python
standard library. It checks all timed inputs by SHA-256, checks restart
consistency within each paired comparison, recomputes median times and
peak memory, checks the seven placement decisions, and verifies the
relativistic error bounds and a finite-difference force.

| Paper result | Records |
| --- | --- |
| Table 1, contracted libecpint vs center-wise CP2K | [8 to 32 molecules and Rn36](data/cpu/small), [64 molecules](data/cpu/large) |
| Table 2, same H100 node and same non-ECP settings | [Host vs device](data/h100/placement) |
| Figure 1, device selection | [Calibration](data/h100/calibration), [test](data/h100/selection) |
| Primitive libgrpp and libecpint interfaces, 256 atoms | [Potential times](data/comparison.csv) |
| Cold starts against libgrpp | [Center-wise](data/cold.csv), [contracted](data/contracted.csv) |
| Microcanonical ICl and precision | [100 fs trajectory summary](data/nve100.csv), [rounded factors](data/precision.csv) |
| Relativistic checks | [Matrix elements](data/operators.csv), [energies and forces](data/molecules.csv) |
| CP2K regression tests | [Individual checks](data/regressions.csv) |

Times in seconds. `ppl` is the sum of the matrix and force timers, including
the local potential and assembly. `wall` covers the entire process.
`rss` is the process high-water mark and `gpu` is per-process device memory
sampled every 100 ms, both in MiB. Timing records include input, log and
restart hashes. Source and reference fields in accuracy records identify
runs, not paths to distributed output logs. The wave functions and full
logs are not distributed.

## Scalar benchmarks

Use the [pinned revisions](versions.json). In a clean checkout of
[CP2K](https://github.com/cp2k/cp2k) apply
[the scalar patch](code/native-semilocal-ecp.patch) with `git apply`.
For the selection experiments only, apply
[the validation patch](code/h100-validation.patch) on top. Set
`TRIAL_POLICY=cpu` or `TRIAL_POLICY=cuda` to force placement of the
semilocal term, or leave it unset for automatic selection. These switches
are not general CP2K input keywords.

Build with CMake and Ninja. The scalar CPU reference used GNU compilers,
one MPI rank and eight physical Xeon Gold 6148 cores. For the auxiliary
contracted reference, use [build_reference.py](code/build_reference.py)
from the code directory with argument `contracted`, a GNU/Ninja build
in `cpu/`, patched checkout in `cp2k/`, `center/src` pointing to the
same source directory, and libecpint 1.1.0 headers and static library in
`prefix/include` and `prefix/lib`. The output is
`cpu/variants/contracted/cp2k.psmp`. The H100 experiment used one GPU,
one MPI rank and four physical AMD EPYC 9654 cores. Pin OpenMP threads
to cores, disable threaded BLAS, and keep other settings fixed within
each comparison. CPU and H100 wall times come from different machines.

Run the [inputs](inputs) in separate directories with the accompanying
ECP files. For inputs specifying `SCF_GUESS RESTART`, first generate a
converged wave function using `SCF_GUESS ATOMIC`. Copy the same restart
to each fresh run directory. Preserve the project name. Alternate execution
order and compare three processes per setting. The two main tables use
two SCF iterations, not a cold start. The ICl trajectory uses seed 1741.

## Relativistic validation

Apply [the extended patch](code/native-grpp.patch) to a **fresh** checkout
of the pinned CP2K revision. It is an alternative to the scalar patch, not
an incremental change. No timings in the scalar tables are attributed to
the new operator. Build CP2K and the separate `semilocal_ecp_reference`
target. Only this test target needs the reference libgrpp sources.

From the repository root, with the GNU/Ninja build environment active:

```sh
python3 grpp/fetch.py
python3 grpp/link.py /path/to/build /path/to/cp2k
cd grpp
./compare
```

The [download script](grpp/fetch.py) verifies the five original parameter
files and the independent C reader from the [libgrpp examples](https://github.com/aoleynichenko/libgrpp).
It normalizes trailing whitespace at EOF and adjusts one include path.
The native parser and C reference reader process each file independently.
The comparison uses two displaced unnormalized Cartesian p shells of
exponent 0.77 in atomic units. Every row reports maximum absolute errors
over the nine scalar and each set of nine spin-orbit elements. ThO and
UO2 are operator tests only.

For the molecular inputs, run CP2K from `grpp/run/<case>/` with
`-i ../../<case>.inp`, one MPI rank and four OpenMP threads. Run
`water` also with two MPI ranks. `GRPP_CORE_ELECTRONS` must be supplied
per kind because the starred potential format gives nuclear charge but
not the replaced electron count. CP2K uses a scalar SCF followed by its
spin-orbit correction. The molecular tests use the example water basis.
For Cs and KCs only the first five s, four p, and two d contractions
where available are retained. The GPW inputs test execution paths, not
physical convergence. In particular the 250 Ry water grid yields large
spurious forces at oxygen. The independent force check uses GAPW at
500 Ry and the y displacement of atom 2 in `gapw`, `minus`, and `plus`.
The H100 run used CUDA 13.2. The CPU and GPU energies agree within
2e-13 hartree for the three matched GPW inputs.
