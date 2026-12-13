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
relativistic error bounds, radial compression timings, CPU and H100 results,
and finite-difference forces and stress.

| Paper result | Records |
| --- | --- |
| Table 1, contracted libecpint vs center-wise CP2K | [8 to 32 molecules and Rn36](data/cpu/small), [64 molecules](data/cpu/large) |
| Table 2, same H100 node and same non-ECP settings | [Host vs device](data/h100/placement) |
| Figure 1, device selection | [Calibration](data/h100/calibration), [test](data/h100/selection) |
| Primitive libgrpp and libecpint interfaces, 256 atoms | [Potential times](data/comparison.csv) |
| Cold starts against libgrpp | [Center-wise](data/cold.csv), [contracted](data/contracted.csv) |
| Microcanonical ICl and precision | [100 fs trajectory summary](data/nve100.csv), [rounded factors](data/precision.csv) |
| Relativistic checks | [Matrix elements](data/operators.csv), [energies and forces](data/molecules.csv) |
| Radial compression with pivoted QR | [Rn100](data/qr.csv), [paired test](#radial-compression) |
| Relativistic UPF including core response | [BrCl](data/upf.csv), [inputs](upf) |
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

## Radial compression

Use a fresh checkout of `cp2k` from [versions.json](versions.json), then apply
[the scalar patch](code/native-semilocal-ecp.patch) followed by
[the radial timing patch](code/radial-qr.patch). Build the `cp2k.psmp` target with
OpenMP. The second patch includes the center and CUDA kernels of the separate
QR experiment and its timing probes. Do not combine it with the placement patch.
The original comparison and placement tables do not use QR.

Use [Rn100](inputs/rn100.inp) and [the same ECP file](inputs/ECP_BASIS_POT).
Generate one restart as above. Run three pairs, alternating the order, with
`BENCH_ECP=original` and `BENCH_ECP=qr` in the same binary on each platform.
One process used eight physical Xeon Gold 6148 cores or four host cores and
one H100 (80 GB, CUDA 13.2), with single-threaded BLAS. The QR rule is computed
per kind and build. `RULE` reports the number of candidate nodes, the rank,
the normalized moment residual and the acceptance tolerance. Both matrix and
force builds retained 59 of 163 candidate nodes for five channels. The original
distance-dependent panel rule need not evaluate 163 nodes at every center.

In [the 12 runs](data/qr.csv), `ecp_s` sums the phase times on the two
`ECP_PROFILE` lines including setup but excluding the local potential.
`cp2k_s` is the CP2K total timer. `wall_s` includes process startup.
`rss_mib` is peak process RSS and `gpu_mib` the maximum device sample for
that process (100 ms interval, zero for CPU). In this series the paper
compares the **median** of three sampled maxima. Errors are absolute values
relative to the corresponding original run (Ha, Ha/bohr, bar).
The dense SVD alternative is discussed theoretically and is not timed.

## Relativistic BrCl with nonlinear core corrections

Start from the separate `cp2k_upf` revision in [versions.json](versions.json).
Apply only [the UPF patch](code/relativistic-upf.patch) with `git apply`.
This reproduction patch leaves unused bundled reference sources on disk.
Configure with `-DCP2K_ENABLE_CONSISTENCY_CHECKS=OFF` and build `cp2k.psmp`.
Use the matching CP2K data directory. For the response control only, compile
the original `src/qs_linres_kernel.F` from the pinned revision in place of
the patched module and rerun `nl-pt.inp`. This retains the SOC calculation
but omits the response of the moving core.

Run `python3 upf/fetch.py` to obtain the two fully relativistic PBE files
from [PseudoDojo](https://github.com/PseudoDojo/ONCVPSP-PBE-FR-PDv0.4).
The script checks their SHA-256 digests. Work from a fresh `upf/run-<case>/`
directory per calculation. The atoms are Cl then Br, in a 7 angstrom cube.
Use one of these procedures with the [input files](upf):

* CP2K: link `../Cl_r.upf` and `../Br_r.upf` into the run directory.
  Run `cp2k.psmp -i ../<case>.inp` with four OpenMP threads per rank.
  The nested `pd-b1`, `pd-b2`, `pd-b3c` bases use 70, 158, 239 functions per
  atom and four MPI ranks on CPU. On one H100 use one rank for the first
  two and four for the last. A single rank for the largest basis did not
  converge within 100 steps. The double-zeta `nl-sc` and `nl-pt` series
  use two CPU ranks or one H100 rank. The `-kp` suffix denotes a 1x1x3 mesh.
  CPU finite differences use Cl displacements of ±0.0001 angstrom (`zm/zp`)
  and axial strains of ±0.00002 at fixed scaled coordinates (`shrink/grow`).
* SIRIUS: in `upf/` convert each file, e.g.
  `upf_to_json Cl_r.upf -o Cl_r.json` and likewise for Br. In the run
  directory use `../pd-pw8.json` or `../pd-pw10.json` as `sirius.json`.
  Run `sirius.scf` with four MPI ranks and two threads per rank.
  Record total energy, forces, spinor gap and the norm of the total
  magnetization. The calculations allow noncollinearity.
* Quantum ESPRESSO: run `pw.x -in ../nl-qe8.in` or `pw.x -in ../nl-qe10.in`
  with eight MPI ranks and two threads each. Starting magnetizations
  are zero. Divide energies and forces in Ry units by two.

[BrCl records](data/upf.csv) give energies in Ha, gaps in eV, forces in
Ha/bohr and CP2K stress in bar. Gaps use the difference between the lowest
empty and highest occupied spinors (27.211386 eV/Ha). Empty fields were
not used. Each plane-wave pair uses orbital/density cutoffs of 64/289
and 100/441 Ry. Energy differences across codes include the effects of the
orbital basis, discretization, magnetic state and core-density representation.
Only converged runs enter the numerical comparisons.
