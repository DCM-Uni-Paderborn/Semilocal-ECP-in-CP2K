# Semilocal effective core potentials in CP2K

Companion material for Thomas D. Kühne and Chengze Zhou, *Reusing Gaussian projections for
semilocal effective core potentials and their analytical forces in periodic
systems*. This repository contains the implementation, inputs, validation
scripts and numerical results.

For the version used in the paper, cite [release 1.0.0](https://github.com/DCM-Uni-Paderborn/Semilocal-ECP-in-CP2K/releases/tag/v1.0.0).
Machine-readable citation details are in [CITATION.cff](CITATION.cff).

## Check the results

Run `python3 verify.py` from this directory. The script uses the Python
standard library. It checks the paired timing inputs by SHA-256, checks restart
consistency within each paired comparison, recomputes median times and
peak memory, checks the seven placement decisions, and verifies the
relativistic error bounds, radial compression timings, CPU and H100 results,
and finite-difference forces and stress. See [figure data](#figure-data) for the numerical plotting tables.

| Paper result | Records |
| --- | --- |
| Table 1, contracted libecpint vs center-wise CP2K | [8 to 32 molecules and Rn36](data/cpu/small), [64 molecules](data/cpu/large) |
| Table 2, same H100 node and same non-ECP settings | [Host vs device](data/h100/placement) |
| Table S1 (Section S3), B200 arithmetic and Rn100 profiles | [Measurement protocol](#b200-arithmetic-table-s1), [calculations](data/b200/records.csv), [kernels](data/b200/kernels.csv) |
| Centered overlap and off-center derivatives | [Unit-test errors](data/units.csv) |
| Figure 1, potential speedups and wall-time savings | [CPU](data/cpu/small/runs.csv), [CPU, 64 molecules](data/cpu/large/runs.csv), [H100](data/h100/placement/runs.csv) |
| Figure 2, dense radial rules | [Rn2 time series](data/rank-switch.csv), [protocol](#changing-the-dense-radial-rule) |
| Figure 3, device selection | [Calibration](data/h100/calibration), [test](data/h100/selection) |
| Abstract and Section 4.2, 64 SbH₃ molecules | [Input](inputs/sbh64.inp), [serial primitive pairs](data/comparison.csv), [parallel contracted pairs and center-wise runs](data/cpu/large/runs.csv) |
| Abstract and Section 4.2, 36 radon atoms vs original CP2K libgrpp | [Input](inputs/rn36.inp), [paired timings](data/cpu/rn36-libgrpp.csv), [forces](data/cpu/rn36-forces.csv) |
| Cold starts against libgrpp | [Center-wise](data/cold.csv), [contracted](data/contracted.csv) |
| Microcanonical ICl and Section S3 rounding control | [100 fs trajectory summary](data/nve100.csv), [rounded factors](data/precision.csv) |
| Section S1, relativistic checks | [Matrix elements](data/operators.csv), [energies and forces](data/molecules.csv) |
| Radial compression with pivoted QR | [Rn100](data/qr.csv), [paired test](#radial-compression) |
| Channel ranks and microcanonical Rn2 | [Prefix scan](data/rn-prefix.csv), [QR and SVD selections](data/rn-spectral.csv), [trajectories](data/rn-nve.csv), [protocol](#channel-ranks-and-dynamics) |
| Reusing a radial rule | [Single geometries](data/rule-timings.csv), [Rn2 trajectories](data/rule-md.csv), [lookup trace](data/rule-trace.txt), [protocol](#reusing-a-radial-rule) |
| Changing the dense radial rule | [Rn2 forces, energies and ranks](data/rank-switch.csv), [protocol](#changing-the-dense-radial-rule) |
| Section S4, fixed-geometry matrix retention on B200 | [Rn100](data/b200/retention.csv), [protocol](#matrix-retention) |
| Section S2, relativistic UPF including core response | [BrCl](data/upf.csv), [inputs](upf) |
| CP2K regression tests | [Individual checks](data/regressions.csv) |

Times in seconds. `ppl` is the sum of the matrix and force timers, including
the local potential and assembly. `wall` covers the entire process.
`rss` is the process high-water mark and `gpu` is per-process device memory
sampled every 100 ms on H100 and every 10 ms on B200, both in MiB.
Source and reference fields in accuracy records identify
runs, not paths to distributed output logs. The wave functions and full
logs are not distributed.

## Figure data

[figures.py](code/figures.py) prints the numeric plot tables on standard output.
Use Python 3.9 or later. No third-party packages are needed.

```sh
python3 code/figures.py --table performance
python3 code/figures.py --table stability
python3 code/figures.py --table placement
```

The manuscript reads these tables as `performance.dat`, `stability.dat`
and `placement.dat`, respectively. To compare all coordinates with the
typesetting inputs, run `python3 code/figures.py --check /path/to/figure-tables`.
The manuscript and Supporting Information sources are maintained separately.

* Figure 1 uses the three runs per mode underlying Tables 1 and 2. The rows
  represent 8, 16, 32 and 64 SbH3 molecules, then 36 Rn atoms. Each series
  compares medians within a single platform: contracted vs center-wise on
  the CPU and host vs offload on the H100 node. Speedup is the reference
  potential time divided by the new potential time. The percentage wall-time
  saving is 100 times one minus the new-to-reference ratio.
* Figure 2 uses the 49 geometries in each of the five 24 fs trajectories,
  not the separate 120 fs fixed-selection test. Panel (a) is the signed
  change in total energy per atom divided by the Boltzmann constant (microkelvin).
  Panel (b) shows absolute deviations from that curve (nanokelvin). Panel (c)
  compares successive force increments with the reference in units of
  1e-14 hartree/bohr, taking the maximum over six components **after**
  subtraction. No increment exists at step zero. Panels (b) and (c) report
  maxima separately over two fixed rules and two switching orders at each step.
* Figure 3 uses the work score in millions and the ratio of host to device
  median potential times for the seven selection cases. The training data
  only determine the threshold.

## Basis and potential provenance

[ECP_BASIS_POT](inputs/ECP_BASIS_POT) combines Stuttgart RLC for Rn,
def2-SVP for Sb and H, and LANL2DZ for Cl and I. The Rn orbital basis
and 78-electron core potential correspond to
[Küchle et al. (1991)](https://doi.org/10.1080/00268979100102941).
[ECP_FG](inputs/ECP_FG) adds one f and one g shell on Sb for
[sbhfg](inputs/sbhfg.inp). The previous CRENBL label was a header error.
No numerical data changed.

The archived B200 and radial-rule records preserve the SHA-256 of the file
as originally measured. [basis.py](code/basis.py) restores only the original
comment block in memory to verify those hashes. For a byte-identical input,
`python3 code/basis.py` emits the historical file on standard output.
The corrected file works directly for calculations.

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

The primitive libgrpp control is the unmodified pinned checkout. Before
applying the scalar patch, build the primitive libecpint comparator from
the same static CP2K build in `code/cpu`. From `code/`, compile
`g++ -O3 -march=native -std=c++17 -Iprefix/include -c primitive/ecpint_bridge.cpp -o primitive/bridge.o`
and run [the linker](code/primitive/bridge_link.py). The
[bridge](code/primitive/ecpint_bridge.cpp) replaces only the primitive
type-2 integral call. Use this binary for the ICl trajectory and the
primitive 256-atom control, not Table 1.

For 64 SbH₃ molecules, divide the libgrpp medians in `data/comparison.csv`
by the center-wise medians (method `gaunt`) in `data/cpu/large/summary.csv`.
This gives 550× for the potential and 9.8× overall. The serial loop in the
original CP2K implementation operates on primitive pairs. The parallel
libecpint control in Table 1 operates on contracted shells.

The abstract and Section 4.2 report a separate pair of [Rn36](inputs/rn36.inp) runs on
the same eight Xeon Gold 6148 cores. Run the unmodified libgrpp control
first and the scalar patch second with identical restart files and two SCF
iterations each. The basis hash uses the historical header described above.
Divide the libgrpp sum of `build_core_ppl` and `build_core_ppl_forces`
(maximum total times) by the corresponding center-wise sum. Use the same
ratio of externally measured process times for the overall speedup.
The speedups for this one pair are about 8,000× and 400×, respectively.
The largest absolute difference across the 108 Cartesian force components
is 2.393 × 10⁻¹⁴ hartree/bohr. Neither run enters the three-run medians in
Table 1 or Figure 1. The 4.1× potential speedup and 14% wall-time reduction
for Rn36 use the parallel libecpint control in `data/cpu/small`.

The scalar patch includes the input parameters of `semilocal_ecp_unittest`.
Build and run that executable on CPU and GPU to obtain the five overlap
errors and the maximum displacement/shear residual in [units.csv](data/units.csv).
Regression input names in [regressions.csv](data/regressions.csv) refer to
`tests/QS/<suite>/` in the corresponding pinned checkout, with the scalar
or extended patch applied. Use the names before the colon for multi-check inputs.
For the H100 rounding test only, apply [the rounding patch](code/rounded-factors.patch)
after the scalar patch and rebuild. This rounds the two factors, not the
matrix multiplication. Compare `sbh8` and `rn36` with the same restarts.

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

## Channel ranks and dynamics

These are separate numerical tests, not the Rn100 timing series. Start each
variant from `cp2k_upf` in [versions.json](versions.json), apply
[the UPF patch](code/relativistic-upf.patch) and then
[the channel patch](code/channel-qr.patch) with `git apply`. The latter
adds the second QR and prints the shared size and the five channel ranks.
The following changes are relative to that common starting point.

| Directory | Additional patches in order | Environment |
| --- | --- | --- |
| uncompressed | [Direct panels](code/direct-rule.patch) | unset ECP_PREFIX |
| default | none | unset ECP_PREFIX |
| budget | [Interval search](code/interval-qr.patch) | unset ECP_PREFIX |
| compact | [Interval search](code/interval-qr.patch), [prefix scan](code/prefix-qr.patch) | ECP_PREFIX=56 |
| spectral | compact patches, then [SVD selection](code/spectral-qr.patch) | ECP_PREFIX=56 |
| unionqr | spectral patches, then [direct QR selection](code/union-qr.patch) | ECP_PREFIX=56 |

Build the CPU executable for each variant with consistency checks off, MPI,
OpenMP, OpenBLAS, ScaLAPACK and FFTW3. The runs used GCC 14.3, Fortran
`-O1`, Open MPI 5.0.8, OpenBLAS 0.3.30, one process, four OpenMP threads
and serial BLAS on AMD EPYC Turin. Only the semilocal module differs.
The measurements loaded that module into the shared Release build at
startup. Recompiling each variant separately avoids dynamic interposition.

Use the compact executable first with `ECP_PREFIX` **unset** and
[rn-prefix.inp](inputs/rn-prefix.inp). It scans leading subsets of
the common pivot sequence at the initial geometry, independently for
the two builds. Empty rank fields indicate rejection of the common
rule. Repeat the initial scan with the spectral executable. Both the
spectral and unionqr executables test increasing ranks for two selections:
QR on the weighted envelope itself and QR on its leading right singular
vectors. They check the same product residual on the **full** envelope.
The experimental modules are specific to this Rn test and abort if no
reduced rank passes. They are not timing builds.

The [selection records](data/rn-spectral.csv) give the first passing ranks,
the absolute product bounds and the remaining allowance for each channel.
Indices are one-based in order of increasing radius on the parent grid.
The union of the five subsets is used for evaluating projections, without
refitting the coupling. Only the selection used in the contraction changes
between spectral and unionqr.

Then run [rn-nve.inp](inputs/rn-nve.inp) in each directory with
the setting in the table, e.g. `cp2k.psmp -i rn-nve.inp -o md.log`.
All runs require [ECP_BASIS_POT](inputs/ECP_BASIS_POT) in the working
directory. The six trajectories start independently from the same
positions and velocities. No restart is used.

To regenerate the three CSV files, set `R` to the absolute path of
[radial.py](code/radial.py) and run from the parent of the case directories:

~~~bash
python3 "$R" scan scan/md.log > rn-prefix.csv
python3 "$R" spectral spectral/scan.log > rn-spectral.csv
python3 "$R" uncompressed default budget compact spectral unionqr > rn-nve.csv
~~~

The trajectory records give the step (0.5 fs), potential energy (Ha),
change in conserved energy per atom since step zero (K), common size and
five ranks for each build, positions (angstrom) and force components
(Ha/bohr). The verifier compares corresponding steps, including successive
differences of each force component, to the uncompressed trajectory.
The collector also checks the selected indices and number of radii
used at every step of the two union runs. The comparisons are restricted
to the common pivot sequence and the two selection methods tested.

## Reusing a radial rule

This experiment uses a later native implementation, independent of the
patches above. The [incremental Git bundle](code/radial-base.bundle)
preserves the exact CP2K commit used in these runs, including its original
authorship. It requires only the public parent commit, not a pull request
branch. The bundled CP2K changes retain their upstream copyright and
[license](code/CP2K-LICENSE) (GPL-2.0-or-later).

Run the following from the root of this data release with Git installed.
Use a new directory for the CP2K checkout. The first fetch is the only
step that needs network access. The parent and bundle checksum are also
recorded under `radial_reuse` in [versions.json](versions.json).

```sh
data="$PWD"
git init ../cp2k-radial
cd ../cp2k-radial
git fetch --depth=1 --no-tags https://github.com/cp2k/cp2k.git a69664a6cc1456972041a1bfc63af32e7e3576f4
git bundle verify "$data/code/radial-base.bundle"
git fetch --no-tags "$data/code/radial-base.bundle" refs/heads/radial-base
git switch --detach 015871f356f9d2cf0d41055a45454472d0fd035c
```

Build `cp2k.psmp` for the CPU and, separately, with CUDA for SM 100.
Keep the builds separate. Use the same libraries and options within each
pair, with one MPI rank and one BLAS thread. Put [ECP_BASIS_POT](inputs/ECP_BASIS_POT)
in each fresh run directory.

1. **Base** is the unmodified pinned source. For **adaptive**, apply
   [rule-adaptive.patch](code/rule-adaptive.patch) with `git apply --index`.
   Check the resulting `git write-tree` against `adaptive_tree`.
   This combines QR rank selection with reuse between matrix and force
   evaluation. It does not retain rules between MD steps.
2. Run [64 SbH3](inputs/sbh64-rule.inp) and [Rn150](inputs/rn150.inp).
   Generate a converged wavefunction once per system with the base build
   and `SCF_GUESS ATOMIC`. Copy the same project restart into each fresh
   directory and run the supplied input unchanged. The recorded SHA-256
   hashes identify the actual inputs, basis file and shared starting
   wavefunctions. Regenerated orbitals need not be bitwise identical.
   Check the SCF counts before comparing. Use eight pinned EPYC 9965 cores
   on CPU or four EPYC 9755 cores with one B200. Run three pairs, with
   adaptive first in the second pair. [Times](data/rule-timings.csv) are
   the maximum total column in seconds for `build_core_ppl`,
   `build_core_ppl_forces`, `pw_grid_sort` and `CP2K`. Sum the first two
   per run before taking the median. No grid optimization patch is applied.
3. For the [48-step Rn2 trajectory](inputs/rn-rule-md.inp), compare
   **adaptive** (rebuild) with **adaptive** plus [rule-keep.patch](code/rule-keep.patch)
   (retain, `retained_tree`). Use two OpenMP threads on the CPU and start
   from the supplied positions and velocities, without a restart.
   [Step records](data/rule-md.csv) contain potential energies in Ha,
   forces in Ha/bohr and CP2K's energy drift per atom in K. Step zero is
   the initial force evaluation. The 240-step series uses different
   initial conditions and is not the reference for this comparison.
4. Only for the diagnostic, apply [rule-trace.patch](code/rule-trace.patch)
   on top of **retain** (`trace_tree`), rebuild and repeat the short trajectory.
   The [trace](data/rule-trace.txt) gives the operation, number of nodes
   and allocation flag for the channel couplings, in output order.

## Changing the dense radial rule

Use the unmodified CP2K revision at `rank_switch.cp2k_base` in
[versions.json](versions.json) and apply only [rank-switch.patch](code/rank-switch.patch)
with `git apply`. Check the SHA-256 of `src/pseudopotentials/semilocal_ecp.F`
against `module_after_patch_sha256`. Build a Release CPU executable with MPI,
OpenMP, OpenBLAS, ScaLAPACK and FFTW3. Run a single rank with two OpenMP
threads and one BLAS thread. Use a fresh directory per run with
[ECP_BASIS_POT](inputs/ECP_BASIS_POT) and no restart.

The diagnostic assumes one Rn kind and two calls per geometry. It discards
the cached rule before the matrix build, then records the cache hit and
the five ranks for the forces. The dense products, common residual check,
channel error budgets and cost tests are unchanged. The two common rules
use the shorter accepted QR prefix and the initial diagonal estimate,
respectively. The channel ranks follow from CP2K's triangular-tail estimate
and final residual test, not the earlier exhaustive scan.

* Run [rn-rule-md.inp](inputs/rn-rule-md.inp) with `RN_RULE` set to
  `full` (original panels), `short`, `long`, `up` (short first, alternating)
  and `down` (long first, alternating). Name the directories `md-full`,
  `md-short`, `md-long`, `md-up` and `md-down`.
* Run [rn-switch.inp](inputs/rn-switch.inp) for each of `full`, `short` and
  `long`. Use the input unchanged for `zero`. For `minus` and `plus`, replace
  only the second Rn z coordinate (4.70000 angstrom) by 4.69990 and 4.70010,
  respectively. Name the directories `minus-full`, `zero-full`, etc.

Redirect standard output to `run.log` in each directory. From this repository,
`python3 code/rank-switch.py /path/to/parent` prints the [records](data/rank-switch.csv).
The collector checks both calls and stores their common ranks once. Step zero
is the initial evaluation. Energies are in hartree, forces in hartree/bohr
and signed energy changes per atom in K. The verifier compares trajectories
at equal step indices, including differences of successive force errors.
Both mixed central differences use the uncompressed analytical force at the
central geometry for comparison.

## B200 arithmetic (Table S1)

The [inputs](inputs) are `rn36`, `rncompact`, `rn64`, `rn100` and
`sbh64`. Use `ECP_BASIS_POT`. The first two cells have the same number
of Rn atoms at nominal spacings of 5.0 and 3.8 angstrom, respectively.
The other two Rn cells also have 3.8 angstrom spacing.

The B200 test used the shared radial rule, not the alternative CPU-only
channel compression. The matching CUDA source is in the
[UPF patch](code/relativistic-upf.patch) on the revision
`cp2k_upf` in [versions.json](versions.json). For this experiment use a
fresh directory with that patched checkout as `source/` and a static
Release build as `build/`. Configure with Ninja, CUDA, MPI, OpenMP,
OpenBLAS, ScaLAPACK, FFTW3 and `CP2K_ENABLE_CONSISTENCY_CHECKS=OFF`.
Use `CP2K_WITH_GPU=B200` and `CMAKE_CUDA_ARCHITECTURES=100`.
For DBCSR 2.10.0 apply [this CMake patch](code/b200/dbcsr-b200.patch)
and set `USE_ACCEL=cuda` and `WITH_GPU=B200`. It compiles for SM100
using the H100 tuning parameters. CUDA 13.5 forward compatibility libraries
were used for runtime compilation on the recorded driver.

Build `cp2k-bin`, then run the [relink script](code/b200/relink.py)
from the directory containing `source/` and `build/`. It checks the
input CUDA translation unit and creates a separate `compare/cp2k.psmp`.
Only the semilocal products change. The FP64 control uses one call per
center like the alternatives. `tf32x3` uses the
[three-product decomposition](code/b200/tf32x3.inc) and `bits56` requests
fixed 56-bit emulation on the ECP handles. `stock` is one additional
control per system using the original batched binary, not a fourth
three-run series.

Prepare one converged FP64 wave function per system in `seeds/CASE/` as
described above. Set `B` to the absolute path of `code/b200` in this
repository. Run on a free device numbered 0 with four local physical cores
(adjust the affinity mask for other machines).

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_STACKSIZE=128M
export OMP_PLACES=cores OMP_PROC_BIND=close CUDA_VISIBLE_DEVICES=0
export CP2K_DATA_DIR="$PWD/source/data"
ulimit -s unlimited
for c in rncompact rn100 rn36 rn64 sbh64; do
    taskset -c 16-19 python3 "$B/measure.py" "$c" stock 1
    modes=(fp64 tf32x3 bits56)
    for rep in 1 2 3; do
        for i in 0 1 2; do
            taskset -c 16-19 python3 "$B/measure.py" "$c" "${modes[(rep+i-1)%3]}" "$rep"
        done
    done
done
for m in fp64 tf32x3 bits56; do
    SERIES=atomic taskset -c 16-19 python3 "$B/measure.py" rn100 "$m" cold
    SERIES=sw taskset -c 16-19 python3 "$B/measure.py" rn100 "$m" profile
done
~~~

[Individual runs](data/b200/records.csv) contain all printed Cartesian force
components and, for Rn64 and Rn100, all nine stresses. Energy, forces and
stress use hartree, hartree/bohr and bar. Compare every repeat against all
three FP64 repeats. `ppl` is the sum of the two maximum total times for
`build_core_ppl` and `build_core_ppl_forces`. The [process monitor](code/b200/measure.py)
samples memory by process via NVML at 10 ms intervals. The separate atomic
start is a single control, not a timing series.

The [profile records](data/b200/kernels.csv) sum kernel durations in
nanoseconds by kernel name (first 110 characters). The
[query](code/b200/products.sql) associates CUDA launches with the
`ECP products` ranges on the issuing thread, not with concurrent
work on other streams. Each Rn100 trace contains 150 such ranges across
four threads for 100 centers. Software tracing was used. The kernel sums
include concurrency and are not wall times. No profiled runs enter Table S1.

## Matrix retention

Use the B200 configuration above, but in a separate build apply
[the channel patch](code/channel-qr.patch) and then
[matrix retention](code/matrix-reuse.patch) after the UPF patch.
The GPU keeps the common diagonal rule. Build the resulting binary
directly and put it at `compare/cp2k.psmp` instead of running the arithmetic
relink script. Both controls sort the orbital images by atom and periodic
image. The host lookup assumes exactly one matrix and one force evaluation
at a single geometry, on one MPI rank. Do not use this experiment for MD.

Use the same [Rn100 input](inputs/rn100.inp), basis, FP64 restart,
thread settings and [monitor](code/b200/measure.py) as above. Run a
separate check (`verify`) that recomputes and compares the stored
matrices. Only `fp64` (recompute) and `carry` (reuse) enter timed comparisons.

~~~bash
taskset -c 16-19 python3 "$B/measure.py" rn100 verify 2
for rep in 1 2 3; do
    for mode in fp64 carry; do
        taskset -c 16-19 python3 "$B/measure.py" rn100 "$mode" "$rep"
    done
done
python3 "$B/retention.py" runs/rn100/{fp64-{1,2,3},carry-{1,2,3},verify-2} > retention.csv
~~~

[The verifier](code/b200/retention.py) checks all nine pairings of
the timed runs. The matrix discrepancy is the largest absolute element
difference across 100 centers in the separate check. Storage is the sum
of double-precision matrix sizes, distinct from the process high-water mark.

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
