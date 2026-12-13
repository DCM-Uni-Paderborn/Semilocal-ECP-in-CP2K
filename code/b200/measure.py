"""One isolated CP2K process per run. Keep profiling out of timing runs."""

import ctypes as ct
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import time

root = Path(__file__).resolve().parents[2]
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
sysname, mode, rep = sys.argv[1:]
exe = Path.cwd() / ("build" if mode == "stock" else "compare")
exe = exe / ("bin/cp2k.psmp" if mode == "stock" else "cp2k.psmp")
base = Path.cwd() / os.environ.get("SERIES", "runs")
path = base / sysname / (mode + "-" + rep)
path.mkdir(parents=True)
seed = Path.cwd() / "seeds" / sysname
template = root / "inputs" / (sysname + ".inp")
text = template.read_text()
if text.count("SCF_GUESS RESTART") != 1:
    raise ValueError(template)
for f in (root / "inputs").glob("ECP*"):
    shutil.copyfile(f, path / f.name)


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


restart = "ATOMIC"
if not rep.startswith("cold"):
    (wfn,) = seed.glob("*-RESTART.wfn")
    shutil.copyfile(wfn, path / wfn.name)
    restart = sha(path / wfn.name)
else:
    text = text.replace("SCF_GUESS RESTART", "SCF_GUESS ATOMIC")
(path / "case.inp").write_text(text)
os.chdir(path)
os.environ["ECP_MODE"] = mode
cmd = [str(exe), "-i", "case.inp"]
profile = rep == "profile"
if profile:
    os.environ["ECP_TRACE"] = "1"
    cmd = [
        "nsys",
        "profile",
        "--sample=none",
        "--cpuctxsw=none",
        "--trace=cuda-sw,cublas,nvtx",
        "-o",
        "trace",
    ] + cmd


class GpuProcess(ct.Structure):
    _fields_ = [
        ("pid", ct.c_uint),
        ("used", ct.c_uint64),
        ("gi", ct.c_uint),
        ("ci", ct.c_uint),
    ]


lib = ct.CDLL("libnvidia-ml.so.1")
handle = ct.c_void_p()
if lib.nvmlInit_v2() or lib.nvmlDeviceGetHandleByIndex_v2(0, ct.byref(handle)):
    raise RuntimeError("NVML not ready")


def memory():
    rows = (GpuProcess * 256)()
    count = ct.c_uint(len(rows))
    err = lib.nvmlDeviceGetComputeRunningProcesses_v3(handle, ct.byref(count), rows)
    if err:
        raise RuntimeError(f"NVML: {err}")
    return {r.pid: r.used for r in rows[: count.value]}


if memory():
    raise RuntimeError("GPU 0 is busy")
samples = []
foreign = set()
start = time.monotonic()
with Path("run.log").open("w") as stream:
    proc = subprocess.Popen(cmd, stdout=stream, stderr=subprocess.STDOUT)
    while not profile and proc.poll() is None:
        usage = memory()
        if proc.pid in usage:
            samples.append(usage.pop(proc.pid))
        foreign.update(usage)
        time.sleep(0.01)
    rc = proc.wait()
elapsed = time.monotonic() - start
rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
peak = max(samples, default=0) / 2**20
lib.nvmlShutdown()
meta = dict(
    wall=elapsed,
    other_pids=sorted(foreign),
    peak_kib=rss,
    gpu_mib=peak,
    gpu_samples=len(samples),
    cpu=sorted(os.sched_getaffinity(0)),
    status=rc,
    mode=mode,
    trial=rep,
    case=sysname,
    restart=restart,
    input=sha(Path("case.inp")),
    basis=sha(Path("ECP_BASIS_POT")),
    job=base.name,
)
Path("usage.json").write_text(json.dumps(meta, sort_keys=True, indent=2) + "\n")
print(sysname, mode, rep, round(elapsed, 3), peak, flush=True)
log = Path("run.log").read_text()
if rc or "PROGRAM ENDED" not in log or "SCF run converged" not in log:
    print(log[-2200:])
    raise RuntimeError(f"Unsuccessful CP2K run {path}")
if mode != "stock":
    assert "ECP_MODE " + mode + " " in log
    assert "ECP_COUNT" in log
assert not foreign, foreign
if not profile:
    assert peak and samples
for line in log.splitlines():
    if (
        line.split()[:1] in (["build_core_ppl"], ["build_core_ppl_forces"], ["ENERGY|"])
        or "SCF run converged" in line
    ):
        print(line)
