"""Verify the B200 tables using only the archived measurements (Python 3.9+)."""

import csv
import hashlib
import json
import runpy
from itertools import product
from math import isclose, isfinite
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[2]
BASIS = runpy.run_path(str(ROOT / "code/basis.py"))["measurement_digest"]()
SIZES = {"rn36": 36, "rncompact": 36, "rn64": 64, "rn100": 100, "sbh64": 256}
MODES = ("fp64", "tf32x3", "bits56")


def load(name):
    with (ROOT / "data/b200" / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, label):
    if not condition:
        raise ValueError(label)


def digest(content):
    return hashlib.sha256(content).hexdigest()


def validate(row):
    case = row["case"]
    inp = (ROOT / "inputs" / (case + ".inp")).read_bytes()
    if row["job"] == "atomic":
        inp = inp.replace(b"SCF_GUESS RESTART", b"SCF_GUESS ATOMIC")
        require(row["restart"] == "ATOMIC", case)
    require(row["input"] == digest(inp), case + " input")
    require(row["basis"] == BASIS, case)
    require(row["cpu"] == "[16, 17, 18, 19]" and row["other_pids"] == "[]", case)
    require(row["status"] == "0" and int(row["gpu_samples"]) > 0, case)
    if row["mode"] != "stock":
        require(row["cublas"] == "131000" and int(row["batches"]) > 0, case)
    for name in ("wall", "build", "force", "ppl", "energy", "host_mib", "gpu_mib"):
        row[name] = float(row[name])
        require(isfinite(row[name]), (case, name))
    require(isclose(row["host_mib"] * 1024, float(row["peak_kib"])), case)
    require(isclose(row["ppl"], row["build"] + row["force"]), case)
    for name, size in (
        ("forces", 3 * SIZES[case]),
        ("stress", 9 if case in {"rn64", "rn100"} else 0),
    ):
        values = json.loads(row[name])
        require(len(values) == size and all(map(isfinite, values)), (case, name))
        row[name] = values
    return row


def verify_group(case, group, cold):
    expected = ["cold"] if cold else ["1", "2", "3"]
    require(len({r["restart"] for r in group}) == 1, (case, "restart"))
    ref = [r for r in group if r["mode"] == "fp64"]
    for mode in MODES if cold else ("stock",) + MODES:
        rows = [r for r in group if r["mode"] == mode]
        trials = ["1"] if mode == "stock" else expected
        require(sorted(r["trial"] for r in rows) == trials, (case, mode))
        pairs = list(product(ref, rows))
        de = max(abs(a["energy"] - b["energy"]) for a, b in pairs)
        df, ds = (
            max(
                (abs(x - y) for a, b in pairs for x, y in zip(a[name], b[name])),
                default=0.0,
            )
            for name in ("forces", "stress")
        )
        steps = sorted({int(r["steps"]) for r in rows})
        ppl, wall = (median(r[key] for r in rows) for key in ("ppl", "wall"))
        rss, gpu = (max(r[key] for r in rows) for key in ("host_mib", "gpu_mib"))
        print(
            case,
            mode,
            steps,
            f"{ppl:.3f} {wall:.3f} {rss:.0f} {gpu:.0f}",
            f"{de:.3g} {df:.3g} {ds:.3g}",
        )
        if mode in ("stock", "bits56"):
            require(steps == sorted({int(r["steps"]) for r in ref}), case)
            require(de < 1e-9 and df < 1e-10 and ds < 1e-5, (case, mode))


def main():
    records = [validate(r) for r in load("records.csv")]
    require(len(records) == 53, "number of runs")
    print("System mode SCF potential_s wall_s host_MiB gpu_MiB dE_Ha dF_au dStress_bar")
    for case in SIZES:
        verify_group(
            case,
            [r for r in records if r["case"] == case and r["job"] == "runs"],
            False,
        )
    print("Atomic start")
    verify_group("rn100", [r for r in records if r["job"] == "atomic"], True)
    kernels = load("kernels.csv")
    for mode, launches, ns in zip(
        MODES, (300, 2400, 2400), (12248893, 28269537, 17540620)
    ):
        selected = [k for k in kernels if k["mode"] == mode]
        require(sum(int(k["launches"]) for k in selected) == launches, mode)
        require(sum(int(k["ns"]) for k in selected) == ns, mode)
        print(mode, launches, "kernel launches,", ns / 1e6, "ms summed device time")


if __name__ == "__main__":
    main()
