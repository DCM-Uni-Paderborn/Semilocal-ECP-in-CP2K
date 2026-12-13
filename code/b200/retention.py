"""Collect or verify the fixed-geometry B200 matrix retention experiment."""

import csv
import json
import re
import sys
from itertools import product
from pathlib import Path
from statistics import median

from verify import load, require, validate


def collect(path):
    meta = json.loads((path / "usage.json").read_text())
    text = (path / "run.log").read_text()
    require("PROGRAM ENDED" in text, path)
    require("ECP_MODE " + meta["mode"] + " 0 cuBLAS 131000" in text, path)
    for name in (
        "Number of threads for this process",
        "Total number of message passing processes",
    ):
        (value,) = re.findall(r"GLOBAL\| " + name + r"\s+(\d+)", text)
        require(int(value) == (4 if "threads" in name else 1), name)
    counts = re.findall(r"ECP_COUNT (\d+) (\d+) (\d+)", text)
    builds, responses, batches = map(sum, zip(*(map(int, x) for x in counts)))
    require(builds == responses == 100, path)
    (steps,) = re.findall(r"SCF run converged in\s+(\d+)", text)
    (energy,) = re.findall(r"ENERGY\| Total FORCE_EVAL .*?\[hartree\]\s+(\S+)", text)

    def timer(name):
        (line,) = [s for s in text.splitlines() if s.split()[:1] == [name]]
        return float(line.split()[-1])

    build, force = timer("build_core_ppl"), timer("build_core_ppl_forces")
    atoms = re.findall(r"FORCES\|\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)", text)
    require([int(a[0]) for a in atoms] == list(range(1, 101)), path)
    (block,) = re.findall(
        r"STRESS\| Analytical stress tensor \[bar\].*?\n.*?\n((?:\s*STRESS\|\s+[xyz]\s+[^\n]+\n){3})",
        text,
    )
    stress = [line.split()[2:5] for line in block.strip().splitlines()]
    replay = re.findall(r"MATRIX_REPLAY (\d+) (\S+)", text)
    require(len(replay) == (0 if meta["mode"] == "fp64" else 100), path)
    meta.update(
        steps=steps,
        energy=energy,
        build=build,
        force=force,
        ppl=build + force,
        batches=batches,
        host_mib=meta["peak_kib"] / 1024,
        cublas=131000,
        forces=[float(v) for a in atoms for v in a[1:]],
        stress=[float(v) for row in stress for v in row],
        stored_bytes=8 * sum(int(n) for n, _ in replay),
        replayed=len(replay),
        max_error="",
    )
    if meta["mode"] == "verify":
        meta["max_error"] = max(float(err) for _, err in replay)
    return meta


def report():
    rows = [validate(r) for r in load("retention.csv")]
    (check,) = [r for r in rows if r["mode"] == "verify"]
    require(len(rows) == 7 and len({r["restart"] for r in rows}) == 1, "pairs")
    require(all(r["case"] == "rn100" and r["steps"] == "1" for r in rows), "SCF")
    require(float(check["max_error"]) < 2e-16, "matrix consistency")
    print(
        "B200 retained MiB, max matrix discrepancy",
        int(check["stored_bytes"]) / 2**20,
        check["max_error"],
    )
    ref = [r for r in rows if r["mode"] == "fp64"]
    for row in rows:
        stored = row["mode"] != "fp64"
        require(int(row["replayed"]) == (100 if stored else 0), "center count")
        require(
            row["stored_bytes"] == (check["stored_bytes"] if stored else "0"), "bytes"
        )
    for mode in ("fp64", "carry"):
        group = [r for r in rows if r["mode"] == mode]
        require(sorted(r["trial"] for r in group) == ["1", "2", "3"], mode)
        times = [median(r[k] for r in group) for k in ("build", "force", "ppl", "wall")]
        memory = [max(r[k] for r in group) for k in ("host_mib", "gpu_mib")]
        pairs = list(product(group, ref))
        de = max(abs(a["energy"] - b["energy"]) for a, b in pairs)
        df, ds = (
            max(abs(x - y) for a, b in pairs for x, y in zip(a[k], b[k]))
            for k in ("forces", "stress")
        )
        print(mode, *times, *memory, "dE, dF, dStress", de, df, ds)
        require(de == 0 and df < 9e-15 and ds < 1.01e-7, mode)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        report()
    else:
        entries = [collect(Path(p)) for p in sys.argv[1:]]
        writer = csv.DictWriter(sys.stdout, entries[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(entries)
