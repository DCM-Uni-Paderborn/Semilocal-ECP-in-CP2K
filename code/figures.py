"""Recreate the three numeric figure tables from archived observations."""

import argparse
import csv
from decimal import Decimal as D
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1] / "data"
SYSTEMS = ("sbh8", "sbh16", "sbh32", "sbh64", "rn36")


def rows(name):
    with (DATA / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def performance():
    """Compare methods independently, never times on different machines."""
    host = rows("cpu/small/runs.csv") + rows("cpu/large/runs.csv")
    device = rows("h100/placement/runs.csv")
    yield "row cpu gpu cpuwall gpuwall"
    for index, system in enumerate(SYSTEMS):
        speed, saving = [], []
        for runs, before, after in ((host, "contracted", "gaunt"), (device, "cpu", "cuda")):
            def middle(mode, key):
                sample = [D(r[key]) for r in runs
                          if r["case"] == system and r["name"].rsplit("-", 1)[0] == mode]
                if len(sample) != 3 or min(sample) <= 0:
                    raise ValueError((system, mode, key))
                return median(sample)

            speed.append(middle(before, "ppl") / middle(after, "ppl"))
            saving.append(100 * (1 - middle(after, "wall") / middle(before, "wall")))
        yield str(index) + " " + " ".join(f"{n:.6f}" for n in speed + saving)


def stability():
    """Compare the two fixed and the two alternating trajectories at equal steps."""
    modes = ("full", "short", "long", "up", "down")
    series = {mode: {} for mode in modes}
    for r in rows("rank-switch.csv"):
        if r["case"] == "md":
            series[r["mode"]][int(r["step"])] = r
    if any(sorted(run) != list(range(49)) for run in series.values()):
        raise ValueError("Incomplete Rn2 trajectory")
    forces = ("fx1", "fy1", "fz1", "fx2", "fy2", "fz2")
    ref = series["full"]
    yield "fs energy fixedE switchE fixedF switchF"
    for i in range(49):
        def error(mode, step, key):
            return D(series[mode][step][key]) - D(ref[step][key])

        values = [D(ref[i]["drift_k"]) * D("1e6")]
        groups = (("short", "long"), ("up", "down"))
        for group in groups:
            values.append(max(abs(error(m, i, "drift_k")) for m in group) * D("1e9"))
        for group in groups:
            # There is no increment at the initial configuration.
            if i:
                values.append(max(abs(error(m, i, f) - error(m, i - 1, f))
                                  for m in group for f in forces) * D("1e14"))
            else:
                values.append(D("NaN"))
        yield f"{i / 2:.1f} " + " ".join(f"{v:.7f}" if v.is_finite() else "nan" for v in values)


def placement():
    yield "score ratio"
    order = ("rd8", "sb4", "sbh8", "sb12", "rd4", "sbh32", "rn16")
    samples = {r["case"]: r for r in rows("h100/selection/summary.csv")}
    for name in order:
        r = samples[name]
        score = D(r["score"]) / 10**6
        ratio = D(r["cpu_ppl"]) / D(r["cuda_ppl"])
        yield f"{score:.6f} {ratio:.8f}"


TABLES = {"performance": performance, "stability": stability, "placement": placement}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--table", choices=TABLES, help="print one space-delimited table")
    group.add_argument("--check", type=Path, help="check the three .dat files in this directory")
    args = parser.parse_args()
    if args.table:
        print(*TABLES[args.table](), sep="\n")
    else:
        for name, generate in TABLES.items():
            path = args.check / (name + ".dat")
            if path.read_text().splitlines() != list(generate()):
                raise SystemExit(f"Figure data mismatch: {path.name}")
            print(f"{path.name}: verified")
