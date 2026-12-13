"""Recompute the reported medians and validation bounds. Python 3.9+, no dependencies."""
import csv
import hashlib
from decimal import Decimal
from math import isclose, isfinite
from pathlib import Path
from statistics import median

root = Path(__file__).resolve().parent


def rows(file):
    with (root / "data" / file).open(newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, label):
    if not condition:
        raise ValueError(label)


for group in ("cpu/small", "cpu/large", "h100/placement", "h100/calibration", "h100/selection"):
    by_method = {}
    seeds = {}
    for rec in rows(group + "/runs.csv"):
        key = rec["case"]
        method = rec["name"].rsplit("-", 1)[0]
        inp = (root / "inputs" / (key + ".inp")).read_bytes()
        require(hashlib.sha256(inp).hexdigest() == rec["input_sha256"], group + ": input " + key)
        require(seeds.setdefault(key, rec["restart_sha256"]) == rec["restart_sha256"], "restart " + key)
        by_method.setdefault((key, method), []).append(rec)
    for rec in rows(group + "/summary.csv"):
        key = rec["case"]
        if "method" in rec:
            methods = [rec["method"]]
        else:
            methods = ["cpu", "cuda"] + (["auto"] if "auto_ppl" in rec else [])
        for method in methods:
            trials = by_method.pop((key, method))
            prefix = "" if "method" in rec else method + "_"
            if group != "h100/calibration":
                require(len(trials) == 3, "missing trial " + key)
            for column in ("ppl", "wall", "rss", "gpu"):
                values = [float(t[column]) for t in trials]
                value = max(values) if column in ("rss", "gpu") else median(values)
                require(isclose(value, float(rec[prefix + column])), (group, key, method, column))
            print(group, key, method, "potential", rec[prefix + "ppl"], "wall", rec[prefix + "wall"])
        if group == "h100/selection":
            choice = "cpu" if float(rec["score"]) < 2**21 else "cuda"
            winner = min(("cpu", "cuda"), key=lambda m: float(rec[m + "_ppl"]))
            require(choice == winner == rec["choice"], key)
    require(not by_method, list(by_method))

primitive = {r["method"]: float(r["ppl"]) for r in rows("comparison.csv") if r["case"] == "sbh64"}
require(round(primitive["libgrpp"], 1) == 395.3, "primitive libgrpp time")
require(round(primitive["libecpint"], 2) == 19.16, "primitive libecpint time")
trajectory = {r["method"]: r for r in rows("nve100.csv")}
for method in ("gaunt", "libecpint"):
    r = trajectory[method]
    require(int(r["steps"]) == 200 and float(r["max_diff_total"]) == 0, "ICl trajectory")
    require(round(float(r["range_ha"]), 8) == 2.78e-6, "ICl energy range")

operators = rows("operators.csv")
checks = rows("regressions.csv")
for build, soc, count in (("scalar", False, 41), ("extended", False, 44), ("extended", True, 38)):
    subset = [
        r for r in checks
        if r["build"] == build and r["suite"].startswith("regtest-soc-") == soc
    ]
    require(len(subset) == count and all(r["result"] == "OK" for r in subset), (build, soc))
    print(build, "spin-orbit" if soc else "ECP/UPF", count, "checks")

for platform in ("CPU", "H100"):
    block = [rec for rec in operators if rec["platform"] == platform]
    require(len({(r["file"], r["Z"]) for r in block}) == 9, platform)
    for columns, bound in [(("max_scalar",), 1.13e-13), (("max_x", "max_y", "max_z"), 2.36e-14)]:
        values = [float(row[col]) for row in block for col in columns]
        require(all(isfinite(v) and 0 <= v < bound for v in values), platform)
        print(platform, columns, max(values))

molecules = rows("molecules.csv")
for system in ("water", "cs", "kcs"):
    block = [rec for rec in molecules if rec["case"] == system]
    energies = [Decimal(r["energy_ha"]) for r in block]
    require({r["platform"] for r in block} == {"CPU", "H100"}, system)
    require(len({r["steps"] for r in block}) == 1, system)
    require(max(energies) - min(energies) < Decimal("2e-13"), system)

hydrogen = {r["case"]: r for r in molecules if r["atom"] == "2"}
fd = (Decimal(hydrogen["minus"]["energy_ha"]) - Decimal(hydrogen["plus"]["energy_ha"])) / Decimal("0.0004")
error = abs(fd - Decimal(hydrogen["gapw"]["fy"]))
print("GAPW H2O force error (Ha/bohr)", error)
require(error < Decimal("2.3e-8"), "force")
