"""Recompute the reported medians and validation bounds. Python 3.9+, no dependencies."""
import csv
import hashlib
import json
from decimal import Decimal
from math import isclose, isfinite
from pathlib import Path
import runpy
from statistics import median
import subprocess
import sys

root = Path(__file__).resolve().parent


def rows(file):
    with (root / "data" / file).open(newline="") as stream:
        return list(csv.DictReader(stream))


def require(condition, label):
    if not condition:
        raise ValueError(label)


radial = json.loads((root / "versions.json").read_text())["radial_reuse"]
bundle = (root / "code/radial-base.bundle").read_bytes()
require(hashlib.sha256(bundle).hexdigest() == radial["bundle_sha256"], "radial base bundle")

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

primitive = {r["method"]: r for r in rows("comparison.csv") if r["case"] == "sbh64"}
require(round(float(primitive["libgrpp"]["ppl"]), 1) == 395.3, "primitive libgrpp time")
require(round(float(primitive["libecpint"]["ppl"]), 2) == 19.16, "primitive libecpint time")

# The main CPU series uses ratios of independently verified three-run medians.
cpu = {
    (r["case"], r["method"]): r
    for group in ("small", "large")
    for r in rows(f"cpu/{group}/summary.csv")
}
offload = {(r["case"], r["method"]): float(r["ppl"]) for r in rows("h100/placement/summary.csv")}
for key, cpu_ratio, gpu_ratio in (
    ("sbh8", 1.36, 0.93),
    ("sbh16", 1.43, 1.22),
    ("sbh32", 1.42, 1.44),
    ("sbh64", 1.42, 1.58),
    ("rn36", 4.10, 5.08),
):
    before, after = cpu[key, "contracted"], cpu[key, "gaunt"]
    speedup = float(before["ppl"]) / float(after["ppl"])
    saving = 100 * (1 - float(after["wall"]) / float(before["wall"]))
    host_to_device = offload[key, "cpu"] / offload[key, "cuda"]
    require(round(speedup, 2) == cpu_ratio, key + " vs contracted libecpint")
    require(round(host_to_device, 2) == gpu_ratio, key + " H100 vs host")
    if key == "rn36":
        require(round(saving, 1) == 13.9, "Rn36 wall-time reduction")
    print(key, "vs contracted libecpint", round(speedup, 2), "wall saving (%)", round(saving, 2),
          "H100 vs host", round(host_to_device, 2))
for column, digits, expected in (("ppl", 0, 550), ("wall", 1, 9.8)):
    ratio = float(primitive["libgrpp"][column]) / float(cpu["sbh64", "gaunt"][column])
    require(round(ratio, digits) == expected, "SbH3 vs libgrpp " + column)
    print("sbh64 vs libgrpp", column, "speedup", round(ratio, 2))

# One additional matched pair, independent of the three-run libecpint medians.
original, center = rows("cpu/rn36-libgrpp.csv")
require((original["method"], center["method"]) == ("libgrpp", "center_wise"), "Rn36 methods")
require(original["restart_sha256"] == center["restart_sha256"] != "", "Rn36 restart")
energy_difference = abs(Decimal(original["energy_ha"]) - Decimal(center["energy_ha"]))
require(energy_difference == Decimal("1.706e-12"), "Rn36 energy agreement")
rn_input = hashlib.sha256((root / "inputs/rn36.inp").read_bytes()).hexdigest()
rn_basis = runpy.run_path(str(root / "code/basis.py"))["measurement_digest"]()
for rec in (original, center):
    require(rec["input_sha256"] == rn_input and rec["basis_potential_sha256"] == rn_basis, "Rn36 input")
    require(rec["scf_steps"] == "2", "Rn36 SCF steps")
    rec["ppl"] = Decimal(rec["build_core_ppl_s"]) + Decimal(rec["build_core_ppl_forces_s"])
for column, digits, reported in (("ppl", -2, 8000), ("wall_s", 0, 400)):
    ratio = Decimal(original[column]) / Decimal(center[column])
    require(round(ratio, digits) == reported, "Rn36 " + column)
    print("Rn36 vs libgrpp", column, "speedup", round(ratio, 2))
rn_forces = rows("cpu/rn36-forces.csv")
require([int(r["atom"]) for r in rn_forces] == list(range(1, 37)), "Rn36 atom order")
rn_error = max(
    abs(Decimal(r["libgrpp_" + axis]) - Decimal(r["center_wise_" + axis]))
    for r in rn_forces for axis in "xyz"
)
require(rn_error == Decimal("2.393e-14"), "Rn36 force agreement")
print("Rn36 vs libgrpp maximum force error (Ha/bohr)", rn_error)

trajectory = {r["method"]: r for r in rows("nve100.csv")}
for method in ("gaunt", "libecpint"):
    r = trajectory[method]
    require(int(r["steps"]) == 200 and float(r["max_diff_total"]) == 0, "ICl trajectory")
    require(round(float(r["range_ha"]), 8) == 2.78e-6, "ICl energy range")

for row in rows("units.csv"):
    maximum = max(float(row[f"overlap_{n}"]) for n in range(1, 6))
    require(maximum == {"CPU": 5.928e-12, "H100": 3.248e-12}[row["platform"]], row)
    require(float(row["response"]) < 2.1e-9, row)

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

qr = rows("qr.csv")
for platform, expected in (("CPU", (4.152, 1.335)), ("H100", (0.345, 0.312))):
    for mode, seconds in zip(("original", "qr"), expected):
        pair = [r for r in qr if r["platform"] == platform and r["mode"] == mode]
        require(len(pair) == 3 and {r["rep"] for r in pair} == {"1", "2", "3"}, mode)
        require(all(r["steps"] == "1" for r in pair), "QR restart")
        require(all(r["rank"] == ("59/59" if mode == "qr" else "") for r in pair), "rank")
        times = [float(r["ecp_s"]) for r in pair]
        total = [float(r["cp2k_s"]) for r in pair]
        memory = median(int(r["gpu_mib"]) for r in pair)
        require(round(median(times), 3) == seconds, (platform, mode, times))
        if platform == "CPU":
            require(median(total) == (13.512 if mode == "qr" else 16.328), "CPU timer")
        else:
            require(memory == (1996 if mode == "qr" else 2316), "device memory")
        print(platform, mode, "semilocal", median(times), "total", median(total), "GPU MiB", memory)
require(max(abs(float(r["dE"])) for r in qr) < 4.6e-12, "QR energy")

records = rows("upf.csv")
upf = {(r["program"], r["platform"], r["input"]): r for r in records}
require(len(upf) == len(records) == 27, "BrCl record count")
for r in records:
    require((root / "upf" / r["input"]).is_file(), r["input"])
    require(int(r["steps"]) > 0 and isfinite(float(r["energy_ha"])), "BrCl energy")


def value(name, field="energy_ha", code="CP2K", device="CPU"):
    return Decimal(upf[code, device, name][field])


matched = ["pd-b1", "pd-b2", "pd-b3c", "nl-pt", "nl-pt-kp", "nl-sc", "nl-sc-kp"]
for fields, tol in (
    (["energy_ha"], "9e-14"),
    ([a + "_f" + i for a in ("cl", "br") for i in "xyz"], "1.1e-11"),
    (["s" + i + j for i in "xyz" for j in "xyz"], "3.1e-7"),
):
    errors = [
        abs(value(name + ".inp", field) - value(name + ".inp", field, device="H100"))
        for name in matched for field in fields
    ]
    require(max(errors) < Decimal(tol), fields)
    print("BrCl CPU vs H100", fields[0], "and related components", max(errors))

for base in ("nl-pt", "nl-sc"):
    force = (value(base + "-zm.inp") - value(base + "-zp.inp")) * Decimal("0.52917720859") / Decimal("2e-4")
    hartree = Decimal(2) * Decimal("10973731.568527") * Decimal("6.62606896e-34") * 299792458
    stress = (value(base + "-shrink.inp") - value(base + "-grow.inp")) * hartree
    stress /= Decimal("4e-5") * Decimal("7e-10")**3 * Decimal("1e5")
    df = abs(force - value(base + ".inp", "cl_fz"))
    ds = abs(stress - value(base + ".inp", "szz"))
    require(df < Decimal("3.2e-9") and ds < Decimal("0.0018"), (base, df, ds))
    if base == "nl-pt":
        old = abs(force - value(base + ".inp", "cl_fz", "CP2K-control"))
        require(Decimal("1.13e-4") < old < Decimal("1.15e-4"), "moving-core control")
    print("BrCl central differences", base, "force and stress errors", df, ds)

for code, stem, ext, target in (("QE", "nl-qe", ".in", "0.077"), ("SIRIUS", "pd-pw", ".json", "0.204")):
    high = value(stem + "10" + ext, code=code)
    low = value(stem + "8" + ext, code=code)
    require(Decimal("1.1e-5") < low - high < Decimal("1.2e-5"), "plane-wave cutoff")
    differences = [(value(name + ".inp") - high) * 1000 for name in matched[:3]]
    require(round(differences[-1], 3) == Decimal(target), code)
    print("BrCl CP2K minus", code, "in mHa", *differences)

def verify_rule_reuse():
    timings = rows("rule-timings.csv")
    require(len(timings) == 24, "rule timing count")
    inputs = {"sbh64": "sbh64-rule.inp", "rn150": "rn150.inp"}
    # Matrix + forces, CP2K total, then the adaptive grid sort (s).
    expected = {
        ("sbh64", "CPU"): ("0.962", "0.472", "21.743", "21.153", "5.303"),
        ("sbh64", "B200"): ("0.558", "0.440", "20.052", "19.929", "4.919"),
        ("rn150", "CPU"): ("1.214", "1.102", "9.959", "9.823", "1.761"),
        ("rn150", "B200"): ("0.856", "0.841", "8.769", "8.765", "1.703"),
    }
    starts = {}
    basis = runpy.run_path(str(root / "code/basis.py"))["measurement_digest"]()
    for (system, platform), targets in expected.items():
        inp = hashlib.sha256((root / "inputs" / inputs[system]).read_bytes()).hexdigest()
        potential, total = [], []
        for rule in ("base", "adaptive"):
            runs = [r for r in timings if (r["system"], r["platform"], r["rule"]) == (system, platform, rule)]
            require(sorted(r["replicate"] for r in runs) == ["1", "2", "3"], "rule replicates")
            for r in runs:
                require(r["input_sha256"] == inp and r["basis_sha256"] == basis, system)
                seed = r["restart_sha256"]
                require(len(seed) == 64 and starts.setdefault(system, seed) == seed, "rule restart")
                require(r["scf_steps"] == ("2" if system == "sbh64" else "1"), "rule SCF")
            potential.append(median(Decimal(r["matrix_s"]) + Decimal(r["forces_s"]) for r in runs))
            total.append(median(Decimal(r["total_s"]) for r in runs))
            if rule == "adaptive":
                sort_time = median(Decimal(r["sort_s"]) for r in runs)
        values = (*potential, *total, sort_time)
        require(values == tuple(map(Decimal, targets)), (system, platform, values))
        print("Rule timings", system, platform, *values)

    md = rows("rule-md.csv")
    require(len(md) == 98, "rule trajectory length")
    runs = [[r for r in md if r["state"] == label] for label in ("rebuild", "retain")]
    for run in runs:
        require([int(r["step"]) for r in run] == list(range(49)), "rule MD steps")
        require(sum(int(r["scf_steps"]) for r in run) == 283, "rule MD SCF count")
        peak = max(abs(Decimal(r["drift_k_per_atom"])) for r in run[1:])
        require(round(peak, 8) == Decimal("0.00000746"), "rule MD peak drift")
    for fields, bound in ((["energy_ha"], 2.85e-14), (["fx1", "fy1", "fz1", "fx2", "fy2", "fz2"], 2.94e-14)):
        differences = [abs(float(a[k]) - float(b[k])) for a, b in zip(*runs) for k in fields]
        require(all(x < bound for x in differences), "rule MD " + fields[0])
        print("Rule MD", fields[0], len(differences), max(differences))
    trace = (root / "data/rule-trace.txt").read_text().splitlines()
    require(trace == ["RADIAL_BUILD 51 T"] + ["RADIAL_HIT 51 T"] * 97, "rule trace")


verify_rule_reuse()
runpy.run_path(str(root / "code/b200/verify.py"), run_name="__main__")
for script in ("radial.py", "rank-switch.py", "b200/retention.py"):
    subprocess.run([sys.executable, "-B", str(root / "code" / script)], check=True)
