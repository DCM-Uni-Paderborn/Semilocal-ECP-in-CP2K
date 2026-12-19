"""Collect the dense Rn2 rank-switch experiment or verify the archived records."""
import csv
from decimal import Decimal as D
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
FORCES = "fx1 fy1 fz1 fx2 fy2 fz2".split()
RANKS = "parent radii s p d f g".split()
FIELDS = ["case", "mode", "step", *RANKS, "scf", "energy_ha", *FORCES, "drift_k"]
MODES = ("full", "short", "long", "up", "down")
CASES = ("md", "minus", "zero", "plus")


def require(ok, label):
    if not ok:
        raise ValueError(label)


def collect(directory, case, mode):
    path = directory / f"{case}-{mode}" / "run.log"
    log = path.read_text()
    n = 49 if case == "md" else 1
    require(log.count("PROGRAM ENDED") == 1 and "NOT converged" not in log, path)
    scf = re.findall(r"SCF run converged in\s+(\d+)", log)
    energy = re.findall(r"ENERGY\| Total FORCE_EVAL .*?\[hartree\]\s+(\S+)", log)
    forces = re.findall(r"FORCES\|\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)", log)
    drift = ["0"] + re.findall(r"MD\| Energy drift per atom \[K\]\s+(\S+)", log)
    steps = re.findall(r"MD\| Step number\s+(\d+)", log)
    trace = re.findall(r"^ *(RN_RULE|RN_HIT|RN_FULL) +([0-9 ]+)$", log, re.M)
    require(len(scf) == len(energy) == len(drift) == n, path)
    require(list(map(int, steps)) == list(range(1, n)), path)
    require([r[0] for r in forces] == ["1", "2"] * n and len(trace) == 2 * n, path)
    for i in range(n):
        (first, a), (second, b) = trace[2 * i : 2 * i + 2]
        call, *ranks = a.split()
        hit, *used = b.split()
        require((int(call), int(hit)) == (2 * i + 1, 2 * i + 2), path)
        if mode == "full":
            require(first == second == "RN_FULL" and not ranks and not used, path)
            ranks = [""] * len(RANKS)
        else:
            require((first, second) == ("RN_RULE", "RN_HIT"), path)
            require(len(ranks) == len(RANKS) and used == ranks[1:], path)
        f = [x for atom in forces[2 * i : 2 * i + 2] for x in atom[1:]]
        yield [case, mode, str(i), *ranks, scf[i], energy[i], *f, drift[i]]


def cases():
    for case in CASES:
        for mode in MODES if case == "md" else MODES[:3]:
            yield case, mode


def export(directory):
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(FIELDS)
    for case, mode in cases():
        writer.writerows(collect(directory, case, mode))


def verify():
    with (ROOT / "data/rank-switch.csv").open() as stream:
        reader = csv.DictReader(stream)
        require(reader.fieldnames == FIELDS, "column order")
        rows = list(reader)
    sequences = {}
    for case, mode in cases():
        key = case, mode
        n = 49 if case == "md" else 1
        series = [r for r in rows if (r["case"], r["mode"]) == key]
        require([int(r["step"]) for r in series] == list(range(n)), key)
        for i, r in enumerate(series):
            require(int(r["scf"]) > 0, key)
            for col in ["energy_ha", "drift_k", *FORCES]:
                r[col] = D(r[col])
                require(r[col].is_finite(), col)
            if mode == "full":
                require(not any(r[k] for k in RANKS), key)
            else:
                use_long = mode == "long" or (mode == "up" and i % 2 == 1) or (
                    mode == "down" and i % 2 == 0
                )
                expected = (59, 56, 46, 46, 46, 45, 45) if use_long else (56, 51, 45, 45, 45, 44, 43)
                require(tuple(int(r[k]) for k in RANKS) == expected, (key, i))
        sequences[key] = series
    require(len(rows) == sum(map(len, sequences.values())), "unexpected records")

    ref = sequences["md", "full"]
    maxima = {}
    for mode in MODES:
        series = sequences["md", mode]
        errors = [
            {c: a[c] - b[c] for c in ["energy_ha", "drift_k", *FORCES]}
            for a, b in zip(series, ref)
        ]
        energy = max(abs(e["energy_ha"]) for e in errors)
        force = max(abs(e[c]) for e in errors for c in FORCES)
        jump = max(abs(b[c] - a[c]) for a, b in zip(errors, errors[1:]) for c in FORCES)
        drift = max(abs(e["drift_k"]) for e in errors)
        peak = max(abs(r["drift_k"]) for r in series)
        maxima[mode] = energy, force, jump, drift
        require(round(peak, 8) == D("7.46e-6"), (mode, peak))
        require(sum(int(r["scf"]) for r in series) == 283, (mode, "SCF count"))
        print(
            "Rn2", mode, "SCF", sum(int(r["scf"]) for r in series),
            "max |dE|, |dF|, |d(delta F)|, |dDrift|, peak |drift|:",
            energy, force, jump, drift, peak,
        )

    # Compare maxima over the two switch orders and the two fixed selections.
    switched = [max(a, b) for a, b in zip(maxima["up"], maxima["down"])]
    fixed_jump = max(maxima["short"][2], maxima["long"][2])
    fixed_drift = max(maxima["short"][3], maxima["long"][3])
    require(round(switched[3] * D("1e9"), 1) == D("13.5"), "alternating energy error (nK)")
    require(round(fixed_drift * D("1e9"), 1) == D("7.3"), "fixed energy error (nK)")
    require([f"{v:.2E}" for v in switched[:3]] == ["1.31E-13", "3.46E-14", "4.30E-14"], switched)
    require(f"{fixed_jump:.2E}" == "5.00E-14", fixed_jump)

    # CP2K's conversion factor (src/common/physcon.F). The force is -dE/dz.
    h = D("0.0001") / D("0.52917720859")
    for left, right in [
        ("full", "full"), ("short", "short"), ("long", "long"),
        ("short", "long"), ("long", "short"),
    ]:
        fd = (
            sequences["minus", left][0]["energy_ha"]
            - sequences["plus", right][0]["energy_ha"]
        ) / (2 * h)
        # A unique reference force even when the two displaced rules differ.
        residual = fd - sequences["zero", "full"][0]["fz2"]
        if left != right:
            require(abs(residual) < D("3.2e-10"), (left, right, residual))
        if left == right == "full":
            require(round(abs(residual), 11) == D("2.3e-10"), residual)
        print("Rn2 FD", left, right, "residual vs full Fz2 (Ha/bohr)", f"{residual:.6E}")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        verify()
    else:
        export(Path(sys.argv[1]))
