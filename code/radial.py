"""Collect the Rn2 prefix scan and trajectories or verify the archived records."""

import csv
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MODES = ("uncompressed", "default", "budget", "compact", "spectral", "unionqr")
XYZ = [f"{i}{d}" for i in (1, 2) for d in "xyz"]


def require(ok, label):
    if not ok:
        raise ValueError(label)


def contraction(ranks):
    return sum((2 * l + 1) * int(k) for l, k in enumerate(ranks))


def write(rows):
    out = csv.DictWriter(sys.stdout, rows[0], lineterminator="\n")
    out.writeheader()
    out.writerows(rows)


def scan(path):
    text = path.read_text()
    require("PROGRAM ENDED" in text, path)
    blocks = re.split(r"RADIAL_PREFIX\s+(\d+)\s+(\S+)", text)[1:]
    rows = []
    for k, residual, tail in zip(blocks[::3], blocks[1::3], blocks[2::3]):
        ranks = re.findall(r"RADIAL_PICK\s+\d+\s+(\d+)", tail)
        rows.append(
            dict(
                build=1 + len(rows) // 59,
                nodes=k,
                residual=residual,
                ranks=" ".join(ranks),
            )
        )
    write(rows)


def spectral_scan(path):
    text = path.read_text()
    require("PROGRAM ENDED" in text, path)
    trials = re.findall(r"RADIAL_TRIAL\s+(\d+)\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)", text)
    subsets = re.findall(r"RADIAL_SET +([0-9 ]+)", text)
    direct = re.findall(r"RADIAL_QR_SET +([0-9 ]+)", text)
    used = re.findall(r"RADIAL_USED\s+(\d+)", text)
    require(
        len(trials) == 80 and len(subsets) == len(direct) == 40 and len(used) == 8, path
    )
    rows = []
    for i, subset in enumerate(subsets):
        qr, svd = trials[2 * i : 2 * i + 2]
        require(
            qr[0] == "1" and svd[0] == "2" and qr[1] == svd[1] and qr[4] == svd[4], i
        )
        rows.append(
            dict(
                build=1 + i // 20,
                nodes=qr[1],
                l=i % 5,
                qr_rank=qr[2],
                svd_rank=svd[2],
                qr_bound=qr[3],
                svd_bound=svd[3],
                allowance=qr[4],
                qr_indices=" ".join(direct[i].split()),
                svd_indices=" ".join(subset.split()),
            )
        )
    for j, count in enumerate(used):
        require(
            len({x for s in subsets[5 * j : 5 * j + 5] for x in s.split()})
            == int(count),
            j,
        )
    write(rows)


def trajectory(mode, path):
    text = (path / "md.log").read_text()
    require("PROGRAM ENDED" in text and text.count("SCF run converged") == 241, mode)
    energy = re.findall(r"ENERGY\| Total FORCE_EVAL .*?\[hartree\]\s+(\S+)", text)
    drift = ["0"] + re.findall(r"MD\| Energy drift per atom \[K\]\s+(\S+)", text)
    force = re.findall(r"FORCES\|\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)", text)
    pos = (path / "radial-pos-1.xyz").read_text().splitlines()
    nodes = re.findall(r"RADIAL_SHARED\s+(\d+)", text)
    picks = re.findall(r"RADIAL_PICK\s+\d+\s+(\d+)", text)
    require(len(nodes) == (0 if mode == "uncompressed" else 482), mode)
    require(len(picks) == 5 * len(nodes), mode)
    if mode in ("spectral", "unionqr"):
        selector, count = (2, 53) if mode == "spectral" else (1, 51)
        sets = [s.split() for s in re.findall(r"RADIAL_SET +([0-9 ]+)", text)]
        require(len(sets) == 5 * len(nodes), mode)
        require(sets == sets[:5] * len(nodes), "channel indices changed")
        require(len({x for s in sets[:5] for x in s}) == count, mode)
        require(
            re.findall(r"RADIAL_USED\s+(\d+)", text) == [str(count)] * len(nodes), mode
        )
        require(
            re.findall(r"RADIAL_PICK\s+(\d+)\s+\d+", text)
            == [str(selector)] * len(sets),
            mode,
        )
    require(len(energy) == len(drift) == 241 and len(pos) == 964, mode)
    require([a[0] for a in force] == ["1", "2"] * 241, mode)
    for i, e in enumerate(energy):
        require(int(pos[4 * i + 1].split(",")[0].split("=")[1]) == i, i)
        row = dict(mode=mode, step=i, energy_Ha=e, drift_K=drift[i])
        for j, stage in enumerate(("first", "second")):
            b = 2 * i + j
            row[stage] = " ".join(nodes[b : b + 1] + picks[5 * b : 5 * b + 5])
        xyz = [x for a in pos[4 * i + 2 : 4 * i + 4] for x in a.split()[1:]]
        f = [x for a in force[2 * i : 2 * i + 2] for x in a[1:]]
        row.update(zip(("r" + a for a in XYZ), xyz))
        row.update(zip(("f" + a for a in XYZ), f))
        yield row


def verify():
    with (ROOT / "data/rn-prefix.csv").open() as stream:
        scan_rows = list(csv.DictReader(stream))
    require(len(scan_rows) == 118, "two scans")
    for build in ("1", "2"):
        rows = [r for r in scan_rows if r["build"] == build]
        require([int(r["nodes"]) for r in rows] == list(range(1, 60)), build)
        selected = []
        for r in rows:
            k = int(r["nodes"])
            ranks = r["ranks"].split()
            error = float(r["residual"])
            require(math.isfinite(error) and error >= 0, k)
            require(len(ranks) == (5 if error <= 1e-12 else 0), k)
            if ranks:
                selected.append((k, contraction(ranks)))
        require(
            [float(r["residual"]) for r in rows[54:56]]
            == [1.1170476186470673e-12, 4.3911244011253715e-13],
            build,
        )
        print("Build", build, "nodes and rows", selected)
        require(selected[0] == min(selected, key=lambda a: a[1]) == (56, 1085), build)

    with (ROOT / "data/rn-spectral.csv").open() as stream:
        trials = list(csv.DictReader(stream))
    require(len(trials) == 40, "spectral comparisons")
    for build in ("1", "2"):
        for n in range(56, 60):
            part = [r for r in trials if r["build"] == build and int(r["nodes"]) == n]
            require([int(r["l"]) for r in part] == list(range(5)), (build, n))
            for r in part:
                for method in ("qr", "svd"):
                    require(
                        0 <= float(r[method + "_bound"]) <= float(r["allowance"]), r
                    )
                    indices = list(map(int, r[method + "_indices"].split()))
                    require(
                        len(set(indices)) == len(indices) == int(r[method + "_rank"]), r
                    )
                    require(min(indices) > 0 and max(indices) <= n, r)
            union = tuple(
                len({i for r in part for i in r[key].split()})
                for key in ("qr_indices", "svd_indices")
            )
            require(union == [(51, 53), (52, 54), (54, 56), (56, 56)][n - 56], union)
            qr = [int(r["qr_rank"]) for r in part]
            svd = [int(r["svd_rank"]) for r in part]
            require(all(x <= y for x, y in zip(qr, svd)), (qr, svd))
            require(
                (contraction(qr), contraction(svd))
                == [(1085, 1085), (1102, 1109), (1109, 1112), (1127, 1127)][n - 56],
                n,
            )
            print(
                "Build",
                build,
                "common nodes",
                n,
                "direct QR, SVD",
                contraction(qr),
                contraction(svd),
                "distinct radii",
                union,
            )

    with (ROOT / "data/rn-nve.csv").open() as stream:
        records = list(csv.DictReader(stream))
    require(len(records) == 241 * len(MODES), "frame count")
    for mode, expected in zip(
        MODES,
        (
            "",
            "59 50 50 50 49 48",
            "59 46 46 46 44 45",
            "56 44 45 44 44 42",
            "56 44 45 44 44 42",
            "56 44 45 44 44 42",
        ),
    ):
        rows = [r for r in records if r["mode"] == mode]
        require([int(r["step"]) for r in rows] == list(range(241)), mode)
        require({r[s] for r in rows for s in ("first", "second")} == {expected}, mode)
        coords = [[float(r["r" + a]) for a in XYZ] for r in rows]
        distances = [math.dist(c[:3], c[3:]) for c in coords]
        forces = [tuple(float(r["f" + a]) for a in XYZ) for r in rows]
        energy = [float(r["energy_Ha"]) for r in rows]
        drift = [float(r["drift_K"]) for r in rows]
        require(all(map(math.isfinite, distances + energy + drift)), mode)
        require(all(math.isfinite(x) for f in forces for x in f), mode)
        if mode == "uncompressed":
            f0, e0, d0, c0 = forces, energy, drift, coords
            print("Rn distance range (angstrom)", min(distances), max(distances))
        errors = [[x - y for x, y in zip(f, g)] for f, g in zip(forces, f0)]
        df = max(abs(x) for e in errors for x in e)
        jump = max(abs(x - y) for a, b in zip(errors, errors[1:]) for x, y in zip(a, b))
        de = max(abs(x - y) for x, y in zip(energy, e0))
        dd = max(abs(x - y) for x, y in zip(drift, d0))
        dx = max(abs(x - y) for a, b in zip(coords, c0) for x, y in zip(a, b))
        require(dx == 0 and round(max(map(abs, drift)), 5) == 0.00353, mode)
        if mode == "compact":
            require(
                de <= 4.7e-14 and df <= 1.25e-13 and jump <= 2.41e-13 and dd < 7.3e-9,
                mode,
            )
        if mode in ("unionqr", "spectral"):
            require(
                de < 8e-14 and df < 1.34e-13 and jump < 2.53e-13 and dd < 1.2e-8,
                mode,
            )
        print(
            mode,
            "rows",
            contraction(expected.split()[1:]) if expected else "panels",
            "max |drift|, final [K]",
            max(map(abs, drift)),
            drift[-1],
            "dE dF dStep dDrift dCoord",
            de,
            df,
            jump,
            dd,
            dx,
        )


if __name__ == "__main__":
    if len(sys.argv) == 1:
        verify()
    elif sys.argv[1] == "scan":
        scan(Path(sys.argv[2]))
    elif sys.argv[1] == "spectral":
        spectral_scan(Path(sys.argv[2]))
    else:
        require(len(sys.argv) == len(MODES) + 1, MODES)
        write([r for m, p in zip(MODES, sys.argv[1:]) for r in trajectory(m, Path(p))])
