"""Relink the centre kernel with CP2K's actual build flags and optional bounds checks."""

from pathlib import Path
import shlex
import subprocess
import sys

out = Path("variants") / sys.argv[1]
(Path("cpu") / out).mkdir(parents=True, exist_ok=True)
flags = ["-O1", "-fcheck=all", "-fbacktrace"] if "--debug" in sys.argv else []


def run(cmd):
    subprocess.run(cmd, check=True, cwd="cpu")


def commands(name):
    target = f"bin/{name}.psmp"
    lines = subprocess.check_output(
        ["ninja", "-C", "cpu", "-t", "commands", target], text=True
    ).splitlines()
    args = shlex.split(lines[-1])[2:-2]
    args[args.index(target)] = str(out / (name + ".psmp"))
    return lines, [x for x in args if "--dependency-file=" not in x]


src0 = Path("center/src/pseudopotentials/semilocal_ecp.F").read_text()
src0 = src0.replace(
    "CALL projector_angular_factors(plan%angular, degree, site%r, site%angular, site%shift)",
    "CONTINUE",
)
src0 = src0.replace(
    "      ALLOCATE (boundaries(0:1))",
    """      CALL contracted(center,pot,forces,atom_energy)
      RETURN
      ALLOCATE (boundaries(0:1))""",
)
src0 = src0.replace(
    "CONTAINS\n", "CONTAINS\n" + Path("trial/contracted.inc").read_text() + "\n", 1
)
(Path("cpu") / out / "semilocal_ecp.F").write_text(src0)
run(
    [
        "g++",
        "-std=c++17",
        "-O3",
        "-DNDEBUG",
        "-I../prefix/include",
        "-c",
        "../trial/contracted.cpp",
        "-o",
        str(out / "reference.o"),
    ]
)


def compile_one(lines, name):
    (cmd,) = [x for x in lines if " -c " in x and x.endswith("/" + name + ".o")]
    args = shlex.split(cmd)
    if "-Jsrc/mod_files" in args:
        args[args.index("-Jsrc/mod_files")] = "-J" + str(out)
    args.insert(1, "-I" + str(out))
    args.remove("-fpreprocessed")
    args.insert(1, f'-D__SHORT_FILE__="{name}"')
    args.insert(1, "-I../cp2k/src/pseudopotentials")
    src = Path("../center/src")
    if name != "core_ppl.F":
        src = src / "pseudopotentials"
    args[args.index("-c") + 1] = str(out / name)
    args[-1] = str(out / (name + ".o"))
    run(args + flags)
    return args[-1]


lines, exe = commands("cp2k")
objs = [compile_one(lines, "semilocal_ecp.F"), str(out / "reference.o")]
i = exe.index("lib/libcp2k.a")
run(exe[:i] + objs + exe[i:] + ["../prefix/lib/libecpint.a", "-lstdc++", "-lm"])
