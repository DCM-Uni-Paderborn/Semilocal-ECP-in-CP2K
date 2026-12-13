"""Relink only the validation binary, leaving CP2K's build files untouched."""

from pathlib import Path
import subprocess
import shlex

cmd = subprocess.check_output(
    ["ninja", "-C", "cpu", "-t", "commands", "bin/cp2k.psmp"], text=True
).splitlines()[-1]
args = shlex.split(cmd)
assert args[:2] == [":", "&&"] and args[-2:] == ["&&", ":"]
args = args[2:-2]
args[args.index("bin/cp2k.psmp")] = "../libecpint.psmp"
args = [a for a in args if "--dependency-file=" not in a]
args.extend(
    [
        "-Wl,--wrap=libgrpp_type2_integrals_",
        "../primitive/bridge.o",
        "../prefix/lib/libecpint.a",
        "-lstdc++",
        "-lm",
    ]
)
subprocess.run(args, cwd=Path("cpu"), check=True)
