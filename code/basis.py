"""Recover the historical measurement input exactly, including its obsolete comment."""

import hashlib
from pathlib import Path

FILE = Path(__file__).resolve().parents[1] / "inputs/ECP_BASIS_POT"
ORIGINAL = b"""#   Basis set: CRENBL
# Description: CRENBL designed for use with small core potentials
#        Role: orbital
#     Version: 0  (Data from the Original Basis Set Exchange)
"""
CORRECTED = """# Combined CP2K input: Stuttgart RLC (Rn), def2-SVP (Sb, H), LANL2DZ (Cl, I).
# Rn basis and 78-electron ECP: Küchle et al., doi:10.1080/00268979100102941.
""".encode("utf-8")


def measurement_input():
    current = FILE.read_bytes()
    if current.count(CORRECTED) != 1:
        raise ValueError("Unexpected ECP basis header")
    return current.replace(CORRECTED, ORIGINAL, 1)


def measurement_digest():
    return hashlib.sha256(measurement_input()).hexdigest()


if __name__ == "__main__":
    import sys

    sys.stdout.buffer.write(measurement_input())
