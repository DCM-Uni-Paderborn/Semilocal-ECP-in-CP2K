"""Retrieve only the five input files and the independent reference reader."""
import hashlib
import json
from pathlib import Path
import urllib.request

here = Path(__file__).resolve().parent
version = json.loads((here.parent / "versions.json").read_text())["libgrpp_examples"]
base = f"https://raw.githubusercontent.com/aoleynichenko/libgrpp/{version}"
for name, checksum in json.loads((here / "checksums.json").read_text()).items():
    dest = here / name
    if dest.exists():
        if hashlib.sha256(dest.read_bytes()).hexdigest() != checksum:
            raise ValueError(f"{name} has been modified locally")
        continue
    path = f"test/{dest.stem}/ecp.inp" if name.endswith(".grpp") else f"test_libgrpp_c/{name}"
    with urllib.request.urlopen(f"{base}/{path}", timeout=30) as response:
        data = response.read().decode().rstrip() + "\n"
    if name == "rpp.h":
        data = data.replace("../libgrpp/libgrpp.h", "libgrpp.h")
    raw = data.encode()
    if hashlib.sha256(raw).hexdigest() != checksum:
        raise ValueError(f"Unexpected data for {path}")
    with dest.open("xb") as stream:
        stream.write(raw)
    print(name, "verified")
