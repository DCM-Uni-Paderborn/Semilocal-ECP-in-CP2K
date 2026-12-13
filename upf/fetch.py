"""Fetch only the two pinned PseudoDojo UPF files used in the BrCl comparison."""
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

here = Path(__file__).resolve().parent
revision = json.loads((here.parent / "versions.json").read_text())["pseudodojo_fr"]
source = "https://raw.githubusercontent.com/PseudoDojo/ONCVPSP-PBE-FR-PDv0.4"
checksums = {
    "Br": "20a4fbc5adf082802938d7939033b6e1b64c99795a70e6982d6f93cd36951107",
    "Cl": "175d0bacb04905dcd034c014cb600a659cf984786ebd09a440dcceeb5317f292",
}

for atom, expected in checksums.items():
    path = here / f"{atom}_r.upf"
    if path.exists():
        data = path.read_bytes()
    else:
        with urlopen(f"{source}/{revision}/{atom}/{path.name}", timeout=60) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"{path.name}: unexpected contents")
    if not path.exists():
        with path.open("xb") as stream:
            stream.write(data)
    print(path.name, expected)
