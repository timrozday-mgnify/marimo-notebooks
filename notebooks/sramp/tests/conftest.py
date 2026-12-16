"""The notebook's modules (py/) and sramp's scripts at notebook.toml's pin on sys.path, as py.zip
lays them out in the browser."""

import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
REPO = HERE.parent.parent
sys.path.insert(0, str(REPO / "scripts"))
import build  # noqa: E402

for source in tomllib.loads((HERE / "notebook.toml").read_text())["source"]:
    sys.path.insert(0, str(build.checkout(source["repo"], source["ref"]) / source["files"].rsplit("/", 1)[0]))
sys.path.insert(0, str(HERE / "py"))
