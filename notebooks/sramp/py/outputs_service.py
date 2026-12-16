"""The notebook's outputs as one zip, with a run manifest of what went in and what came out.

``bundle`` zips each output root (the results, the kernel) and writes ``run-manifest.json``
beside them: the software that ran (Python, Pyodide, and the commits the site's build recorded
in ``pins.json``), whatever the notebook records about its steps (the hosted reference files it
fetched, with their manifest digests; the kernel's primers and genomes), and every input's and
output's sha256.
Files under an input (the run's MGnify results) are digested but left out of the zip.
Beside it, ``ro-crate-metadata.json`` describes the same as an RO-Crate (``ro_crate``).
"""

from __future__ import annotations

import hashlib
import json
import sys
import time
import zipfile
from pathlib import Path
from typing import Any

import ro_crate

_PINS = Path(__file__).resolve().parent / "pins.json"
MANIFEST_NAME = "run-manifest.json"
CRATE_NAME = "ro-crate-metadata.json"


def bundle(
    out: str,
    outputs: dict[str, str],
    inputs: list[str],
    record: dict[str, Any] | None = None,
    title: str = "SRAMP outputs",
    kernel: str | None = None,
) -> dict[str, Any]:
    """Zip ``outputs`` (name in the zip -> file or directory) into ``out`` with the manifest
    and the RO-Crate, titled ``title``. ``kernel`` (its bundle directory) lets the crate
    describe the panel's genomes and amplicons, with the record's metadata for them.

    Answers ``{"path", "files", "bytes"}``; outputs and inputs that do not exist are skipped,
    so the zip holds whichever steps have run.
    """
    held = [Path(p) for p in inputs if Path(p).exists()]
    entries = {
        f"{name}/{path.relative_to(root)}" if root.is_dir() else name: path
        for name, root in ((n, Path(r)) for n, r in outputs.items() if Path(r).exists())
        for path in (sorted(p for p in root.rglob("*") if p.is_file()) if root.is_dir() else [root])
        if not any(path == i or i in path.parents for i in held)
    }
    manifest = {
        "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "software": _software(),
        **(record or {}),
        "inputs": {
            str(p): _sha256(p) for i in held for p in (sorted(i.rglob("*")) if i.is_dir() else [i]) if p.is_file()
        },
        "outputs": {name: _sha256(path) for name, path in entries.items()},
    }
    text = json.dumps(manifest, indent=2, sort_keys=True)
    files = {name: {"sha256": manifest["outputs"][name], "size": path.stat().st_size} for name, path in entries.items()}
    files[MANIFEST_NAME] = {"sha256": hashlib.sha256(text.encode()).hexdigest(), "size": len(text.encode())}
    crate = ro_crate.metadata(title, files, record or {}, manifest["software"], manifest["created"], kernel)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr(MANIFEST_NAME, text)
        archive.writestr(CRATE_NAME, json.dumps(crate, indent=2))
        for name, path in entries.items():
            archive.write(path, name)
    return {"path": out, "files": len(entries), "bytes": Path(out).stat().st_size}


def _software() -> dict[str, Any]:
    runtime = __import__("pyodide").__version__ if sys.platform == "emscripten" else None
    pins = json.loads(_PINS.read_text()) if _PINS.exists() else None
    return {"python": sys.version.split()[0], "pyodide": runtime, "pins": pins}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()
