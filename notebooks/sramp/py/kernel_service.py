"""Panel kernels: stack prebuilt one-genome parts into a panel's bundle.

This is sramp's ``build_panel_kernel.py combine``, unchanged and called in-process, so
the browser and sramp share one implementation. In the browser sramp's scripts sit beside
this module in ``py.zip`` (``sramp/``, from notebook.toml's source); under CPython the tests
put the pinned checkout's ``bin/`` on ``sys.path``.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

_BUNDLED_SRAMP = Path(__file__).resolve().parent / "sramp"
if _BUNDLED_SRAMP.is_dir() and str(_BUNDLED_SRAMP) not in sys.path:
    sys.path.insert(0, str(_BUNDLED_SRAMP))


def combine(
    panel: str,
    parts: list[str],
    out: str,
    panel_weights: str | None = None,
    db_refs: str | None = None,
) -> dict[str, str | dict[str, str]]:
    """Write the panel's bundle to ``out``, replacing it, and answer :func:`digests` of it.

    Replaced, so a file only an earlier panel had (``panel_unamplifiable.txt``) cannot
    linger in this one.
    """
    import build_panel_kernel

    shutil.rmtree(out, ignore_errors=True)
    build_panel_kernel.combine(
        SimpleNamespace(
            panel=Path(panel),
            parts=[Path(p) for p in parts],
            panel_weights=Path(panel_weights) if panel_weights else None,
            db_refs=Path(db_refs) if db_refs else None,
            out=Path(out),
        )
    )
    return digests(out)


def combine_genomes(
    genomes: list[str], parts: list[str], out: str, panel_weights: str | None = None, db_refs: str | None = None
) -> dict[str, str | dict[str, str | dict[str, str]]]:
    """:func:`combine` for the panel of these one-genome FASTAs.

    The panel is their files concatenated in path order, as sramp's panel
    preparation makes a subset (``cat prep/genomes/{a,b}.fasta``). It is written to ``<out>.panel.fasta``, the file
    ``sramp-run`` must be given as the panel, and answered as ``panel``. ``db_refs`` is the
    pair's accession set, for parts that have none beside them (those built in the browser).
    """
    panel = Path(f"{out}.panel.fasta")
    panel.parent.mkdir(parents=True, exist_ok=True)
    panel.write_bytes(b"".join(Path(g).read_bytes() for g in sorted(genomes)))
    return {"panel": str(panel), "digests": combine(str(panel), parts, out, panel_weights, db_refs)}


def digests(directory: str | Path) -> dict[str, str | dict[str, str]]:
    """Each file's sha256; an ``.npz``'s per array, as its zip entries carry write times.

    ``combine`` visits its parts in ``set`` order, so two runs of it, native or not,
    can list the kernel's header map and neighbours in different orders, and record
    the per-part provenance of a different largest part. Those are digested in a
    canonical order, without the per-part keys: equal digests mean an equal kernel.
    """
    out: dict[str, str | dict[str, str]] = {}
    for path in sorted(p for p in Path(directory).iterdir() if p.is_file()):
        if path.suffix == ".npz":
            with np.load(path) as archive:
                arrays = {key: archive[key] for key in archive.files}
            if str(arrays.get("format")) == "rectangular":
                _canonicalise_kernel(arrays)
            out[path.name] = {key: _array_digest(array) for key, array in arrays.items()}
        else:
            out[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
    return out


# ponytail: the keys sramp's largest part brings today; a new one fails parity loudly.
_PER_PART_PROVENANCE = ("prepared", "home_mseq")


def _canonicalise_kernel(arrays: dict[str, np.ndarray]) -> None:
    labels = arrays["label_ids"].astype(str)
    headers = arrays["ref_headers"].tobytes().decode().split("\n")
    pairs = sorted(f"{h}\t{labels[i]}" for h, i in zip(headers, arrays["label_of_ref"].tolist(), strict=True))
    arrays["ref_headers"] = np.asarray(pairs)
    del arrays["label_of_ref"]
    if "neighbour_source" in arrays:
        names = ("neighbour_source", "neighbour_label", "neighbour_distance")
        triples = np.stack([arrays[n] for n in names], axis=1)
        triples = triples[np.lexsort(triples.T[::-1])]
        for n, column in zip(names, triples.T, strict=True):
            arrays[n] = np.ascontiguousarray(column)
    provenance = json.loads(str(arrays["provenance"]))
    for key in _PER_PART_PROVENANCE:
        provenance.pop(key, None)
    arrays["provenance"] = np.asarray(json.dumps(provenance, sort_keys=True))


def _array_digest(array: np.ndarray) -> str:
    h = hashlib.sha256(f"{array.dtype.str}{array.shape}".encode())
    h.update(np.ascontiguousarray(array).tobytes())
    return h.hexdigest()
