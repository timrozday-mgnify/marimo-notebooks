"""A public MGnify study's amplicon analyses, and the result files sramp reads, from MGnify's API (v2).

``fetch(url) -> bytes`` is passed in (``browser_io.fetch`` in the browser), so this runs under
CPython too. Public data only: no sign-in. The API answers a page on a site its CORS policy
names (docs.mgnify.org, www.ebi.ac.uk); elsewhere the browser refuses the answer and the
listing fails. The result files are on EBI's FTP, which serves any site.

Results are laid out as MGnify's pipeline writes them, one folder per sample::

    <out>/<sample>/taxonomy-summary/SILVA-SSU/<run>.mseq.gz
    <out>/<sample>/primer-identification/{fwd,rev}_primers.fasta
    <out>/manifest.json
"""

from __future__ import annotations

import gzip
import json
import logging
import re
import time
from collections.abc import Awaitable, Callable
from pathlib import Path
from typing import Any

log = logging.getLogger("mgnify")

API = "https://www.ebi.ac.uk/metagenomics/api/v2"
AMPLICON = {"Amplicon", "AMPLI", "Metabarcoding"}
# What sramp reads: AAP's SILVA-SSU classification (.mseq) and the primers it identified.
WANTED_GROUPS = ("taxonomies.closed_reference.SILVA-SSU", "primer_identification")
WANTED_FILES = re.compile(r"\.mseq$|_primers\.fasta$")

Fetch = Callable[..., Awaitable[bytes]]


async def get(fetch: Fetch, path: str, **params: Any) -> Any:
    query = "&".join(f"{k}={v}" for k, v in params.items())
    return json.loads(await fetch(f"{API}{path}" + (f"?{query}" if query else "")))


async def study_analyses(fetch: Fetch, study: str) -> list[dict[str, str]]:
    """``study``'s amplicon analyses (MGYS…, or its ENA PRJ…/ERP… accession), a row each:
    ``sample``, ``analysis``, ``run``, ``pipeline``."""
    study = study.strip()
    if not study.upper().startswith("MGYS"):
        study = (await get(fetch, f"/studies/insdc/{study}"))["accession"]
    items, page = [], 1
    while True:
        payload = await get(fetch, f"/studies/{study}/analyses/", page=page, page_size=100)
        items += payload["items"]
        log.info("[%d/%d analyses] listed", len(items), payload["count"])
        if len(items) >= payload["count"] or not payload["items"]:
            break
        page += 1
    rows = [
        {
            "sample": a["sample"]["accession"] if a.get("sample") else a["run"]["sample_accession"],
            "analysis": a["accession"],
            "run": a["run"]["accession"],
            "pipeline": a.get("pipeline_version") or "",
        }
        for a in items
        if a.get("experiment_type") in AMPLICON
    ]
    return sorted(rows, key=lambda r: (r["sample"], r["analysis"]))


def preferred(rows: list[dict[str, str]]) -> list[int]:
    """One analysis per sample (row indices): the newest pipeline version."""
    best: dict[str, int] = {}
    for i, r in enumerate(rows):
        b = best.get(r["sample"])
        if b is None or _version(r) > _version(rows[b]):
            best[r["sample"]] = i
    return sorted(best.values())


def _version(row: dict[str, str]) -> list[int]:
    return [int(n) for n in re.findall(r"\d+", row["pipeline"])]


def wanted(detail: dict[str, Any]) -> list[dict[str, Any]]:
    """An analysis's downloads sramp reads, each with its path below the analysis's results_dir."""
    root = detail["results_dir"].split("?")[0].rstrip("/")
    found = []
    for d in detail["downloads"]:
        bare = d["url"].split("?")[0]
        if d["download_group"] in WANTED_GROUPS and WANTED_FILES.search(bare) and bare.startswith(root):
            found.append({"path": bare[len(root) :].lstrip("/"), "url": d["url"], "size": d.get("file_size_bytes")})
    return found


async def fetch_analyses(fetch: Fetch, out: str, rows: list[dict[str, str]]) -> dict[str, Any]:
    """The chosen analyses' files (rows of :func:`study_analyses`, one per sample) into ``out``,
    with a ``manifest.json``. A ``.mseq`` (~13 MB of text) is kept gzipped. Answers the manifest."""
    twice = sorted({r["sample"] for r in rows if sum(s["sample"] == r["sample"] for s in rows) > 1})
    if twice:
        raise ValueError(f"Choose one analysis per sample: {', '.join(twice)} have more.")
    results = Path(out)
    samples = []
    for i, r in enumerate(rows, 1):
        files = wanted(await get(fetch, f"/analyses/{r['analysis']}"))
        if not files:
            log.warning("%s (%s): no SILVA-SSU .mseq or primers listed", r["sample"], r["analysis"])
        for f in files:
            target = results / r["sample"] / f["path"]
            target.parent.mkdir(parents=True, exist_ok=True)
            data = await fetch(f["url"])
            if target.name.endswith(".mseq"):
                target.with_name(target.name + ".gz").write_bytes(gzip.compress(data, compresslevel=6, mtime=0))
            else:
                target.write_bytes(data)
        samples.append({**r, "files": [f["path"] for f in files]})
        log.info("[%d/%d analyses] %s (%s)", i, len(rows), r["analysis"], r["sample"])
    manifest = {"samples": samples, "fetched_at": time.time()}
    results.mkdir(parents=True, exist_ok=True)
    (results / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return manifest
