"""The notebook's steps that need the network or MAPseq: the hosted reference, kernels, lineages.

Two kinds of I/O differ between the browser and CPython, so they are passed in
(``browser_io`` has the browser's):

* ``fetch(url, start=None, end=None) -> bytes``: a URL's bytes, or bytes ``[start, end)``;
* ``mapseq(step)``: one MAPseq run as ``genome_service.mini_db``/``asv_service.steps`` give it.

Both are async: in the browser they wait on ``fetch()`` and on MAPseq-wasm's module.

A genome's kernel part is kept under ``<root>/workspace/parts/<key>``, keyed by everything it
is built from, so a changed input is a new part.
"""

from __future__ import annotations

import asyncio
import gzip
import hashlib
import json
import logging
import re
from collections.abc import Awaitable, Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

log = logging.getLogger("steps")

Fetch = Callable[..., Awaitable[bytes]]
MapSeq = Callable[[dict[str, Any]], Awaitable[Any]]
Say = Callable[[str], None]

# ------------------------------------------------------------------- samples, analyses


def preferred(rows: list[dict[str, str]]) -> list[int]:
    """The analysis each sample starts ticked with (row indices): paired-end first, then the
    newest pipeline version."""

    def rank(r: dict[str, str]) -> tuple[int, list[int]]:
        return (0 if r["layout"] == "PAIRED" else 1, [-int(n) for n in re.findall(r"\d+", r["version"])])

    best: dict[str, int] = {}
    for i, r in enumerate(rows):
        b = best.get(r["sample_id"])
        if b is None or rank(r) < rank(rows[b]):
            best[r["sample_id"]] = i
    return sorted(best.values())


# --------------------------------------------------------------------- hosted files


async def hosted(fetch: Fetch, path: str | Path, url: str, sha256: str, gunzip: bool = False) -> str:
    """A hosted reference file at ``path``, decompressed when ``gunzip``; refused unless the
    digest (of what that gives) is the manifest's. One already there with it is kept."""
    path = Path(path)
    if path.exists() and _digest(path) == sha256:
        return str(path)
    data = await fetch(url)
    if gunzip:
        data = gzip.decompress(data)
    if hashlib.sha256(data).hexdigest() != sha256:
        raise ValueError(f"{url}: sha256 is not the manifest's")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    _remember(path, sha256)
    return str(path)


# path -> (sha256, size, mtime_ns): files checked this session. A pair's amplicons (~0.5 GB
# decompressed) are checked before each genome's part; hashing them again took seconds.
_checked: dict[str, tuple[str, int, int]] = {}


def _remember(path: Path, sha256: str) -> None:
    stat = path.stat()
    _checked[str(path)] = (sha256, stat.st_size, stat.st_mtime_ns)


def _digest(path: Path) -> str:
    """The file's sha256, in 1 MB chunks, or the one found for it as it is now."""
    stat = path.stat()
    held = _checked.get(str(path))
    if held and held[1:] == (stat.st_size, stat.st_mtime_ns):
        return held[0]
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1 << 20):
            digest.update(chunk)
    _remember(path, digest.hexdigest())
    return digest.hexdigest()


async def ranges(fetch: Fetch, path: str | Path, url: str, spans: list[list[int]], gunzip: bool = False) -> str:
    """Those byte ranges of ``url``, each decompressed when ``gunzip``, in order, at ``path``
    (SILVA's member store, which no digest covers)."""
    parts = await asyncio.gather(*(fetch(url, start, end) for start, end in spans))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"".join(gzip.decompress(p) if gunzip else p for p in parts))
    return str(path)


@dataclass
class Reference:
    """The prepared primer pairs' reference and the SILVA pack (scripts/build_reference.py),
    each with a sha256 manifest. ``record`` is what was fetched, for the run manifest."""

    fetch: Fetch
    pairs_url: str
    pairs: dict[str, Any]
    silva_url: str
    silva: dict[str, Any] | None
    root: Path = Path("/")
    record: dict[str, Any] = field(default_factory=dict)

    async def _file(self, url: str, entry: dict[str, Any], rel: str) -> str:
        path = self.root / (rel.removesuffix(".gz") if entry.get("gzip") else rel)
        self.record[str(path)] = {"url": url, "sha256": entry["sha256"]}
        return await hosted(self.fetch, path, url, entry["sha256"], bool(entry.get("gzip")))

    async def pair_file(self, rel: str) -> str:
        return await self._file(self.pairs_url + rel, self.pairs["files"][rel], f"pairs/{rel}")

    async def silva_file(self, rel: str) -> str:
        if not self.silva:
            raise ValueError("No SILVA pack to build the genomes' parts against: download it first.")
        return await self._file(self.silva_url + rel, self.silva["files"][rel], f"silva/{rel}")

    def prepared_pair(self, fwd: str, rev: str) -> str | None:
        """The prepared pair these primers are: its SILVA-SSU amplicons and settings are
        what a kernel is made against."""
        return next(
            (p for p, v in self.pairs["pairs"].items() if v["fwd_primer"] == fwd and v["rev_primer"] == rev), None
        )


async def load_reference(fetch: Fetch, pairs_url: str, silva_url: str, root: Path = Path("/")) -> Reference:
    """The prepared pairs' manifest (required) and the SILVA pack's (none when unreachable)."""
    pairs = json.loads(await fetch(pairs_url + "manifest.json"))
    try:
        silva = json.loads(await fetch(silva_url + "manifest.json"))
    except Exception as e:  # EBI unreachable: the reference is still usable without parts
        log.warning("No SILVA pack at %s: %s", silva_url, e)
        silva = None
    return Reference(fetch, pairs_url, pairs, silva_url, silva, root)


def primer_pairs(ref: Reference, listed: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """The primer list (static/primers.json's pairs), each marked prepared or not, after
    the prepared pairs it does not list."""
    prepared = ref.pairs["pairs"]
    own = [
        {"id": p, "fwd": v["fwd_primer"], "rev": v["rev_primer"], "region": v.get("region", ""), "prepared": True}
        for p, v in prepared.items()
        if not any(q["id"] == p for q in listed)
    ]
    return own + [{**q, "prepared": q["id"] in prepared} for q in listed]


# --------------------------------------------------------------------------- kernel


def part_path(ref: Reference, pair_id: str, genome_sha256: str) -> Path:
    """Where a genome's part under ``pair_id`` is kept: keyed by everything it is built from.
    ponytail: never evicted (a part is ~20 kB); prune when workspaces grow large."""
    pair = ref.pairs["pairs"][pair_id]
    files = ref.pairs["files"]
    key = [
        genome_sha256,
        pair["fwd_primer"],
        pair["rev_primer"],
        files[pair["provenance"]]["sha256"],
        files[pair["amplicons"]]["sha256"],
        (ref.silva or {}).get("mapseq_db"),
    ]
    digest = hashlib.sha256(json.dumps(key, separators=(",", ":"), ensure_ascii=False).encode()).hexdigest()
    return ref.root / "workspace" / "parts" / digest


async def build_part(
    ref: Reference, pair_id: str, genome: str, fasta: str, out: Path, mapseq: MapSeq, say: Say
) -> str | None:
    """A genome's part under one prepared pair, built as sramp's panel preparation builds one: its copies cut
    and mapped against a mini database of SILVA-SSU, then aligned. None when the pair
    amplifies none of its copies."""
    import genome_service

    pair = ref.pairs["pairs"][pair_id]
    provenance = await ref.pair_file(pair["provenance"])
    db_amplicons = await ref.pair_file(pair["amplicons"])
    for rel in ("reps.fasta.gz", "common_kmers.npy", "members.offsets.npy"):
        await ref.silva_file(rel)
    silva = str(ref.root / "silva")
    work = str(ref.root / "work" / pair_id / genome)
    say(f"{genome}: cutting its {pair_id} amplicons and choosing SILVA clusters…")
    prepared = genome_service.prepare(fasta, provenance, db_amplicons, silva, work)
    if not prepared["queries"]:
        return None
    members = f"{work}/members.fasta"
    url = ref.silva_url + "members.fasta.gz"
    ref.record[members] = {"url": url, "ranges": prepared["ranges"]}
    say(f"{genome}: fetching {len(prepared['ranges'])} clusters' members for its mini database…")
    await ranges(ref.fetch, members, url, prepared["ranges"], gunzip=True)
    for rel in ("SILVA-SSU.fasta.mscluster.gz", "trimmed.tax.gz", "dropkmers.txt"):
        await ref.silva_file(rel)
    step = genome_service.mini_db(work, silva, members, provenance)
    say(f"{genome}: mapping {prepared['queries']} home queries with MAPseq…")
    await mapseq(step)
    say(f"{genome}: aligning…")
    genome_service.align(work, fasta, provenance, db_amplicons, pair_id, str(out))
    return str(out)


async def make_kernel(
    ref: Reference,
    genomes: dict[str, dict[str, Any]],
    fwd: str,
    rev: str,
    mismatches: int,
    mapseq: MapSeq,
    say: Say,
) -> dict[str, Any]:
    """The kernel of ``genomes`` (id -> workspace record) under the primers: their amplicons
    counted, each one's part built or taken from the cache, then combined. Answers
    ``{name, path, panel, genomes, record}``; ``record`` is the run manifest's ``kernel``."""
    import kernel_service
    import prep_service

    pair_id = ref.prepared_pair(fwd, rev)
    if not pair_id:
        raise ValueError(
            f"No SILVA-SSU reference is prepared for {fwd} / {rev}, so no kernel can be made under them: "
            f"choose one of the {len(ref.pairs['pairs'])} prepared pairs, or prepare these primers "
            "(the reference's build: tools/README.md)."
        )
    pair = ref.pairs["pairs"][pair_id]
    fastas = {g: str(ref.root / "workspace" / w["file"]) for g, w in genomes.items()}
    say(f"Cutting {len(genomes)} genomes' amplicons with {pair_id} ({fwd} / {rev}, {mismatches} mismatches)…")
    amplicons = prep_service.amplicon_counts(fastas, fwd, rev, mismatches)
    parts, meta = [], {}
    for i, (g, w) in enumerate(genomes.items()):
        at = f"[{i + 1}/{len(genomes)} genomes]"  # every line about this genome, so its count shows throughout
        meta[g] = genome_meta(w)
        out = part_path(ref, pair_id, w["sha256"])
        part: str | None = str(out)
        meta[g]["part"] = "cached"
        if not (out / "mismapping_matrix.npz").exists():
            part = await build_part(ref, pair_id, g, fastas[g], out, mapseq, lambda m, at=at: say(f"{at} {m}"))
            meta[g]["part"] = "built"
        if part:
            parts.append(part)
        else:
            meta[g]["part"] = "none: no copy amplified"
        a = amplicons[g]
        say(f"{at} {g}: {a['amplified']} of {a['copies']} copies amplified, part {meta[g]['part']}")
    if not parts:
        raise ValueError(f"{pair_id} amplifies none of the chosen genomes.")
    name = f"{pair_id}-{len(genomes)}g"
    out = ref.root / "work" / "kernels" / name
    say(f"Combining {len(genomes)} genomes' parts into the kernel…")
    weights = await ref.pair_file(pair["panel_weights"]) if pair.get("panel_weights") else None
    kernel_service.combine_genomes(
        list(fastas.values()), parts, str(out), panel_weights=weights, db_refs=await ref.pair_file(pair["db_refs"])
    )
    record = {
        "name": name, "pair": pair_id, "fwd": fwd, "rev": rev, "mismatches": mismatches,
        "genomes": meta, "amplicons": amplicons,
    }  # fmt: skip
    return {"name": name, "path": str(out), "panel": f"{out}.panel.fasta", "genomes": list(genomes), "record": record}


async def suggest_lineages(
    ref: Reference, genomes: dict[str, dict[str, Any]], mapseq: MapSeq, say: Say
) -> dict[str, list[dict[str, Any]]]:
    """Candidate SILVA-SSU lineages for ``genomes`` (id -> workspace record) from their full 16S
    copies (genome_service.lineages); workspace_service.suggest records them."""
    import genome_service

    for rel in ("reps.fasta.gz", "common_kmers.npy", "members.offsets.npy"):
        await ref.silva_file(rel)
    silva, work = str(ref.root / "silva"), str(ref.root / "work" / "lineages")
    fastas = [str(ref.root / "workspace" / w["file"]) for w in genomes.values()]
    say(f"Ranking SILVA's clusters against {len(genomes)} genomes' 16S copies…")
    chosen = genome_service.lineage_clusters(fastas, silva, work)
    members = f"{work}/members.fasta"
    url = ref.silva_url + "members.fasta.gz"
    ref.record[members] = {"url": url, "ranges": chosen["ranges"]}
    say(f"Fetching {len(chosen['ranges'])} clusters' members…")
    await ranges(ref.fetch, members, url, chosen["ranges"], gunzip=True)
    for rel in ("SILVA-SSU.fasta.mscluster.gz", "trimmed.tax.gz", "dropkmers.txt"):
        await ref.silva_file(rel)
    step = genome_service.lineage_db(work, silva, members, chosen["clusters"])
    say("Mapping their copies with MAPseq…")
    await mapseq(step)
    return genome_service.lineages(work)


def genome_meta(w: dict[str, Any]) -> dict[str, str]:
    """What the RO-Crate says about a genome: its metadata, all of it optional but the id."""
    return {
        k: w.get(f, "") for k, f in (("name", "name"), ("taxon", "taxon"), ("lineage", "taxonomy"), ("from", "from"))
    } | {"sha256": w["sha256"]}
