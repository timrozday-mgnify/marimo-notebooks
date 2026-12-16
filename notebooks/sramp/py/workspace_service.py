"""The genome workspace: the genomes the re-interpretations can use, and their metadata.

It lives under ``/workspace`` in Pyodide's filesystem, which ``browser_io`` keeps in the
browser's IndexedDB, so it outlives the tab. ``workspace.json``
records each genome: its file and sha256, its 16S copies, and the metadata a person may set
(name, taxon, lineage), none of which a report needs. :func:`export` zips the whole tree
with it; :func:`import_` replaces the workspace with such a zip.

Amplicons, kernels and MAPseq databases are made when a re-interpretation runs
(``prep_service``). Only the slow step is kept: each genome's kernel part, under
``parts/<key>/``, its key the digest of the genome's 16S copies, the primers and the
reference it was built against (``steps.part_path``), so a changed input is a new part.
"""

from __future__ import annotations

import hashlib
import json
import logging
import re
import shutil
import time
import zipfile
from pathlib import Path
from typing import Any

import genome_service
import kernel_service  # noqa: F401  (puts sramp's bin/ on sys.path)
import numpy as np

log = logging.getLogger("genomes")
ROOT = "/workspace"
RECORD = "workspace.json"
VERSION = 1


def _now() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def state(root: str = ROOT) -> dict[str, Any]:
    """``workspace.json``, or an empty workspace. One written before amplicons and kernels
    were made on the fly keeps only its genomes, each only the fields any genome has."""
    path = Path(root) / RECORD
    record = json.loads(path.read_text()) if path.exists() else {}
    genomes = record.get("genomes", {})
    for g in genomes.values():  # what the retired genome bank recorded
        g.pop("bank", None), g.pop("pack", None)
        if g.get("from") in ("bank", "pack"):
            g["from"] = ""
    now = {"version": VERSION, "genomes": genomes}
    if "amplicons" in record:  # what is now made on the fly: dropped once, with its files
        for folder in ("amplicons", "parts", "kernels", "databases"):
            shutil.rmtree(Path(root) / folder, ignore_errors=True)
        _save(now, root)
    return now


def _save(record: dict[str, Any], root: str) -> dict[str, Any]:
    Path(root).mkdir(parents=True, exist_ok=True)
    (Path(root) / RECORD).write_text(json.dumps(record, indent=2, sort_keys=True))
    return record


def add_genomes(fasta: str, root: str = ROOT, source: str | None = None) -> dict[str, Any]:
    """Add the genomes of a ``genome|index|…`` FASTA of 16S copies, one file each; refuse a
    genome named as one already here. ``source`` names the file they came from, when not
    ``fasta`` itself. Answers the workspace."""
    import subspecies_infer as si

    record = state(root)
    out = Path(root) / "genomes"
    staging = Path(root) / ".incoming"
    shutil.rmtree(staging, ignore_errors=True)
    ids = genome_service.split(fasta, str(staging))
    taken = sorted(g for g in ids if g in record["genomes"])
    if taken:
        shutil.rmtree(staging)
        raise SystemExit(f"Already a genome of that name: {', '.join(taken)}. Rename it in its FASTA headers.")
    out.mkdir(parents=True, exist_ok=True)
    for genome in ids:
        path = out / f"{genome}.fasta"
        shutil.move(staging / f"{genome}.fasta", path)
        copies = si.read_fasta(path)
        lineage = (m := _LINEAGE.search(path.read_text())) and m.group(0) or ""  # the first in its headers
        record["genomes"][genome] = {
            "file": f"genomes/{genome}.fasta",
            "sha256": _sha256(path.read_bytes()),
            "copies": len(copies),
            "name": Path(source or fasta).name.split(".")[0] if len(ids) == 1 else genome,
            "taxon": species(lineage),
            "taxonomy": lineage,
            "from": Path(source or fasta).name,
            "added": _now(),
        }
    shutil.rmtree(staging)
    return _save(record, root)


# An assembly's 16S genes, cut by in-silico PCR: near-universal primers (27F and 1492R,
# degenerate) on both strands, a forward site paired with the first reverse site a gene's
# length on. Primer sites are kept, so every prepared pair's sites (E. coli 8..1510) lie inside.
# Misses genes whose 27F/1492R sites carry more than GENE_MISMATCHES mismatches (some
# archaea): for those, add_assembly_cmsearch.
GENE_FWD, GENE_REV = "AGRGTTYGATYMTGGCTCAG", "TACGGYTACCTTGTTACGACTT"
GENE_MISMATCHES = 4
GENE_SPAN = (1200, 1800)  # forward site start to reverse site start, bp


def is_16s_copies(fasta: str) -> bool:
    """Whether ``fasta`` is 16S copies (every header ``genome|index|…``), not an assembly."""
    headers = [line for line in Path(fasta).read_text().splitlines() if line.startswith(">")]
    return bool(headers) and all(re.match(r">[^|\s]+\|\d+(\||\s|$)", h) for h in headers)


def add_copies(fasta: str, root: str = ROOT) -> dict[str, Any]:
    """Add a FASTA of 16S copies: ``genome|index|…`` headers as they are, any other the
    copies of one genome named by the file (``<genome>|<i>|<its header's first word>``)."""
    if is_16s_copies(fasta):
        return add_genomes(fasta, root)
    genome = re.sub(r"[\s|/]+", "_", Path(fasta).name.split(".")[0])
    copies = Path(root) / ".copies" / f"{genome}.fasta"
    copies.parent.mkdir(parents=True, exist_ok=True)
    n = iter(range(10**9))
    renamed = re.sub(r"^>(\S*).*$", lambda m: f">{genome}|{next(n)}|{m.group(1)}", Path(fasta).read_text(), flags=re.M)
    copies.write_text(renamed)
    try:
        return add_genomes(str(copies), root, source=Path(fasta).name)
    finally:
        shutil.rmtree(copies.parent, ignore_errors=True)


def _sites(codes, primer: str):
    """Every window of ``codes`` (``si._CODE``) that ``primer`` (IUPAC) matches within
    :data:`GENE_MISMATCHES`, as start indices."""
    import subspecies_infer as si

    mask = si._primer_mask(primer)
    width = len(codes) - len(mask) + 1
    if width <= 0:
        return np.array([], int)
    mismatches = np.zeros(width, np.uint8)
    for j in range(len(mask)):
        mismatches += ~mask[j][codes[j : j + width]]
    return np.flatnonzero(mismatches <= GENE_MISMATCHES)


def _genes(seq: str) -> list[tuple[int, int]]:
    """``seq``'s 16S genes on its own strand, as [start, end) with primer sites kept."""
    import subspecies_infer as si

    codes = si._CODE[np.frombuffer(seq.encode(), np.uint8)]
    rev = si.revcomp(GENE_REV)
    fwd_sites, rev_sites = _sites(codes, GENE_FWD), _sites(codes, rev)
    genes, last = [], -len(seq)
    for f in fwd_sites:
        if f < last + len(GENE_FWD):  # the same site, a base along
            continue
        last = f
        i = np.searchsorted(rev_sites, f + GENE_SPAN[0])
        if i < len(rev_sites) and rev_sites[i] <= f + GENE_SPAN[1]:
            genes.append((int(f), int(rev_sites[i]) + len(rev)))
    return genes


def add_assembly(fasta: str, root: str = ROOT) -> dict[str, Any]:
    """Add a genome assembly by its 16S genes, cut by in-silico PCR with :data:`GENE_FWD`
    and :data:`GENE_REV`. The genome is named by the file; its copies are
    ``<genome>|<i>|<contig>/<start>-<end>`` (end first on the minus strand, as ENA's are).
    Answers the workspace."""
    import subspecies_infer as si

    genome = re.sub(r"[\s|/]+", "_", Path(fasta).name.split(".")[0])
    genes = []  # (contig, span, sequence), in contig order then position
    for header, seq in si.read_fasta(Path(fasta)):
        contig, n, rc = header.split()[0], len(seq), si.revcomp(seq)
        plus = [(b, f"{b + 1}-{e}", seq[b:e]) for b, e in _genes(seq)]
        minus = [(n - e, f"{n - b}-{n - e + 1}", rc[b:e]) for b, e in _genes(rc)]
        genes += [(contig, span, gene) for _, span, gene in sorted(plus + minus)]
    if not genes:
        raise SystemExit(f"{Path(fasta).name}: no 16S gene found (27F/1492R in-silico PCR).")
    copies = Path(root) / ".assembly" / f"{genome}.fasta"
    copies.parent.mkdir(parents=True, exist_ok=True)
    copies.write_text("".join(f">{genome}|{i}|{c}/{span}\n{gene}\n" for i, (c, span, gene) in enumerate(genes)))
    log.info("%s: %d 16S genes", genome, len(genes))
    try:
        return add_genomes(str(copies), root, source=Path(fasta).name)
    finally:
        shutil.rmtree(copies.parent, ignore_errors=True)


# The fallback for an assembly whose genes the primers miss (some archaea): Infernal's
# cmsearch (public/vendor/infernal, tools/infernal-wasm) in HMM-only mode with Rfam's bacterial
# and archaeal SSU rRNA families (RF00177, RF01959: ssu.cm), each hit at or above the family's
# gathering threshold. A gene is kept when it covers at least FULL_LENGTH of its model; the
# better-scoring family's hit where the two overlap.
CMSEARCH = ["--hmmonly", "--cut_ga", "--noali", "-o", "/dev/null"]
FULL_LENGTH = 0.8


def ssu_step(fasta: str, cm: str, out: str) -> dict[str, Any]:
    """The cmsearch run (cmsearch-wasm, in the browser) that finds an assembly's SSU genes."""
    return {"args": [*CMSEARCH, "--tblout", out, cm, fasta], "inputs": [cm, fasta], "outputs": [out], "out": None}


def _model_lengths(cm: str) -> dict[str, int]:
    """Each covariance model's consensus length (``CLEN``), by name."""
    lengths, name = {}, None
    for line in Path(cm).read_text().splitlines():
        if line.startswith("NAME "):
            name = line.split()[1]
        elif line.startswith("CLEN ") and name:
            lengths[name] = int(line.split()[1])
    return lengths


def add_assembly_cmsearch(fasta: str, tblout: str, cm: str, root: str = ROOT) -> dict[str, Any]:
    """Add a genome assembly by its full-length SSU rRNA genes: cut where cmsearch, run as
    :func:`ssu_step` gives it, found them (``tblout``). Named and laid out as
    :func:`add_assembly` does. Answers the workspace."""
    import subspecies_infer as si

    genome = re.sub(r"[\s|/]+", "_", Path(fasta).name.split(".")[0])
    contigs = dict(si.read_fasta(Path(fasta)))
    lengths = _model_lengths(cm)
    hits = []
    for line in Path(tblout).read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        x = line.split()
        if x[16] != "!":  # under the family's gathering threshold
            continue
        a, b = int(x[7]), int(x[8])
        covered = (int(x[6]) - int(x[5]) + 1) / lengths[x[2]]
        hits.append((float(x[14]), x[0], min(a, b), max(a, b), x[9], covered))
    kept, partial = [], 0
    for hit in sorted(hits, reverse=True):
        _, contig, begin, end, _, covered = hit
        if any(c == contig and begin <= e and b <= end for _, c, b, e, _, _ in kept):
            continue  # the other family's hit at the same locus
        if covered < FULL_LENGTH:
            partial += 1
            continue
        kept.append(hit)
    if not kept:
        raise SystemExit(f"{Path(fasta).name}: no full-length SSU rRNA gene found (Rfam RF00177, RF01959; cmsearch).")
    order = list(contigs)
    lines = []
    for i, (_, contig, begin, end, strand, _) in enumerate(sorted(kept, key=lambda h: (order.index(h[1]), h[2]))):
        seq = contigs[contig][begin - 1 : end]
        seq, span = (seq, f"{begin}-{end}") if strand == "+" else (si.revcomp(seq), f"{end}-{begin}")
        lines.append(f">{genome}|{i}|{contig}/{span}\n{seq}\n")
    copies = Path(root) / ".assembly" / f"{genome}.fasta"
    copies.parent.mkdir(parents=True, exist_ok=True)
    copies.write_text("".join(lines))
    log.info(
        "%s: %d full-length SSU rRNA genes (cmsearch)%s",
        genome,
        len(kept),
        f", {partial} partial left out" if partial else "",
    )
    try:
        return add_genomes(str(copies), root, source=Path(fasta).name)
    finally:
        shutil.rmtree(copies.parent, ignore_errors=True)


def lineages(taxonomy: str) -> dict[str, str]:
    """A ``.tax`` file of 16S copies (``genome|i|… <tab> lineage``): genome -> its lineage,
    minus the genome id it ends in."""
    found: dict[str, str] = {}
    for line in Path(taxonomy).read_text().splitlines():
        if line and not line.startswith("#"):
            header, lineage = line.split("\t", 1)
            found.setdefault(header.split("|", 1)[0], lineage.rsplit(";", 1)[0])
    return found


# A lineage in a FASTA header: ranked fields (sk__/d__/k__ first), ``;``-separated.
_LINEAGE = re.compile(r"\b(?:sk|d|k)__[^\s|;]*(?:;[a-z]{1,2}__[^\s|;]*)+")
# What a genome's row lets you change: its label, its taxon (free text) and its
# lineage (``sk__…;…;s__…``, which MAPseq databases built from it carry).
EDITABLE = ("name", "taxon", "taxonomy")


def species(lineage: str) -> str:
    """A lineage's ``s__`` rank as words, or ``""``."""
    return next((r[3:].replace("_", " ") for r in lineage.split(";") if r.startswith("s__")), "")


def taxon_of(lineage: str) -> str:
    """A lineage's deepest named rank as words (``g__Methanobrevibacter`` -> ``Methanobrevibacter``),
    past SILVA's ``uncultured …`` names, or ``""``."""
    names = [r.split("__", 1)[-1].replace("_", " ") for r in lineage.split(";")]
    return next((n for n in reversed(names) if n and not n.startswith("uncultured")), "")


def most_specific(candidates: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """The candidates (``lineage`` each) that are no other's ancestor, in their order: of
    ``a;b`` and ``a;b;c``, only ``a;b;c`` is a choice. Trailing empty ranks name nothing
    (``g__X;s__`` is ``g__X``), and of two equal lineages the first is kept."""
    named = []
    for c in candidates:
        ranks = c["lineage"].rstrip(";").split(";")
        while ranks and not ranks[-1].split("__", 1)[-1]:
            ranks.pop()
        named.append(";".join(ranks))
    return [
        c
        for i, (c, x) in enumerate(zip(candidates, named, strict=True))
        if x not in named[:i] and not any(y.startswith(x + ";") for y in named)
    ]


def suggest(found: dict[str, list[dict[str, Any]]], root: str = ROOT) -> dict[str, Any]:
    """Record each genome's candidate lineages (genome_service.lineages), less any another
    descends from (:func:`most_specific`), as its ``suggested``; one left with a single
    candidate gets it as lineage and taxon where those are empty. Answers the workspace."""
    record = state(root)
    for genome, candidates in found.items():
        w = record["genomes"].get(genome)
        if w is None:
            continue
        candidates = w["suggested"] = most_specific(candidates)
        if len(candidates) == 1:
            w["taxonomy"] = w.get("taxonomy") or candidates[0]["lineage"]
            w["taxon"] = w.get("taxon") or taxon_of(candidates[0]["lineage"])
    return _save(record, root)


def edit_genome(genome: str, field: str, value: str, root: str = ROOT) -> dict[str, Any]:
    """Set a genome's ``field`` (one of :data:`EDITABLE`). Answers the workspace."""
    if field not in EDITABLE:
        raise SystemExit(f"Not an editable field: {field}.")
    if re.search(r"[\t\r\n]", value):
        raise SystemExit("No tabs or line breaks: the value goes into tab-separated files.")
    record = state(root)
    record["genomes"][genome][field] = value.strip()
    return _save(record, root)


# A genome id names its file and leads its FASTA headers (``id|index|…``), so: no ``|``,
# whitespace or ``/`` (split_panel's rule), and not ``.`` or ``..``.
_GENOME_ID = re.compile(r"(?!\.\.?$)[^\s|/]+")


def rename_genome(genome: str, new: str, root: str = ROOT) -> dict[str, Any]:
    """Rename a genome: its record, its file and its FASTA headers. The id is unique in the
    workspace. Answers the workspace."""
    new = new.strip()
    record = state(root)
    if new == genome:
        return record
    if not _GENOME_ID.fullmatch(new):
        raise SystemExit(f"{new!r} cannot be a genome id: no spaces, | or /.")
    if new in record["genomes"]:
        raise SystemExit(f"Already a genome of that name: {new}.")
    old_path = Path(root) / record["genomes"][genome]["file"]
    path = old_path.with_name(f"{new}.fasta")
    path.write_text(re.sub(rf"^>{re.escape(genome)}\|", f">{new}|", old_path.read_text(), flags=re.M))
    old_path.unlink()
    item = record["genomes"][genome] | {"file": f"genomes/{new}.fasta", "sha256": _sha256(path.read_bytes())}
    record["genomes"] = {
        (new if g == genome else g): (item if g == genome else v) for g, v in record["genomes"].items()
    }
    return _save(record, root)


def remove(genomes: list[str], root: str = ROOT) -> dict[str, Any]:
    """Drop ``genomes`` and their files. Answers the workspace."""
    record = state(root)
    for genome in genomes:
        (Path(root) / record["genomes"].pop(genome)["file"]).unlink(missing_ok=True)
    return _save(record, root)


def export(out: str, root: str = ROOT) -> dict[str, Any]:
    """The whole workspace as a zip (``workspace.json`` first, every file at its path)."""
    files = sorted(p for p in Path(root).rglob("*") if p.is_file() and p.name != RECORD)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr(RECORD, json.dumps(state(root), indent=2, sort_keys=True))
        for path in files:
            archive.write(path, str(path.relative_to(root)))
    return {"path": out, "files": len(files) + 1, "bytes": Path(out).stat().st_size}


def import_(zip_path: str, root: str = ROOT) -> dict[str, Any]:
    """Replace the workspace with an :func:`export` zip. Refuses one without
    ``workspace.json`` or with a path that leaves the workspace. Answers the workspace."""
    with zipfile.ZipFile(zip_path) as archive:
        names = archive.namelist()
        if RECORD not in names:
            raise SystemExit(f"Not a workspace export: no {RECORD} in it.")
        unsafe = [n for n in names if n.startswith("/") or ".." in Path(n).parts]
        if unsafe:
            raise SystemExit(f"Refusing paths outside the workspace: {unsafe[:3]}")
        record = json.loads(archive.read(RECORD))
        if record.get("version") != VERSION:
            raise SystemExit(f"Workspace version {record.get('version')!r} is not {VERSION}.")
        for child in Path(root).glob("*"):
            shutil.rmtree(child) if child.is_dir() else child.unlink()
        archive.extractall(root)
    return state(root)
