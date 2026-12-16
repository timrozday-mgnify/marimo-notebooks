"""A genome's kernel part, built in the browser as sramp's panel preparation builds one.

The preparation runs sramp's
``PANEL_PREPARE`` -> ``MAPSEQ_PANEL_HOME`` -> ``PANEL_ALIGN`` per genome and primer pair.
This is the same chain, with sramp's ``build_panel_kernel.py`` unchanged and called
in-process, in four steps run in order:

1. :func:`prepare`: ``prepare`` against the pair's extracted SILVA-SSU amplicons, then
   the prefilter (``silva_mini``): which clusters the home queries could hit, as byte
   ranges of the SILVA reference's member store to fetch.
2. :func:`mini_db`: the mini database (those clusters' first 50 members) from them.
3. MAPseq-wasm maps the home queries against it, in the browser (``browser_io.mapseq``), with the
   arguments :func:`mini_db` answers: the prep's, plus ``-dropkmers``, the k-mer lists
   MAPseq ignores on full SILVA-SSU (``tools/mapseq-wasm/patches/mapseq-dropkmers.patch``).
4. :func:`align`: ``align``, into a part ``combine`` takes.

Every setting comes from the pair's reference: ``provenance`` is one of the prep's parts'
``provenance.json`` (the prepared reference: ``tools/README.md``), so a part is built exactly as the
prep's were, and ``combine`` refuses parts built differently. A mini database, told full SILVA's ignored
k-mers, gives every pair's home queries full SILVA's hits, so the part records full SILVA's
``mapseq_db`` as they do. Without them it ignores none, and ties and near-ties move.
"""

from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import kernel_service  # noqa: F401  (puts sramp's bin/ on sys.path)
import numpy as np
import silva_mini as sm


def split(fasta: str, out: str) -> list[str]:
    """Write each genome of a ``genome|index|orig`` FASTA to ``<out>/<genome>.fasta``, as
    ``split_panel.py`` does; answer the genome ids."""
    import split_panel

    chunks = split_panel.genome_chunks(Path(fasta))
    Path(out).mkdir(parents=True, exist_ok=True)
    for genome, chunk in chunks.items():
        (Path(out) / f"{genome}.fasta").write_bytes(chunk)
    return list(chunks)


def prepare(genome: str, provenance: str, db_amplicons: str, silva: str, work: str, top: int = 500) -> dict[str, Any]:
    """``build_panel_kernel.py prepare`` for one genome, then its home queries' clusters.

    Answers ``queries`` (0 when the pair amplifies none of its copies: it joins a panel
    without a part) and ``ranges``, the byte ranges of ``<silva>/members.fasta.gz`` to
    fetch for :func:`mini_db`, in cluster order.
    """
    import build_panel_kernel

    prov = json.loads(Path(provenance).read_text())
    shutil.rmtree(work, ignore_errors=True)
    prepared = Path(work) / "prepared"
    build_panel_kernel.prepare(
        SimpleNamespace(
            panel_amplicons=Path(genome),
            panel_taxa=None,
            whole_database=None,
            db_taxonomy=None,
            max_taxon_sources=200,  # read only for taxa
            db_amplicons=Path(db_amplicons),
            fwd_primer=prov["fwd_primer"],
            rev_primer=prov["rev_primer"],
            max_mismatch=int(prov["primer_mismatches"]),
            alias=[],
            panel_weights=None,  # applied by combine, as the prep leaves them
            allow_empty=True,
            home_query_primers=bool(prov.get("home_query_primers")),
            out=prepared,
        )
    )
    queries = list(sm.read_queries(prepared / "home_queries.fasta").values())
    if not queries:
        return {"queries": 0, "ranges": []}
    reps = [sm.sequence(lines) for _, lines in sm.records(Path(silva) / "reps.fasta")]
    ranks = sm.rank_clusters(queries, reps, np.load(Path(silva) / "common_kmers.npy"))
    clusters = sm.selected(ranks, top, len(reps))
    offsets = np.load(Path(silva) / "members.offsets.npy")
    (Path(work) / "clusters.json").write_text(json.dumps(clusters))
    return {"queries": len(queries), "ranges": [[int(offsets[c]), int(offsets[c + 1])] for c in clusters]}


def mini_db(work: str, silva: str, members: str, provenance: str) -> dict[str, Any]:
    """Write ``<work>/db/``: the first 50 members of the clusters :func:`prepare` chose,
    whose representatives ``<silva>/reps.fasta`` and further records ``members`` hold.

    Answers MAPseq's ``args`` and ``out``, the ``.mseq`` :func:`align` reads, as
    ``MAPSEQ_PANEL_HOME`` runs it.
    """
    silva_dir, db = Path(silva), Path(work) / "db"
    _write_mini(db, silva_dir, members, json.loads((Path(work) / "clusters.json").read_text()))
    args = json.loads(Path(provenance).read_text())["mapseq_args"].split()
    queries, dropped = Path(work) / "prepared" / "home_queries.fasta", silva_dir / "dropkmers.txt"
    return {
        "args": [
            str(queries),
            str(db / "db.fasta"),
            str(db / "db.tax"),
            "-nthreads",
            "1",
            *args,
            "-dropkmers",
            str(dropped),
        ],
        "inputs": [
            str(queries),
            str(db / "db.fasta"),
            str(db / "db.fasta.mscluster"),
            str(db / "db.tax"),
            str(dropped),
        ],
        "out": str(Path(work) / "home.mseq"),
    }


def _write_mini(db: Path, silva_dir: Path, members: str, chosen: list[int]) -> None:
    """A mini database at ``db``: the first 50 members of the ``chosen`` clusters, whose
    representatives ``<silva_dir>/reps.fasta`` and further records ``members`` hold."""
    clusters = sm.read_clusters(silva_dir / "SILVA-SSU.fasta.mscluster")
    reps = {clusters[c][0] for c in chosen}
    recs = {clusters[j][0]: lines for j, lines in sm.records(silva_dir / "reps.fasta") if clusters[j][0] in reps}
    wanted = (m for c in chosen for m in clusters[c][1 : sm.MEMBERS])
    for m, (_, lines) in zip(wanted, sm.records(Path(members)), strict=True):
        recs[m] = lines
    sm.write_db(db, [clusters[c][: sm.MEMBERS] for c in chosen], recs, sm.read_tax(silva_dir / "trimmed.tax"))


# --------------------------------------------------------------- SILVA lineages
#
# A genome's lineage, suggested from SILVA-SSU: its full 16S copies mapped by MAPseq against
# a mini database of the clusters they rank highest (the same prefilter as a part's), every
# hit printed. A copy's candidates are the lineages of its hits that cover most of it at
# its best identity, near enough; a genome's, its copies' together.
LINEAGE_TOP = 50  # clusters per copy: a full-length copy ranks its own taxon's at the top
LINEAGE_MARGIN = 0.005  # identity below a copy's best hit that is still as good
LINEAGE_COVER = 0.9  # of the copy a hit must cover: SILVA holds partial sequences
LINEAGE_ARGS = ["-nthreads", "1", "-seed", "12", "-tophits", "80", "-topotus", "40", "-outfmt", "simple", "-print_hits"]


def lineage_clusters(fastas: list[str], silva: str, work: str, top: int = LINEAGE_TOP) -> dict[str, Any]:
    """The SILVA clusters ``fastas``' (workspace genomes') distinct 16S copies rank in their
    ``top``, all copies into ``<work>/copies.fasta``. Answers ``clusters`` and ``ranges``, the
    byte ranges of ``<silva>/members.fasta.gz`` :func:`lineage_db` reads.
    ponytail: ranks one genome at a time (16 MB per distinct copy); batch if it is slow."""
    reps = [sm.sequence(lines) for _, lines in sm.records(Path(silva) / "reps.fasta")]
    common = np.load(Path(silva) / "common_kmers.npy")
    chosen: set[int] = set()
    for fasta in fastas:
        copies = list(dict.fromkeys(sm.read_queries(Path(fasta)).values()))
        chosen.update(sm.selected(sm.rank_clusters(copies, reps, common), top, len(reps)))
    Path(work).mkdir(parents=True, exist_ok=True)
    (Path(work) / "copies.fasta").write_text("".join(Path(f).read_text() for f in fastas))
    offsets = np.load(Path(silva) / "members.offsets.npy")
    clusters = sorted(chosen)
    return {"clusters": clusters, "ranges": [[int(offsets[c]), int(offsets[c + 1])] for c in clusters]}


def lineage_db(work: str, silva: str, members: str, clusters: list[int]) -> dict[str, Any]:
    """Write ``<work>/db/`` from ``clusters`` (:func:`lineage_clusters`). Answers the MAPseq
    run of the copies against it, every hit printed (``<work>/hits.mseq``)."""
    db, dropped = Path(work) / "db", Path(silva) / "dropkmers.txt"
    _write_mini(db, Path(silva), members, clusters)
    copies = str(Path(work) / "copies.fasta")
    files = [str(db / "db.fasta"), str(db / "db.tax")]
    return {
        "args": [copies, *files, *LINEAGE_ARGS, "-dropkmers", str(dropped)],
        "inputs": [copies, *files, str(db / "db.fasta.mscluster"), str(dropped)],
        "out": str(Path(work) / "hits.mseq"),
    }


def lineages(work: str) -> dict[str, list[dict[str, Any]]]:
    """Each genome's candidate lineages from :func:`lineage_db`'s run, the best first: those
    of the most copies, then the best identity, then the deepest. Each is ``lineage``,
    ``identity`` (its best) and ``copies`` (how many of the genome's it is a candidate of)."""
    lengths = {k: len(v) for k, v in sm.read_queries(Path(work) / "copies.fasta").items()}
    taxa = dict(
        line.rstrip("\n").split("\t", 1)
        for line in (Path(work) / "db" / "db.tax").read_text().splitlines(keepends=True)
        if not line.startswith("#") and "\t" in line
    )
    hits: dict[str, list[tuple[float, str]]] = {}
    for line in (Path(work) / "hits.mseq").read_text().splitlines():
        x = line.split("\t")
        if line.startswith("#") or len(x) < 11 or x[0] not in lengths:
            continue
        # query, rank, hit, bitscore, score, identity, matches, mismatches, gaps, query start, end
        if (int(x[10]) - int(x[9])) / lengths[x[0]] >= LINEAGE_COVER and x[2] in taxa:
            hits.setdefault(x[0], []).append((float(x[5]), taxa[x[2]]))
    found: dict[str, dict[str, dict[str, Any]]] = {}
    for copy, got in hits.items():
        best = max(i for i, _ in got)
        mine: dict[str, float] = {}
        for identity, lineage in got:
            if identity >= best - LINEAGE_MARGIN:
                mine[lineage] = max(identity, mine.get(lineage, 0.0))
        genome = found.setdefault(copy.split("|", 1)[0], {})
        for lineage, identity in mine.items():
            c = genome.setdefault(lineage, {"lineage": lineage, "identity": 0.0, "copies": 0})
            c["identity"], c["copies"] = max(c["identity"], round(identity, 4)), c["copies"] + 1
    depth = lambda lineage: sum(bool(r.split("__", 1)[-1]) for r in lineage.split(";"))  # noqa: E731
    return {
        g: sorted(cs.values(), key=lambda c: (-c["copies"], -c["identity"], -depth(c["lineage"])))
        for g, cs in found.items()
    }


def align(work: str, genome: str, provenance: str, db_amplicons: str, pair: str, out: str) -> dict[str, Any]:
    """``build_panel_kernel.py align`` into the part ``out``, as ``PANEL_ALIGN`` writes it:
    the preparation's tables, ``provenance.json`` and the kernel. Answers its digests."""
    import build_panel_kernel

    template = json.loads(Path(provenance).read_text())
    genome_id = Path(genome).stem
    prov = {
        **template,
        "panel": hashlib.sha256(Path(genome).read_bytes()).hexdigest(),
        "samples": [f"{pair}@{genome_id}"],
    }
    # sramp keys a part by its Nextflow settings, which a browser build has no copy of; this
    # key is as unique (the pair's settings and the genome's content) but not sramp's.
    shared = {k: v for k, v in prov.items() if k != "matrix_key"}
    prov["matrix_key"] = "panel_" + hashlib.sha256(json.dumps(shared, sort_keys=True).encode()).hexdigest()[:16]
    prepared, part = Path(work) / "prepared", Path(out)
    shutil.rmtree(part, ignore_errors=True)
    part.mkdir(parents=True)
    for name in ("panel_translation.tsv", "sources.tsv"):
        shutil.copyfile(prepared / name, part / name)
    # As Groovy's JsonOutput writes it: compact, in the template's key order.
    (part / "provenance.json").write_text(json.dumps(prov, separators=(",", ":")) + "\n")
    decay = template["align_indel_decay"]
    build_panel_kernel.align(
        SimpleNamespace(
            prepared=prepared,
            db_amplicons=Path(db_amplicons),
            home_mseq=Path(work) / "home.mseq",
            tau=int(template["align_tau"]),
            distance_decay=str(template["align_distance_decay"]),
            indel_decay=None if decay is None else str(decay),
            model_pt=None,
            flat_sub_rate=template["flat_sub_rate"],
            flat_ins_rate=template["flat_ins_rate"],
            flat_del_rate=template["flat_del_rate"],
            ambiguity_weight=template["align_ambiguity_weight"],
            max_ambiguous_bases=template["max_ambiguous_bases"],
            max_postings=template["max_postings"],
            allow_empty=True,
            out=part / "mismapping_matrix.npz",
        )
    )
    return kernel_service.digests(part)
