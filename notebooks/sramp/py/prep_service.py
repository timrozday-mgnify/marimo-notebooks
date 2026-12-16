"""What a re-interpretation makes from the chosen genomes when it runs, kept nowhere.

* :func:`amplicon_counts` — each genome's copies cut at the primers, as sramp's in-silico
  PCR cuts them (``subspecies_infer.extract_v4``), counted for the log and the RO-Crate;
* :func:`database` — a MAPseq database of their full 16S copies, for the ASV mapping;
* :func:`reference_taxonomy` — the SRAMP report's reference metadata, from whatever
  lineage each genome has (a genome with none is its own species);
* :func:`primer_suggestion` — the primers AAP identified in a fetched run.

The kernel itself is ``kernel_service.combine_genomes`` over parts from ``genome_service``.
"""

from __future__ import annotations

import hashlib
import logging
import shutil
from collections import Counter
from pathlib import Path
from typing import Any

import kernel_service  # noqa: F401  (puts sramp's bin/ on sys.path)

log = logging.getLogger("prep")


def amplicon_counts(genomes: dict[str, str], fwd: str, rev: str, mismatches: int = 3) -> dict[str, dict[str, int]]:
    """``genomes`` (id -> FASTA) cut at the primers: each one's copies, those amplified, and
    the distinct amplicons among them."""
    import build_panel_kernel
    import subspecies_infer as si

    fwd, rev = fwd.strip().upper(), rev.strip().upper()
    if not fwd or not rev:
        raise SystemExit("Enter both primers.")
    counts = {}
    for i, (genome, fasta) in enumerate(sorted(genomes.items()), 1):
        copies = si.read_fasta(Path(fasta))
        cut = [a for _, seq in copies if (a := si.extract_v4(seq, fwd, rev, mismatches))]
        counts[genome] = {
            "copies": len(copies),
            "amplified": len(cut),
            "distinct": len({build_panel_kernel.v4g(a) for a in cut}),
        }
        c = counts[genome]
        log.info(
            "[%d/%d genomes] %s: %d of %d copies amplified, %d distinct amplicons",
            i, len(genomes), genome, c["amplified"], c["copies"], c["distinct"],
        )  # fmt: skip
    return counts


def _lineage(lineage: str, genome: str) -> str:
    return lineage.strip() or f"s__{genome}"


def database(genomes: dict[str, str], lineages: dict[str, str], out: str) -> dict[str, Any]:
    """A MAPseq database of ``genomes``' full 16S copies (id -> FASTA) at ``<out>/db.fasta``
    and ``db.tax``, as sramp's ``build_mapseq_database.py`` writes one, each genome under
    its lineage or, without one, its id. Answers its lineages and digests."""
    import build_mapseq_database as bmd
    import yaml

    folder = Path(out)
    shutil.rmtree(folder, ignore_errors=True)
    folder.mkdir(parents=True)
    lineage = {g: _lineage(lineages.get(g, ""), g) for g in genomes}
    spec = {"genomes": [{"id": g, "taxonomy": lineage[g], "fasta": str(p)} for g, p in sorted(genomes.items())]}
    (folder / "genomes.yml").write_text(yaml.safe_dump(spec, sort_keys=False))
    bmd.build_database(bmd.parse_genomes(folder / "genomes.yml"), folder / "db")
    log.info("MAPseq database of %d genomes' full 16S copies", len(genomes))
    return {
        "path": str(folder),
        "taxonomy": dict(sorted(lineage.items())),
        "digests": {f: hashlib.sha256((folder / f).read_bytes()).hexdigest() for f in ("db.fasta", "db.tax")},
    }


def reference_taxonomy(lineages: dict[str, str], out: str) -> str:
    """The SRAMP report's ``reference_metadata_fp``: a ``genomes: [{id, taxonomy}]`` YAML
    each genome under its
    lineage or, without one, as its own species."""
    import yaml

    genomes = [{"id": g, "taxonomy": _lineage(lineage, g)} for g, lineage in sorted(lineages.items())]
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    Path(out).write_text(yaml.safe_dump({"genomes": genomes}, sort_keys=False))
    return out


def primer_suggestion(results: str) -> dict[str, Any]:
    """The primers AAP identified (``<sample>/primer-identification/{fwd,rev}_primers.fasta``
    under ``results``): for each strand, the commonest sequence, its name and how many
    samples had it."""
    found: dict[str, Counter] = {"fwd": Counter(), "rev": Counter()}
    samples = 0
    for folder in sorted(Path(results).glob("*/primer-identification")):
        samples += 1
        for strand in found:
            fasta = folder / f"{strand}_primers.fasta"
            if fasta.exists():
                lines = fasta.read_text().split()
                found[strand].update((n.lstrip(">"), q.upper()) for n, q in zip(lines[::2], lines[1::2], strict=False))
    answer: dict[str, Any] = {"samples": samples}
    for strand, counter in found.items():
        if counter:
            (name, seq), n = counter.most_common(1)[0]
            answer[strand] = {"name": name, "seq": seq, "samples": n}
    return answer
