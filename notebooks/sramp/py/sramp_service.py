"""Reinterpret MGnify OTU results over a panel kernel: sramp's ``--panel_kernel`` run, in-process.

MGnify's amplicon pipeline (V6) is amplicon-analysis-pipeline (AAP), so each sample's
``taxonomy-summary/SILVA-SSU/*.mseq`` is AAP's MAPseq classification of its merged reads against
SILVA-SSU: what sramp's ``mseq:`` input takes. No reads are fetched. For each sample this runs
sramp's ``INFER_COMPOSITION`` then ``CHECK_COMPOSITION_FIT``, its scripts unchanged, called
through their own ``main()`` with the arguments sramp's ``conf/modules.config`` passes at
``nextflow.config``'s defaults, so it publishes the tree sramp does
(``<out>/results/composition/<sample>/<sample>.*``).

One difference: the fit is sramp's numpy backend (``--backend numpy``), as torch and pyro do
not run in Pyodide.
"""

from __future__ import annotations

import contextlib
import csv
import json
import logging
import shutil
import sys
from collections import Counter
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import kernel_service  # noqa: F401  (puts sramp's bin/ on sys.path)

log = logging.getLogger("sramp_service")

# sramp's nextflow.config defaults, as conf/modules.config passes them to INFER_COMPOSITION.
INFER_ARGS = [
    *("--mode", "vi", "--alpha", "0.5", "--steps", "3000", "--lr", "0.02"),
    *("--num-samples", "500", "--warmup", "500", "--min-infer-reads", "1000"),
    *("--presence-prior", "0.01", "--presence-temp", "1.0"),
    *("--backend", "numpy"),
]
FIT_ARGS = ["--min-infer-reads", "1000"]
# What INFER_COMPOSITION publishes from its output directory, when the fit wrote it.
PUBLISHED = (
    "inferred_composition.csv",
    "inference_diagnostics.csv",
    "posterior_draws.npz",
    "panel_source_reads.csv",
    "presence_evidence.csv",
    "loss_trace.csv",
    "ambiguity_pairs.csv",
    "ambiguity_sets.csv",
    "lca_composition.csv",
    "inferred_panel_members.csv",
)


@contextlib.contextmanager
def _argv(args: list[Any]) -> Iterator[None]:
    saved = sys.argv
    sys.argv = [str(a) for a in args]
    try:
        yield
    finally:
        sys.argv = saved


def _first_sequence(path: Path) -> str | None:
    """A FASTA's first sequence, uppercased; None when there is none."""
    if not path.exists():
        return None
    seq: list[str] = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if seq:
                break
        else:
            seq.append(line.strip())
    return "".join(seq).upper() or None


def samples(results: str) -> dict[str, dict[str, Any]]:
    """Each sample folder of an MGnify results tree (mgnify.fetch_analyses') with the ``mseq``
    sramp reads and the ``primers`` AAP identified, or the ``problem`` that leaves it out."""
    found = {}
    for sample in sorted(p for p in Path(results).iterdir() if p.is_dir()):
        mseq = sorted((sample / "taxonomy-summary" / "SILVA-SSU").glob("*.mseq*"))
        primers = tuple(
            _first_sequence(sample / "primer-identification" / f"{d}_primers.fasta") for d in ("fwd", "rev")
        )
        problem = (
            "no taxonomy-summary/SILVA-SSU/*.mseq" if len(mseq) != 1
            else "no primers identified (primer-identification/)" if None in primers
            else None
        )  # fmt: skip
        found[sample.name] = {"mseq": str(mseq[0]) if mseq else None, "primers": primers, "problem": problem}
    return found


def run(results: str, kernel: str, out: str, seed: int = 42, only: list[str] | None = None) -> dict[str, Any]:
    """sramp over the bundle ``kernel`` for the MGnify results tree ``results`` (every usable sample,
    or only those in ``only``), into ``out``. Refused when the samples were amplified with more than one
    primer pair, or with another pair than the kernel's. Answers each sample's inference status,
    the samples left out and why, and the seed and arguments it ran with."""
    import check_composition_fit
    import infer_composition

    bundle, out_dir = Path(kernel), Path(out)
    provenance = json.loads((bundle / "provenance.json").read_text())
    # MGnify's OTU reads keep their primers.
    if not provenance.get("home_query_primers"):
        raise SystemExit(f"{bundle} was built with primer-trimmed home queries, which MGnify's OTU reads do not match.")
    found = {s: v for s, v in samples(results).items() if only is None or s in only}
    left_out = {s: v["problem"] for s, v in found.items() if v["problem"]}
    usable = {s: v for s, v in found.items() if not v["problem"]}
    if not usable:
        raise SystemExit("No sample has what sramp needs: " + "; ".join(f"{s}: {p}" for s, p in left_out.items()))
    pairs = Counter(v["primers"] for v in usable.values())
    if len(pairs) > 1:
        raise SystemExit(
            "These samples were amplified with different primer pairs; sramp takes one pair per run: "
            + "; ".join(f"{f} / {r} ({n} samples)" for (f, r), n in pairs.most_common())
        )
    [(fwd, rev)] = pairs
    if (fwd, rev) != (provenance["fwd_primer"], provenance["rev_primer"]):
        raise SystemExit(
            f"the samples were amplified with {fwd} / {rev}, but the kernel was built for "
            f"{provenance['fwd_primer']} / {provenance['rev_primer']}: choose the pair the samples used."
        )
    shutil.rmtree(out_dir / "results", ignore_errors=True)
    key = provenance["matrix_key"]
    status: Counter[str] = Counter()
    for i, (sample, v) in enumerate(usable.items(), 1):
        mseq = v["mseq"]
        log.info("[%d/%d samples] %s", i - 1, len(usable), sample)
        published = out_dir / "results" / "composition" / sample
        scratch = published / "out"
        common = ["--amplicon-dir", bundle, "--mismapping-matrix", bundle / "mismapping_matrix.npz"]
        with _argv(
            [
                "infer_composition.py",
                *common,
                *("--obs-mseq", mseq, "--mismapping-group-id", key),
                *("--mismapping-matrix-path", f"mismapping/{key}/mismapping_matrix.npz"),
                *("--sample-id", sample, "--seed", seed, "-o", scratch, *INFER_ARGS),
            ]
        ):
            infer_composition.main()
        for name in PUBLISHED:
            if (scratch / name).exists():
                shutil.move(scratch / name, published / f"{sample}.{name}")
        shutil.rmtree(scratch)
        with _argv(
            [
                "check_composition_fit.py",
                *("--composition", published / f"{sample}.inferred_composition.csv"),
                *("--posterior-draws", published / f"{sample}.posterior_draws.npz"),
                *("--obs-mseq", mseq, *common, "--seed", seed),
                *("-o", published / f"{sample}.fit_diagnostics.json", *FIT_ARGS),
            ]
        ):
            check_composition_fit.main()
        with open(published / f"{sample}.inference_diagnostics.csv") as fh:
            status[next(csv.DictReader(fh))["status"]] += 1
    return {
        "samples": sum(status.values()),
        "left_out": left_out,
        "status": dict(status),
        "seed": seed,
        "infer_args": INFER_ARGS,
        "fit_args": FIT_ARGS,
    }
