"""RO-Crate metadata for a download: what went in, what ran, what came out.

``metadata`` answers ``ro-crate-metadata.json`` (RO-Crate 1.1, Process Run Crate profile)
for a zip ``outputs_service.bundle`` writes. Each step the notebook ran is a ``CreateAction``
with its instrument (the pinned code), its objects (inputs and parameters) and its
results (files in the zip), so a reader can re-run it:

* fetch — the chosen MGnify analyses' results;
* kernel — made for the reinterpretation from the chosen genomes: each genome with its
  metadata (name, taxon, lineage, where it came from, whether its part was built in the
  browser or taken from this browser's cache) and its 16S copies (ENA accession, sha256), each copy's amplicon
  under the primers (sramp's ``v4g`` id and full sha256), the primers themselves and how
  many copies each genome amplified (``build_panel_kernel.py combine``);
* reinterpret — sramp over the selected analyses, with its seed and arguments;

Inputs not in the zip (MGnify results, the hosted reference) are named by URL and sha256.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any
from urllib.parse import quote

import kernel_service  # noqa: F401  (puts sramp's bin/ on sys.path)

CONTEXT = [
    "https://w3id.org/ro/crate/1.1/context",
    {"sha256": "https://w3id.org/ro/terms/workflow-run#sha256", "BioSample": "https://bioschemas.org/BioSample"},
]
PROFILES = ["https://w3id.org/ro/wfrun/process/0.5", "https://w3id.org/ro/crate/1.1"]
ENA = "https://www.ebi.ac.uk/ena/browser/view/"
MGNIFY = "https://www.ebi.ac.uk/metagenomics/analyses/"
APP = "#software/marimo-notebooks"
SRAMP = "#software/superresolution-amplicon"


def _ref(entity_id: str) -> dict[str, str]:
    return {"@id": entity_id}


def _sha256(data: bytes | str) -> str:
    return hashlib.sha256(data.encode() if isinstance(data, str) else data).hexdigest()


class _Graph:
    """The crate's flat @graph, one entity per @id."""

    def __init__(self) -> None:
        self.entities: dict[str, dict[str, Any]] = {}

    def add(self, entity_id: str, entity_type: str | list[str], **properties: Any) -> dict[str, str]:
        entity = self.entities.setdefault(entity_id, {"@id": entity_id, "@type": entity_type})
        entity.update({k: v for k, v in properties.items() if v not in (None, "", [])})
        return _ref(entity_id)

    def parameter(self, action: str, name: str, value: Any) -> dict[str, str]:
        text = value if isinstance(value, str) else json.dumps(value)
        return self.add(f"{action}/param/{name}", "PropertyValue", name=name, value=text)


def metadata(
    title: str,
    files: dict[str, dict[str, Any]],
    record: dict[str, Any],
    software: dict[str, Any],
    created: str,
    kernel: str | None = None,
) -> dict[str, Any]:
    """``ro-crate-metadata.json`` for a zip of ``files`` (name -> ``{sha256, size}``).

    ``record`` is what the notebook recorded about its steps (``run``, ``kernel``,
    ``reinterpret``, ``reference``);
    each one present becomes an action. ``kernel`` is the kernel bundle's directory, its
    panel at ``<kernel>.panel.fasta``; the genomes' metadata is the record's.
    """
    g = _Graph()
    g.add("ro-crate-metadata.json", "CreativeWork", conformsTo=_ref("https://w3id.org/ro/crate/1.1"), about=_ref("./"))
    for profile in PROFILES:
        g.add(profile, "CreativeWork", name=profile.rsplit("/", 2)[-2].replace("wfrun", "Process Run Crate"))
    parts = [g.add(name, "File", sha256=f["sha256"], contentSize=f["size"]) for name, f in sorted(files.items())]
    _software(g, software)
    under = lambda *paths: [_ref(n) for n in sorted(files) if any(f"/{p}" in f"/{n}" for p in paths)]  # noqa: E731

    actions = []
    if run := record.get("run"):
        actions.append(
            g.add(
                "#fetch",
                "CreateAction",
                name=f"Fetch MGnify study {run['study']}'s chosen analyses' results (SILVA-SSU .mseq, primers)",
                instrument=_ref(APP),
                object=[g.parameter("#fetch", "study", run["study"]), *_selection(g, run.get("selected", []))],
            )
        )
    if (spec := record.get("kernel")) and kernel:
        actions.append(
            _kernel(g, spec, Path(kernel), record.get("reference", {}), under("kernel/", "kernel.panel.fasta"))
        )
    if reinterpret := record.get("reinterpret"):
        params = {k: reinterpret[k] for k in ("seed", "infer_args", "fit_args") if k in reinterpret}
        actions.append(
            g.add(
                "#reinterpret",
                "CreateAction",
                name="Reinterpret the selected MGnify OTU results over the panel kernel (sramp, numpy backend)",
                instrument=_ref(SRAMP),
                object=[
                    *_selection(g, reinterpret.get("selected", [])),
                    *([_ref("#kernel")] if "#kernel" in g.entities else []),
                    *(g.parameter("#reinterpret", k, v) for k, v in params.items()),
                ],
                result=under("sramp-results/"),
            )
        )

    g.add(
        "./",
        "Dataset",
        name=title,
        description="Made by the SRAMP notebook (marimo-notebooks): MGnify amplicon results reinterpreted with sramp "
        "in the browser. run-manifest.json holds the same record as plain JSON.",
        datePublished=created,
        conformsTo=[_ref(p) for p in PROFILES],
        hasPart=parts,
        mentions=actions,
    )
    return {"@context": CONTEXT, "@graph": list(g.entities.values())}


def _software(g: _Graph, software: dict[str, Any]) -> None:
    """The code each action names as its instrument, at the commits the build recorded (pins.json)."""
    pins = software.get("pins") or {}
    for name in ("marimo-notebooks", "superresolution-amplicon"):
        pin = pins.get(name) or {}
        g.add(f"#software/{name}", "SoftwareApplication", name=name, version=pin.get("ref"), url=pin.get("url"))
    g.add("#software/python", "SoftwareApplication", name="Python", version=software.get("python"))
    if software.get("pyodide"):
        g.add("#software/pyodide", "SoftwareApplication", name="Pyodide", version=software["pyodide"])


def _analysis(g: _Graph, accession: str, run: str = "", sample: dict[str, str] | None = None) -> dict[str, str]:
    based_on = []
    if run:
        about = []
        if sample:
            sample_id = (
                ENA + sample["sample_accession"] if sample.get("sample_accession") else f"#sample/{sample['sample_id']}"
            )
            about = [g.add(sample_id, "BioSample", name=sample["sample_id"], identifier=sample.get("sample_accession"))]
        based_on = [g.add(ENA + run, "Dataset", name=f"ENA run {run}", identifier=run, about=about)]
    return g.add(
        MGNIFY + accession, "Dataset", name=f"MGnify analysis {accession}", identifier=accession, isBasedOn=based_on
    )


def _selection(g: _Graph, rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """The selected rows' analyses, each based on its ENA run, which is about its sample."""
    return [_analysis(g, r["analysis"], r.get("run", ""), r) for r in rows if r.get("analysis")]


def _taxon(g: _Graph, lineage: str) -> dict[str, str] | None:
    species = next((r[3:].replace("_", " ") for r in lineage.split(";") if r.startswith("s__") and r[3:]), "")
    if not lineage:
        return None
    return g.add(
        f"#taxon/{quote(lineage, safe='')}",
        "Taxon",
        name=species or lineage,
        taxonRank="species" if species else None,
        description=lineage,
    )


def _genome(g: _Graph, genome: str, meta: dict[str, Any], **more: Any) -> dict[str, str]:
    """A genome with the metadata the notebook holds for it (all of it optional but the id)."""
    return g.add(
        f"#genome/{genome}",
        "BioChemEntity",
        name=meta.get("name") or genome,
        identifier=genome,
        description="The genome's 16S rRNA gene copies"
        + (f", from {meta['from']}" if meta.get("from") else "")
        + (f"; {meta['taxon']}" if meta.get("taxon") else ""),
        sha256=meta.get("sha256"),
        taxonomicRange=_taxon(g, meta.get("lineage", "")),
        **more,
    )


def _kernel(
    g: _Graph,
    spec: dict[str, Any],
    kernel: Path,
    reference: dict[str, Any],
    result: list[dict[str, str]],
) -> dict[str, str]:
    import build_panel_kernel
    import split_panel
    import subspecies_infer as si

    provenance = json.loads((kernel / "provenance.json").read_text())
    fwd, rev, mismatches = provenance["fwd_primer"], provenance["rev_primer"], provenance["primer_mismatches"]
    panel = Path(f"{kernel}.panel.fasta")
    meta = spec.get("genomes", {})
    records = si.read_fasta(panel)
    genomes = {}
    for genome, chunk in split_panel.genome_chunks(panel).items():
        copies = []
        for header, seq in ((h, s) for h, s in records if si.genome_of_header(h) == genome):
            fields = header.split("|")
            accession = fields[3] if len(fields) > 3 and fields[2] == "ENA" else ""
            copy = g.add(
                f"#copy/{quote(header, safe='')}",
                "Gene",
                name=f"{genome} 16S rRNA copy {fields[1] if len(fields) > 1 else ''}".strip(),
                identifier=header,
                sha256=_sha256(seq),
                contentSize=len(seq),
                sameAs=_ref(ENA + accession) if accession else None,
                description=fields[4] if len(fields) > 4 else None,
            )
            copies.append(copy)
            if amplicon := si.extract_v4(seq, fwd, rev, mismatches):
                v4g = build_panel_kernel.v4g(amplicon)
                entity = g.entities.get(f"#amplicon/{v4g}")
                based_on = (entity or {}).get("isBasedOn", []) + [copy]
                g.add(
                    f"#amplicon/{v4g}",
                    "CreativeWork",
                    name=v4g,
                    identifier=v4g,
                    additionalType="16S rRNA amplicon, primers trimmed (in-silico PCR, build_panel_kernel.py)",
                    sha256=_sha256(amplicon),
                    contentSize=len(amplicon),
                    isBasedOn=based_on,
                )
        genomes[genome] = _genome(
            g,
            genome,
            meta.get(genome, {}) | {"sha256": meta.get(genome, {}).get("sha256") or _sha256(chunk)},
            hasBioChemEntityPart=copies,
            isPartOf=_ref("kernel.panel.fasta"),
        )
    references = [
        g.add(f"#reference{path}", "CreativeWork", name=path.rsplit("/", 1)[-1], url=f["url"], sha256=f.get("sha256"))
        for path, f in sorted(reference.items())
        if path.startswith(("/pairs/", "/silva/")) and f.get("sha256")
    ]
    pair = spec.get("pair", "")
    parts = {genome: m.get("part") for genome, m in meta.items() if m.get("part")}
    return g.add(
        "#kernel",
        "CreateAction",
        name=f"Make the panel kernel of the chosen genomes under primer pair {pair} (build_panel_kernel.py combine)",
        instrument=_ref(SRAMP),
        object=[
            g.parameter("#kernel", "primer_pair", pair),
            g.parameter("#kernel", "forward_primer", fwd),
            g.parameter("#kernel", "reverse_primer", rev),
            g.parameter("#kernel", "primer_mismatches", mismatches),
            g.parameter("#kernel", "amplicons_per_genome", spec.get("amplicons", {})),
            g.parameter("#kernel", "parts", parts),
            *genomes.values(),
            *references,
        ],
        result=result,
    )
