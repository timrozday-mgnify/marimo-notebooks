# How the SRAMP notebook's binaries and reference are made

Nothing here runs in the build: these are the recipes for what `public/vendor/` holds and
what `notebook.toml`'s `[[data]]` tarball holds. Rebuild one, commit it (or publish a new
release), and update `notebook.toml`.

## WebAssembly tools (`public/vendor/`)

Each needs Docker; run from `notebooks/sramp/`.

| Tool | What for | Build |
|---|---|---|
| MAPseq 2.1.1b (`mapseq/`), GPL-3 (`MAPseq-COPYING`) | Maps a genome's 16S copies against a SILVA mini database, as AAP maps reads | `docker build -t mapseq-wasm tools/mapseq-wasm && docker run --rm -v "$PWD/public/vendor/mapseq:/out" mapseq-wasm cp /dist/mapseq.mjs /dist/mapseq.wasm /out/` |
| Infernal 1.1.5 cmsearch (`infernal/`), BSD (`infernal-LICENSE`), with Rfam 15.0's bacterial and archaeal SSU models (`ssu.cm`) | Finds an assembly's 16S genes when the 27F/1492R primers miss them | `docker build -t infernal-wasm tools/infernal-wasm && docker run --rm -v "$PWD/public/vendor/infernal:/out" infernal-wasm sh -c 'cp /dist/cmsearch.mjs /dist/cmsearch.wasm /dist/ssu.cm /dist/infernal-LICENSE /out/'` |
| edlib 1.3.9.post1 (`edlib/`), MIT | sramp's `kernel_align`; Pyodide ships no edlib | below |

MAPseq's patches (`mapseq-wasm/patches/`) bound its memory, build it for wasm32 with one
thread, and add `-dropkmers`: the k-mer lists MAPseq itself ignores on full SILVA-SSU
(`silva-ssu-138.1.dropkmers.txt`), so a mini database maps a query as full SILVA would.

The edlib wheel, for the Pyodide marimo runs (its Python ABI, `pyemscripten_2026_0`):

```bash
uv venv -p 3.14 .cache/edlib && uv pip install -p .cache/edlib/bin/python "pyodide-build[resolve]"
PATH="$PWD/.cache/edlib/bin:$PATH" pyodide xbuildenv install 314.0.7
PATH="$PWD/.cache/edlib/bin:$PATH" pyodide build "edlib==1.3.9.post1" -o public/vendor/edlib/
```

## The reference (`sramp-reference-1.tar`, served at `public/reference/`)

A GitHub release asset of this repository, fetched by the build and checked against
`notebook.toml`'s sha256. Every file in it is listed with its sha256 in its folder's
`manifest.json`, which the notebook checks each file against as it reads it.

- `silva/`: SILVA SSU 138.1 (CC BY 4.0) as the notebook reads it: its MAPseq clusters
  (`SILVA-SSU.fasta.mscluster.gz`), each cluster's representative (`reps.fasta.gz`), the
  members (`members.fasta.gz`, read by byte range through `members.offsets.npy`), the
  taxonomy (`trimmed.tax.gz`), and MAPseq's ignored k-mers (`dropkmers.txt`). A genome's
  kernel part maps its copies against the members of the clusters they could hit.
- `pairs/`: the primer pairs a kernel can be made under. Each is sramp's panel preparation
  run once over SILVA-SSU for that pair: its extracted SILVA amplicons (`amplicons.fasta.gz`),
  their accession set (`db_refs_*.npz`) and the settings every part is built with
  (`provenance.json`). One pair is prepared: `515-YF-806BR-tailed` (V4), the 515F/806R pair
  as AAP reports it when the oligos carry two extra 5' bases.

Preparing another pair is sramp's panel preparation (superresolution-amplicon's
`PANEL_PREPARE`, on a cluster: it extracts and aligns every SILVA-SSU amplicon under the
pair), then its outputs added under `pairs/<id>/` and to `pairs/manifest.json`, and a new
release tarball.
