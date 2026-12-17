# marimo notebooks

Interactive [marimo](https://marimo.io) notebooks for MGnify data that run entirely in the
browser: their Python runs on [Pyodide](https://pyodide.org) (WebAssembly), so the site is
static files on GitHub Pages, with no server. Each notebook is self-contained; the site is
an index of them.

| Notebook | What it does |
|---|---|
| [`sramp`](notebooks/sramp/) | Re-interprets a public MGnify study's amplicon analyses over genomes you upload, with [superresolution-amplicon](https://github.com/timrozday-mgnify/superresolution-amplicon) |

## Layout

```
notebooks/<name>/        one notebook, everything it needs
    notebook.py          the marimo notebook
    notebook.toml        title, description, and what the build adds (below)
    public/              files served beside it: marimo copies this folder into the export
    py/                  optional: Python modules it imports, zipped to public/py.zip
    tests/               optional: its own tests, under CPython (not published)
    ...                  anything else it keeps (build recipes, notes; not published)
scripts/build.py         exports every notebook into _site/<name>/ and writes _site/index.html
scripts/index.html       the index page's template
scripts/serve.py         serves _site/ locally, as Pages does
tests/                   the build's own tests
```

A notebook's folder is all it can see: nothing is shared between notebooks except the build,
so one can be added, moved or deleted without touching the others.

### notebook.toml

```toml
title = "Shown on the index"
description = "One or two sentences, also on the index."
mode = "edit"           # "edit": marimo's editor (cells, sidebar, app view); "run": the app alone

[[source]]              # optional: files from another repository, at a commit, into py.zip
repo = "https://github.com/owner/repo.git"
ref = "<full commit sha>"
files = "bin/*.py"
into = "name"           # their folder in py.zip

[[data]]                # optional: a tarball unpacked into public/<into>/ at build time
url = "https://github.com/<this repo>/releases/download/<tag>/<file>.tar"
sha256 = "<its sha256>"
into = "reference"
```

Either mode runs every cell on opening (the build sets marimo's `auto_instantiate`). In edit
mode a reader can read and change the code; changes stay in their tab.

`py.zip` also holds `pins.json`: this repository's commit and each source's, for a notebook
to record what produced its results.

Large data goes in a release of this repository, not in git: the build fetches it once,
refuses it unless its sha256 matches, and puts it in the Pages site, where the notebook
reads it from its own origin (no CORS).

## Adding a notebook

1. `mkdir notebooks/<name>` with a `notebook.py` (`uv run marimo edit notebooks/<name>/notebook.py`)
   and a `notebook.toml`.
2. Code beyond a few cells goes in `py/` with tests in `tests/`; the notebook's setup cell
   unzips `public/py.zip` and puts it on `sys.path`, as [the SRAMP notebook's](notebooks/sramp/notebook.py) does.
   Packages its modules import (not its cells: marimo installs those) are installed there too,
   with `micropip` or `pyodide_js.loadPackage`, at the versions `pyproject.toml` pins for the tests.
3. Paths in the browser: the notebook's own folder is
   `js.location.origin + js.location.pathname.rsplit("/assets/", 1)[0] + "/"` (marimo's
   worker runs from `<notebook>/assets/`), so `public/...` resolves under any site root.
4. Check it: `uv run pytest`, `uv run marimo check notebooks/<name>/notebook.py`, then build
   and open it (below).

## Building and running locally

```bash
uv sync
```

```bash
uv run scripts/build.py
```

```bash
uv run scripts/serve.py
```

Then open http://localhost:9000. `uv run scripts/build.py <name>` builds one notebook (the
index still lists them all).

## Publishing

`.github/workflows/pages.yml` tests every push and pull request, and on `main` builds the site
and publishes it to GitHub Pages (Settings > Pages > Source: GitHub Actions). It names no
repository, so the same workflow publishes from wherever the repository lives.

## MGnify's API and CORS

A notebook calls MGnify's API from the browser, so the API must allow the site's origin. It
allows `https://docs.mgnify.org`, `https://www.ebi.ac.uk` and `http://localhost:9000`, not
GitHub Pages: from `*.github.io`, listing a study fails with a network error. EBI's FTP, where
result files are, allows any origin. To make the notebooks work where they are published,
either add the site's origin to the API's allowed origins (emgapi's `CORS_ALLOWED_ORIGINS`),
or publish under an allowed origin (`docs.mgnify.org`).

## Licences

This repository's code: Apache-2.0 (`LICENSE`). Each notebook's third-party binaries and data
carry their own licences beside them (for SRAMP, `notebooks/sramp/tools/README.md`).
