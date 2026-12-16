# CLAUDE.md

A static site of marimo notebooks that run in the browser (Pyodide); README.md has the layout.

- **A notebook is its folder.** `notebooks/<name>/` holds everything it needs (`notebook.py`,
  `notebook.toml`, `public/`, `py/`, `tests/`). Never share code between notebook folders; the
  only shared code is `scripts/`.
- **Other repos' code is pinned, not copied.** A `[[source]]` in notebook.toml bundles another
  repo's files at a commit into py.zip; fix them there and bump the `ref`.
- **Big files are release assets.** A `[[data]]` tarball with its sha256; never commit them.
- **Versions match Pyodide.** pyproject's dev pins are what marimo's Pyodide ships (v314.0.0
  for marimo 0.25.2), so the CPython tests run what the browser runs. Bump them with marimo.
- **Apps hide exceptions.** A notebook in run mode shows "An internal error occurred" for an
  exception: show failures as output (the SRAMP notebook's `progress()` does).

## Testing

`uv run pytest` (tests/ and each notebooks/*/tests/), `uv run ruff check .`,
`uv run marimo check notebooks/*/notebook.py`. A change a notebook's page shows is checked in a
browser: `uv run scripts/build.py <name>`, `uv run scripts/serve.py`, http://localhost:9000.
