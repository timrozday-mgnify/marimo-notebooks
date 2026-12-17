"""Build the site: every notebook under ``notebooks/`` exported for the browser, and an index.

Each notebook is a folder, self-contained::

    notebooks/<name>/
        notebook.py       the marimo notebook
        notebook.toml     its title and description, and what the build adds to public/
        public/           files served beside it (marimo copies this folder)
        py/               optional: Python modules the notebook imports, zipped to public/py.zip
        ...               anything else it keeps (tests, build notes) is not published

``notebook.toml``::

    title = "..."
    description = "..."
    mode = "run"                    # marimo's export mode: "run" (an app) or "edit"

    [[source]]                      # optional: files from another repo, at a commit, into py.zip
    repo = "https://github.com/owner/repo.git"
    ref = "<commit>"
    files = "bin/*.py"
    into = "name"                   # their folder in py.zip

    [[data]]                        # optional: a tarball fetched into public/, checked by sha256
    url = "https://..."
    sha256 = "..."
    into = "reference"

The site, in ``_site/``::

    index.html                      the notebooks' cards
    <name>/                         marimo's export of notebooks/<name>/

Run: ``uv run scripts/build.py [--out _site] [names...]``.
"""

from __future__ import annotations

import argparse
import hashlib
import html
import json
import shutil
import subprocess
import sys
import tarfile
import tomllib
import urllib.request
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
NOTEBOOKS = REPO / "notebooks"
CACHE = REPO / ".cache"


def notebooks() -> dict[str, dict]:
    """Every notebook folder's notebook.toml, by folder name."""
    return {
        p.parent.name: tomllib.loads(p.read_text())
        for p in sorted(NOTEBOOKS.glob("*/notebook.toml"))
        if (p.parent / "notebook.py").exists()
    }


def build(out: Path, names: list[str] | None = None) -> Path:
    found = notebooks()
    if unknown := set(names or ()) - set(found):
        raise SystemExit(f"no notebook {', '.join(sorted(unknown))} under {NOTEBOOKS}")
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    for name, meta in found.items():
        if not names or name in names:
            export(name, meta, out / name)
    (out / "index.html").write_text(index(found))
    (out / ".nojekyll").touch()
    return out


def export(name: str, meta: dict, where: Path) -> None:
    """One notebook staged (its notebook.py and public/, plus py.zip and its data) and exported."""
    folder, stage = NOTEBOOKS / name, CACHE / "stage" / name
    shutil.rmtree(stage, ignore_errors=True)
    stage.mkdir(parents=True)
    shutil.copy(folder / "notebook.py", stage / "notebook.py")
    public = stage / "public"
    if (folder / "public").is_dir():
        shutil.copytree(folder / "public", public)
    public.mkdir(exist_ok=True)
    if (folder / "py").is_dir() or meta.get("source"):
        bundle_python(folder, meta.get("source", []), public / "py.zip")
    for data in meta.get("data", []):
        tarball = fetched(data["url"], data["sha256"])
        with tarfile.open(tarball) as tar:
            tar.extractall(public / data["into"], filter="data")
    marimo = Path(sys.executable).parent / "marimo"
    subprocess.run(
        [
            str(marimo),
            "export",
            "html-wasm",
            str(stage / "notebook.py"),
            "-o",
            str(where),
            "--mode",
            meta.get("mode", "run"),
            "-f",
        ],
        check=True,
    )
    # Run every cell on opening, in edit mode too: the export writes marimo's default config,
    # whose auto_instantiate is false, and a notebook's own metadata cannot change it.
    page = where / "index.html"
    text = page.read_text()
    assert '"auto_instantiate": false' in text, "marimo's export changed: check auto_instantiate"
    page.write_text(text.replace('"auto_instantiate": false', '"auto_instantiate": true'))
    print(f"{name}: {where}")


def bundle_python(folder: Path, sources: list[dict], out: Path) -> None:
    """``py/*.py`` at the zip's top, each source's files under its ``into``, and ``pins.json``:
    this repo's commit and each source's, by repo name, for the notebook's provenance."""
    head = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    pins = {"marimo-notebooks": {"url": _origin(), "ref": head or None}}
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as bundle:
        for path in sorted((folder / "py").glob("*.py")):
            bundle.write(path, path.name)
        for source in sources:
            tree = checkout(source["repo"], source["ref"])
            for path in sorted(tree.glob(source["files"])):
                bundle.write(path, f"{source['into']}/{path.name}")
            pins[_repo_name(source["repo"])] = {"url": source["repo"], "ref": source["ref"]}
        bundle.writestr("pins.json", json.dumps(pins, indent=2))


def _origin() -> str | None:
    url = subprocess.run(["git", "-C", str(REPO), "remote", "get-url", "origin"], capture_output=True, text=True)
    return url.stdout.strip() or None


def _repo_name(repo: str) -> str:
    return repo.rstrip("/").removesuffix(".git").rsplit("/", 1)[-1]


def checkout(repo: str, ref: str) -> Path:
    """``repo`` at ``ref``, fetched once into .cache/sources/."""
    path = CACHE / "sources" / f"{_repo_name(repo)}-{ref[:12]}"
    if not (path / ".fetched").exists():
        path.mkdir(parents=True, exist_ok=True)
        git = ["git", "-C", str(path)]
        subprocess.run([*git, "init", "-q"], check=True)
        subprocess.run([*git, "fetch", "-q", "--depth", "1", repo, ref], check=True)
        subprocess.run([*git, "checkout", "-q", "FETCH_HEAD"], check=True)
        (path / ".fetched").touch()
    return path


def fetched(url: str, sha256: str) -> Path:
    """``url``'s file, downloaded once into .cache/data/ and refused unless its sha256 matches."""
    path = CACHE / "data" / sha256
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        partial = path.with_suffix(".partial")
        with urllib.request.urlopen(url) as res, partial.open("wb") as fh:
            shutil.copyfileobj(res, fh)
        partial.rename(path)
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1 << 20):
            digest.update(chunk)
    if digest.hexdigest() != sha256:
        path.unlink()
        raise SystemExit(f"{url}: sha256 {digest.hexdigest()}, not notebook.toml's {sha256}")
    return path


def index(found: dict[str, dict]) -> str:
    cards = "\n".join(
        f'<a class="card" href="{name}/"><h2>{html.escape(m["title"])}</h2><p>{html.escape(m.get("description", ""))}</p></a>'
        for name, m in found.items()
    )
    return (REPO / "scripts" / "index.html").read_text().replace("<!-- notebooks -->", cards)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build the site.")
    parser.add_argument("names", nargs="*", help="only these notebooks (the index lists them all)")
    parser.add_argument("--out", type=Path, default=REPO / "_site")
    args = parser.parse_args()
    print(build(args.out, args.names))
