"""The site's build: a notebook folder's export, public/ files, py.zip with pins.json, and the index."""

import json
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "scripts"))
import build  # noqa: E402

NOTEBOOK = """import marimo
app = marimo.App()


@app.cell
def _():
    import marimo as mo
    return (mo,)
"""


def test_a_notebook_folder_becomes_a_page_of_the_site(tmp_path, monkeypatch):
    folder = tmp_path / "notebooks" / "demo"
    (folder / "public").mkdir(parents=True)
    (folder / "py").mkdir()
    (folder / "notebook.py").write_text(NOTEBOOK)
    (folder / "notebook.toml").write_text('title = "A <demo>"\ndescription = "Shows the build."\n')
    (folder / "public" / "data.txt").write_text("served")
    (folder / "py" / "helper.py").write_text("X = 1\n")
    (folder / "tests").mkdir()  # kept in the repo, not published
    (tmp_path / "notebooks" / "notes").mkdir()  # no notebook.py: not a notebook
    monkeypatch.setattr(build, "NOTEBOOKS", tmp_path / "notebooks")
    monkeypatch.setattr(build, "CACHE", tmp_path / ".cache")

    site = build.build(tmp_path / "_site")

    page = site / "demo"
    assert (page / "index.html").exists() and (page / "assets").is_dir()
    assert (page / "public" / "data.txt").read_text() == "served"
    assert not (page / "tests").exists()
    with zipfile.ZipFile(page / "public" / "py.zip") as bundle:
        assert set(bundle.namelist()) == {"helper.py", "pins.json"}
        assert "marimo-notebooks" in json.loads(bundle.read("pins.json"))
    index = (site / "index.html").read_text()
    assert 'href="demo/"' in index and "A &lt;demo&gt;" in index and "Shows the build." in index
    assert "notes" not in index
    assert (site / ".nojekyll").exists()


def test_data_with_the_wrong_digest_is_refused(tmp_path, monkeypatch):
    monkeypatch.setattr(build, "CACHE", tmp_path)
    source = tmp_path / "data.tar"
    source.write_bytes(b"not what was published")
    try:
        build.fetched(source.as_uri(), "0" * 64)
    except SystemExit as e:
        assert "sha256" in str(e)
    else:
        raise AssertionError("a tarball with another digest was accepted")
    assert not (tmp_path / "data" / ("0" * 64)).exists()
