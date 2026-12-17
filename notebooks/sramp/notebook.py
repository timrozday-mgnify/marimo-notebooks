import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", app_title="SRAMP: re-interpret amplicon analyses over your genomes")


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Re-interpret amplicon analyses over your genomes

    MGnify classifies each amplicon sample's reads against SILVA. If you know which organisms
    could be in your samples (a synthetic community, isolates you sequenced), this notebook
    re-reads those same classifications over **your genomes** with
    [superresolution-amplicon](https://github.com/timrozday-mgnify/superresolution-amplicon) (sramp):
    it builds a kernel of how each genome's 16S copies are classified, and infers each sample's
    composition over the genomes, with uncertainty. No reads are downloaded.

    Everything runs in this browser tab. Your genomes are kept in this browser only.

    1. **Analyses**: an MGnify study's amplicon analyses, and their result files: any public
       study, or your own private ones once you sign in with your Webin account.
    2. **Genomes**: upload genome assemblies (FASTA) or 16S copies; name them and set their taxa.
    3. **Re-interpret**: choose the primers the study used, and run sramp.
    """)
    return


@app.cell(hide_code=True)
def _(analyses_table, fetch_files, get_analyses, get_fetched, get_webin, list_analyses, mo, sign_in, sign_out, study):
    _fetched = get_fetched()
    _summary = f"{len(_fetched['samples'])} samples fetched from {_fetched['study']}" if _fetched else "none fetched"
    _webin = get_webin()
    if _webin and "token" in _webin:
        _mine = ", ".join(
            f"{s['accession']} ({s['title']})" if s["title"] else s["accession"] for s in _webin["studies"]
        )
        _account = mo.vstack(
            [
                mo.hstack([mo.md(f"Signed in as **{_webin['username']}**."), sign_out], justify="start"),
                mo.md(f"Your studies: {_mine or 'none in MGnify yet'}."),
            ]
        )
    else:
        _account = mo.vstack(
            [
                mo.md("Private studies: sign in with your Webin account (optional)."),
                *([mo.callout(mo.md(f"Signing in failed: {_webin['error']}"), kind="danger")] if _webin else []),
                sign_in,
            ]
        )
    mo.vstack(
        [
            mo.md(f"## 1. Analyses\n\n{_summary}"),
            _account,
            mo.hstack([study, list_analyses], justify="start"),
            *([analyses_table, fetch_files] if get_analyses() else []),
        ]
    )
    return


@app.cell(hide_code=True)
async def _(browser_io, get_webin, list_analyses, mgnify, mo, progress, set_analyses, set_fetched, study):
    if list_analyses.value:
        _accession = study.value.strip()
        mo.stop(
            not _accession,
            mo.callout(mo.md("Name an MGnify study (MGYS…) or its ENA accession (PRJEB…)."), kind="warn"),
        )
        with progress(f"Listing {_accession}'s amplicon analyses…"):
            _rows = await mgnify.study_analyses(browser_io.fetch, _accession, (get_webin() or {}).get("token"))
        mo.stop(not _rows, mo.callout(mo.md(f"MGnify lists no amplicon analyses for {_accession}."), kind="warn"))
        set_analyses({"study": _accession, "rows": _rows})
        set_fetched(None)
    return


@app.cell(hide_code=True)
async def _(analyses_table, browser_io, fetch_files, get_analyses, get_webin, mgnify, mo, progress, set_fetched):
    if fetch_files.value:
        _chosen = analyses_table.value.to_dict("records")
        mo.stop(not _chosen, mo.callout(mo.md("Tick at least one analysis."), kind="warn"))
        _study = get_analyses()["study"]
        _dir = f"/data/{_study}"
        with progress(f"Fetching the result files of {len(_chosen)} analyses…"):
            await mgnify.fetch_analyses(
                browser_io.fetch, f"{_dir}/mgnify-results", _chosen, (get_webin() or {}).get("token")
            )
        set_fetched({"study": _study, "dir": _dir, "samples": [r["sample"] for r in _chosen], "rows": _chosen})
    return


@app.cell(hide_code=True)
def _(
    assembly,
    chosen_genomes,
    export_genomes,
    genome_editor,
    genomes_table,
    get_workspace,
    import_zip,
    mo,
    remove_genomes,
    save_edits,
    suggest_taxa,
    upload,
):
    _n = len(get_workspace()["genomes"])
    mo.vstack(
        [
            mo.md(f"## 2. Genomes\n\n{len(chosen_genomes)} of {_n} ticked: the ticked genomes are those sramp uses."),
            mo.hstack([upload, assembly], justify="start"),
            genomes_table,
            mo.hstack([remove_genomes, export_genomes, import_zip], justify="start"),
            mo.accordion(
                {
                    "Edit names and taxa": mo.vstack(
                        [
                            mo.md(
                                "Edit as in a spreadsheet: paste a block of cells, or drag across cells to copy "
                                "them. A cell with SILVA's suggestions has a ▾. Editing a genome's id renames it."
                            ),
                            genome_editor,
                            mo.hstack([save_edits, suggest_taxa], justify="start"),
                        ]
                    )
                }
            ),
        ]
    ).style({"overflow-x": "auto"})
    return


@app.cell(hide_code=True)
async def _(Path, added, assembly, browser_io, mo, progress, set_workspace, upload, workspace_service):
    # Each file on its own: one that fails is reported and the rest are still added. An assembly's
    # 16S genes: the 27F/1492R primers, else cmsearch with Rfam's SSU models.
    import gzip as _gzip
    import hashlib as _hashlib

    _new = [f for f in upload.value if (f.name, _hashlib.sha256(f.contents).hexdigest()) not in added]
    mo.stop(not _new)
    _done, _failed = [], {}
    with progress(f"Adding {len(_new)} genome files…") as _say:
        for _i, _f in enumerate(_new):
            _at = f"[{_i + 1}/{len(_new)} files] {_f.name}"
            try:
                _path = Path("/uploads") / _f.name.removesuffix(".gz")
                _path.parent.mkdir(parents=True, exist_ok=True)
                _path.write_bytes(_gzip.decompress(_f.contents) if _f.name.endswith(".gz") else _f.contents)
                if not assembly.value:
                    _say(f"{_at}: adding its 16S copies")
                    set_workspace(workspace_service.add_copies(str(_path)))
                else:
                    try:
                        _say(f"{_at}: finding its 16S genes (27F/1492R in-silico PCR)")
                        set_workspace(workspace_service.add_assembly(str(_path)))
                    except SystemExit as _miss:
                        _say(f"{_at}: {_miss}; trying cmsearch (Rfam SSU models)")
                        _cm = await browser_io.cmsearch(str(_path), f"{_path}.tbl")
                        set_workspace(workspace_service.add_assembly_cmsearch(str(_path), f"{_path}.tbl", _cm))
                added.add((_f.name, _hashlib.sha256(_f.contents).hexdigest()))
                _done.append(_f.name)
            except (Exception, SystemExit) as _e:
                _failed[_f.name] = browser_io.message(_e)
                _say(f"{_at}: not added: {_failed[_f.name]}")
    if _done:
        await browser_io.save_workspace()
    _lines = [f"Added {len(_done)} of {len(_new)} files."] + [f"- **{n}**: {why}" for n, why in _failed.items()]
    mo.output.append(mo.callout(mo.md("\n".join(_lines)), kind="danger" if _failed else "success"))
    return


@app.cell(hide_code=True)
async def _(browser_io, get_workspace, mo, progress, reference, set_workspace, steps, suggest_taxa, workspace_service):
    mo.stop(not suggest_taxa.value)
    _todo = {g: w for g, w in get_workspace()["genomes"].items() if "suggested" not in w}
    mo.stop(not _todo, mo.callout(mo.md("Every genome has its SILVA suggestions already."), kind="info"))
    mo.stop(
        not (reference and reference.silva), mo.callout(mo.md("No SILVA pack to suggest taxa from."), kind="danger")
    )
    with progress(f"Suggesting taxa for {len(_todo)} genomes from SILVA…") as _say:
        _found = await steps.suggest_lineages(reference, _todo, browser_io.mapseq, _say)
    set_workspace(workspace_service.suggest(_found))
    await browser_io.save_workspace()
    _many = [g for g, c in _found.items() if len(c) > 1]
    _said = f"SILVA suggestions for {len(_found)} of {len(_todo)} genomes."
    if _many:
        _said += f" Pick one of the suggestions (the cells with a ▾) for: {', '.join(_many)}; then save the edits."
    mo.output.append(mo.callout(mo.md(_said), kind="success"))
    return


@app.cell(hide_code=True)
def _(
    get_fetched,
    mismatches,
    mo,
    primer_note,
    primer_pair,
    remove_silva,
    run_sramp,
    silva_status,
    store_silva,
):
    _f = get_fetched()
    mo.vstack(
        [
            mo.md("## 3. Re-interpret"),
            mo.hstack([primer_pair, mismatches], justify="start"),
            primer_note,
            mo.md(
                f"{silva_status} Each genome's kernel part reads from SILVA-SSU; storing the pack saves fetching it "
                "again. Parts are kept in this browser, so a genome's part is built once per primer pair."
            ),
            mo.hstack([store_silva, remove_silva], justify="start"),
            run_sramp,
            *([] if _f else [mo.md("_Fetch some analyses' files first (section 1)._")]),
        ]
    )
    return


@app.cell(hide_code=True)
async def _(browser_io, mo, progress, reference, remove_silva, silva_url, store_silva):
    mo.stop(not (store_silva.value or remove_silva.value))
    if store_silva.value:
        with progress("Downloading the SILVA pack…") as _say:
            await browser_io.store_pack(silva_url, reference.silva, _say)
        _said = "SILVA pack stored in this browser."
    else:
        await browser_io.remove_pack()
        _said = "SILVA pack removed from this browser."
    mo.md(_said)
    return


@app.cell(hide_code=True)
async def _(
    browser_io,
    chosen_genomes,
    get_fetched,
    mismatches,
    mo,
    primer_pair,
    progress,
    record,
    reference,
    run_sramp,
    set_results,
    sramp_service,
    steps,
):
    mo.stop(not run_sramp.value)
    _f = get_fetched()
    mo.stop(_f is None, mo.callout(mo.md("Fetch some analyses' files first (section 1)."), kind="warn"))
    mo.stop(not chosen_genomes, mo.callout(mo.md("Tick at least one genome (section 2)."), kind="warn"))
    mo.stop(
        not reference,
        mo.callout(mo.md("No prepared primer pairs could be read, so no kernel can be made."), kind="danger"),
    )
    mo.stop(not primer_pair.value, mo.callout(mo.md("Choose the primers."), kind="warn"))
    _p = primer_pair.value
    with progress(
        f"Making the kernel of {len(chosen_genomes)} genomes and re-interpreting {len(_f['samples'])} samples…"
    ) as _say:
        _kernel = await steps.make_kernel(
            reference, chosen_genomes, _p["fwd"], _p["rev"], int(mismatches.value), browser_io.mapseq, _say
        )
        await browser_io.save_workspace()  # the parts it built, for next time
        _kwargs = {
            "results": f"{_f['dir']}/mgnify-results",
            "kernel": _kernel["path"],
            "out": f"{_f['dir']}/sramp-results",
            "only": _f["samples"],
        }
        _say("Re-interpreting with sramp…")
        _answer = sramp_service.run(**_kwargs)
    _selected = [
        {"sample_id": r["sample"], "sample_accession": r["sample"], "run": r["run"], "analysis": r["analysis"]}
        for r in _f["rows"]
    ]
    record.update(
        run={"study": _f["study"], "selected": _selected},
        kernel=_kernel["record"],
        reference=reference.record,
        reinterpret={**_kwargs, **_answer, "selected": _selected},
    )
    set_results({"kernel": _kernel, "answer": _answer, "fetched": _f})
    _counts = ", ".join(f"{n} {s}" for s, n in _answer["status"].items())
    _lines = [
        f"{_answer['samples']} samples re-interpreted over {len(_kernel['genomes'])} genomes "
        f"under {_kernel['record']['pair']} ({_counts})."
    ] + [f"- {s} left out: {why}" for s, why in _answer["left_out"].items()]
    mo.callout(mo.md("\n".join(_lines)), kind="success")
    return


@app.cell(hide_code=True)
def _(get_results, get_workspace, mo, report, results_download):
    _r = get_results()
    mo.stop(_r is None)
    _out = f"{_r['fetched']['dir']}/sramp-results"
    _names = {g: w.get("name") or g for g, w in get_workspace()["genomes"].items()}
    _comp = report.composition(_out, _names)
    mo.vstack(
        [
            mo.md("## Results"),
            mo.ui.tabs(
                {
                    "Inferred": mo.ui.plotly(report.stacked(_comp)),
                    "Observed": mo.ui.plotly(
                        report.stacked(_comp, "observed_rel_abundance", "What the SILVA classifications alone say")
                    ),
                    "Presence": mo.ui.plotly(report.presence(_comp)),
                    "Fit": mo.ui.table(report.diagnostics(_out), selection=None),
                    "Table": mo.ui.table(_comp, selection=None, page_size=20),
                }
            ),
            results_download,
        ]
    )
    return


@app.cell(hide_code=True)
def _(Path, get_results, mo, outputs_service, record):
    # The results, the kernel and run-manifest.json + RO-Crate of how they were made, zipped when clicked.
    _r = get_results()

    def _zipped() -> bytes:
        _dir, _k = _r["fetched"]["dir"], _r["kernel"]
        _zip = outputs_service.bundle(
            f"/downloads/{_r['fetched']['study']}-sramp-results.zip",
            {"sramp-results": f"{_dir}/sramp-results", "kernel": _k["path"], "kernel.panel.fasta": _k["panel"]},
            [f"{_dir}/mgnify-results"],
            dict(record),
            f"{_r['fetched']['study']}: sramp re-interpretation over the {_k['record']['pair']} panel kernel",
            _k["path"],
        )
        return Path(_zip["path"]).read_bytes()

    results_download = mo.download(
        _zipped,
        filename=f"{_r['fetched']['study'] if _r else 'sramp'}-sramp-results.zip",
        mimetype="application/zip",
        disabled=_r is None,
        label="Download the results",
    )
    return (results_download,)


@app.cell(hide_code=True)
def _(runtime, mo):
    mo.md(f"""
    ---
    <small>
    The MGnify API answers pages on sites its CORS policy names; elsewhere listing a study or
    signing in fails with a network error. A Webin password goes only to MGnify, which answers
    with a token kept in this tab's memory until you sign out or close it; neither is stored. Reference data: SILVA SSU 138.1 (CC BY 4.0, Quast et al. 2013), primers
    from PIMENTO. {runtime}.
    </small>
    """)
    return


# ------------------------------------------------------------------------- definitions
# The cells below define what the cells above show; they show nothing themselves.


@app.cell(hide_code=True)
def _():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
async def _(mo):
    # Pyodide's packages, the wheels the notebook's code needs, and that code (public/py.zip: py/ and
    # sramp's scripts, as scripts/build.py bundles them). marimo installs only what cells import.
    import io
    import logging
    import sys
    import zipfile
    from pathlib import Path

    import js
    import micropip
    import pyodide_js
    from pyodide.http import pyfetch

    with mo.status.spinner("Loading Python and the notebook's code (a minute on a first visit)…"):
        _base = str(js.location.origin) + str(js.location.pathname).rsplit("/assets/", 1)[0] + "/"
        await pyodide_js.loadPackage(["numpy", "pandas", "scipy", "pyyaml"])
        await micropip.install(
            [
                _base + "public/vendor/edlib/edlib-1.3.9.post1-cp314-cp314-pyemscripten_2026_0_wasm32.whl",
                "plotly==6.7.0",
                "anywidget==0.11.0",
            ]
        )
        _zip = await (await pyfetch(_base + "public/py.zip", cache="no-store")).bytes()
        zipfile.ZipFile(io.BytesIO(_zip)).extractall("/sramp-py")
        sys.path[:0] = ["/sramp-py", "/sramp-py/sramp"]
        import browser_io

        await browser_io.mount_workspace()
    import mgnify
    import outputs_service
    import pandas as pd
    import prep_service
    import report
    import sramp_service
    import steps
    import workspace_service

    ROOT = Path("/")
    runtime = f"Pyodide {pyodide_js.version}, numpy {sys.modules['numpy'].__version__}"
    return (
        Path,
        ROOT,
        browser_io,
        logging,
        mgnify,
        outputs_service,
        pd,
        prep_service,
        report,
        runtime,
        sramp_service,
        steps,
        workspace_service,
    )


@app.cell(hide_code=True)
def _(browser_io, logging, mo):
    from contextlib import contextmanager

    @contextmanager
    def progress(title: str):
        """A step's spinner, its line the latest ``[i/n unit]`` count and log line; when the step
        ends, its whole log stays under it. A failure stops the cell, showing why and the log's last lines."""
        import re as _re
        import time as _time

        lines, count = [], [""]

        def note(source: str, message: str) -> None:
            message = browser_io.unsigned(message)
            lines.append(f"{_time.strftime('%H:%M:%S')} [{source}] {message}")
            if found := _re.search(r"\[\d+/\d+ [^\]]+\]", message):
                count[0] = found[0]
            spinner.update(subtitle=f"{count[0]} {message}".strip())

        class _ToLog(logging.Handler):
            def emit(self, record):
                note(record.name, record.getMessage())

        failed = None
        with mo.status.spinner(title) as spinner:
            handler = _ToLog(logging.INFO)
            logging.getLogger().addHandler(handler)
            logging.getLogger().setLevel(min(logging.getLogger().level or logging.INFO, logging.INFO))
            try:
                yield lambda message: note("step", message)
            except (Exception, SystemExit) as e:
                failed = e
            finally:
                logging.getLogger().removeHandler(handler)
        if failed:
            # An app hides an exception's text, so the step says what went wrong itself, then stops.
            tail = "\n".join(lines[-8:])
            mo.stop(
                True,
                mo.callout(
                    mo.vstack(
                        [mo.md(f"**{title.rstrip('…')} failed**: {browser_io.message(failed)}"), mo.plain_text(tail)]
                    ),
                    kind="danger",
                ),
            )
        mo.output.append(
            mo.accordion({f"{title.rstrip('…')}: log ({len(lines)} lines)": mo.plain_text("\n".join(lines))})
        )

    # What the steps did, for the download's run manifest and RO-Crate.
    record = {}
    # Uploads already added, so a cell re-run does not add them again.
    added = set()
    return added, progress, record


@app.cell(hide_code=True)
def _(mo):
    study = mo.ui.text(placeholder="MGYS… or PRJEB…", label="MGnify study")
    list_analyses = mo.ui.run_button(label="List its amplicon analyses")
    fetch_files = mo.ui.run_button(label="Fetch the ticked analyses' files")
    upload = mo.ui.file(
        filetypes=[".fasta", ".fa", ".fna", ".gz"], multiple=True, label="Add genomes (FASTA, gzipped or not)"
    )
    assembly = mo.ui.checkbox(value=True, label="Find the 16S genes (a genome assembly)")
    import_zip = mo.ui.file(filetypes=[".zip"], label="Import genomes (replaces these)")
    run_sramp = mo.ui.run_button(label="Make the kernel and re-interpret", kind="success")
    # What the steps fetched or made, apart from the buttons: a button's cell re-runs with the
    # button unpressed, which must not drop it.
    get_analyses, set_analyses = mo.state(None)
    get_fetched, set_fetched = mo.state(None)
    get_results, set_results = mo.state(None)
    get_suggested, set_suggested = mo.state({})
    return (
        assembly,
        fetch_files,
        get_analyses,
        get_fetched,
        get_results,
        get_suggested,
        import_zip,
        list_analyses,
        run_sramp,
        set_analyses,
        set_fetched,
        set_results,
        set_suggested,
        study,
        upload,
    )


@app.cell(hide_code=True)
def _(mo):
    # The Webin account's MGnify token and studies, in this tab's memory until signed out.
    get_webin, set_webin = mo.state(None)
    get_form, new_form = mo.state(0)
    sign_out = mo.ui.button(label="Sign out", on_click=lambda _: set_webin(None))
    return get_form, get_webin, new_form, set_webin, sign_out


@app.cell(hide_code=True)
def _(get_form, mo):
    get_form()  # a fresh form after each sign-in: the password is not kept in its value
    sign_in = (
        mo.md("{username} {password}")
        .batch(
            username=mo.ui.text(placeholder="Webin-NNNNN"),
            password=mo.ui.text(kind="password", placeholder="Password"),
        )
        .form(submit_button_label="Sign in", bordered=False, clear_on_submit=True)
    )
    return (sign_in,)


@app.cell(hide_code=True)
async def _(browser_io, mgnify, mo, new_form, set_webin, sign_in):
    # The outcome goes to state, not this cell's output: the fresh form re-runs this cell.
    if sign_in.value and sign_in.value["username"].strip():
        _user, _password = sign_in.value["username"].strip(), sign_in.value["password"]
        try:
            with mo.status.spinner(f"Signing in as {_user}…"):
                _token = await mgnify.sign_in(browser_io.fetch, _user, _password)
                _studies = await mgnify.my_studies(browser_io.fetch, _token)
            set_webin({"username": _user, "token": _token, "studies": _studies})
        except Exception as _e:
            set_webin({"error": browser_io.message(_e)})
        finally:
            new_form(lambda n: n + 1)
    return


@app.cell(hide_code=True)
def _(get_analyses, mgnify, mo, pd):
    _rows = (get_analyses() or {}).get("rows", [])
    analyses_table = mo.ui.table(
        pd.DataFrame(_rows),
        selection="multi",
        initial_selection=mgnify.preferred(_rows),
        page_size=10,
        label="Amplicon analyses (one per sample ticked: the newest pipeline)",
    )
    return (analyses_table,)


@app.cell(hide_code=True)
def _(get_fetched, prep_service, set_results, set_suggested):
    # New analyses fetched: the primers AAP identified in them, and no results yet.
    _f = get_fetched()
    set_results(None)
    try:
        set_suggested(prep_service.primer_suggestion(f"{_f['dir']}/mgnify-results") if _f else {})
    except Exception:
        set_suggested({})
    return


@app.cell(hide_code=True)
def _(mo, workspace_service):
    # The genome workspace (/workspace, in this browser's IndexedDB).
    get_workspace, set_workspace = mo.state(workspace_service.state())
    return get_workspace, set_workspace


@app.cell(hide_code=True)
async def _(Path, browser_io, import_zip, mo, progress, set_workspace, workspace_service):
    mo.stop(not import_zip.value)
    _path = Path("/uploads") / import_zip.value[0].name
    _path.parent.mkdir(parents=True, exist_ok=True)
    _path.write_bytes(import_zip.value[0].contents)
    with progress(f"Importing {_path.name}…"):
        set_workspace(workspace_service.import_(str(_path)))
    await browser_io.save_workspace()
    return


@app.cell(hide_code=True)
def _(Path, browser_io, get_workspace, mo, workspace_service):
    import datetime as _dt

    _genomes = get_workspace()["genomes"]
    genomes_table = mo.ui.table(
        [
            {
                "genome": g,
                "name": w.get("name", ""),
                "taxon": w.get("taxon", ""),
                "lineage": w.get("taxonomy", ""),
                "copies": w["copies"],
                "from": w.get("from", ""),
                "sha256": w["sha256"][:12],
            }
            for g, w in _genomes.items()
        ],
        selection="multi",
        initial_selection=list(range(len(_genomes))),
        page_size=10,
        label="Genomes",
    )
    # SILVA's suggestions (suggest_taxa) as each genome's taxon and lineage dropdowns: the most
    # specific only, and none for a single choice.
    _suggested = {
        g: [c["lineage"] for c in workspace_service.most_specific(w.get("suggested", []))] for g, w in _genomes.items()
    }
    _choices = lambda values: values if len(values) > 1 else []  # noqa: E731
    genome_editor = mo.ui.anywidget(
        browser_io.Sheet(
            columns=["genome", "name", "taxon", "lineage"],
            rows=[
                {
                    "genome": g,
                    "name": w.get("name", ""),
                    "taxon": w.get("taxon", ""),
                    "lineage": w.get("taxonomy", ""),
                    "_options": {
                        "taxon": _choices(
                            list(dict.fromkeys(filter(None, map(workspace_service.taxon_of, _suggested[g]))))
                        ),
                        "lineage": _choices(_suggested[g]),
                    },
                }
                for g, w in _genomes.items()
            ],
        )
    )
    save_edits = mo.ui.run_button(label="Save edits")
    remove_genomes = mo.ui.run_button(label="Remove the ticked genomes")
    export_genomes = mo.download(
        lambda: Path(workspace_service.export("/downloads/sramp-genomes.zip")["path"]).read_bytes(),
        filename=f"sramp-genomes-{_dt.date.today().isoformat()}.zip",
        mimetype="application/zip",
        label="Export genomes",
    )
    return export_genomes, genome_editor, genomes_table, remove_genomes, save_edits


@app.cell(hide_code=True)
def _(mo):
    # Not in the editor's cell, which is drawn again when the workspace changes: a new button there
    # would clear what its step showed.
    suggest_taxa = mo.ui.run_button(
        label="Suggest taxa from SILVA",
        tooltip="Map the 16S copies of genomes not yet looked up against SILVA-SSU: one clear match fills their "
        "empty taxon and lineage, several become the cells' choices.",
    )
    return (suggest_taxa,)


@app.cell(hide_code=True)
def _(genomes_table, get_workspace):
    # The genomes sramp uses: id -> workspace record.
    chosen_genomes = {r["genome"]: get_workspace()["genomes"][r["genome"]] for r in genomes_table.value}
    return (chosen_genomes,)


@app.cell(hide_code=True)
async def _(browser_io, genome_editor, get_workspace, mo, progress, save_edits, set_workspace, workspace_service):
    mo.stop(not save_edits.value)
    _state = get_workspace()
    with progress("Saving the genomes' edits…"):
        for (_g, _w), _row in zip(list(_state["genomes"].items()), genome_editor.value["rows"], strict=True):
            for _field, _col in (("name", "name"), ("taxon", "taxon"), ("taxonomy", "lineage")):
                if (_row[_col] or "") != (_w.get(_field) or ""):
                    _state = workspace_service.edit_genome(_g, _field, _row[_col] or "")
            if _row["genome"] != _g:
                _state = workspace_service.rename_genome(_g, _row["genome"])
    set_workspace(_state)
    await browser_io.save_workspace()
    return


@app.cell(hide_code=True)
async def _(browser_io, chosen_genomes, mo, remove_genomes, set_workspace, workspace_service):
    mo.stop(not remove_genomes.value or not chosen_genomes)
    set_workspace(workspace_service.remove(list(chosen_genomes)))
    await browser_io.save_workspace()
    return


@app.cell(hide_code=True)
async def _(ROOT, browser_io, steps):
    import json as _json

    # The prepared primer pairs and the SILVA pack (public/reference/, notebook.toml's data).
    pairs_url, silva_url = browser_io.url("public/reference/pairs/"), browser_io.url("public/reference/silva/")
    try:
        reference = await steps.load_reference(browser_io.fetch, pairs_url, silva_url, ROOT)
        primer_list = steps.primer_pairs(reference, _json.loads(await browser_io.fetch("public/primers.json"))["pairs"])
    except (OSError, ValueError) as _e:
        reference, primer_list = None, []
        print(f"No primer pairs prepared at {pairs_url}: {_e}")
    return primer_list, reference, silva_url


@app.cell(hide_code=True)
def _(mo, primer_list):
    def primer_controls(suggested: dict):
        """The primer dropdown, set to the pair AAP identified when one is listed."""
        pairs = {
            f"{p['id']}{' (' + p['region'] + ')' if p.get('region') else ''}{'' if p['prepared'] else ', not prepared'}": p
            for p in primer_list
        }
        fwd, rev = (suggested.get("fwd") or {}).get("seq"), (suggested.get("rev") or {}).get("seq")
        match = next((k for k, p in pairs.items() if (p["fwd"], p["rev"]) == (fwd, rev)), None)
        default = match or next((k for k, p in pairs.items() if p["prepared"]), next(iter(pairs), None))
        note = ""
        if fwd and rev:
            note = f"AAP identified {suggested['fwd']['name']} / {suggested['rev']['name']} in these samples" + (
                "." if match else ": no listed pair."
            )
        return mo.ui.dropdown(pairs, value=default, label="Primers"), mo.md(note)

    mismatches = mo.ui.number(start=0, stop=6, value=3, label="Mismatches")
    return mismatches, primer_controls


@app.cell(hide_code=True)
def _(get_suggested, primer_controls):
    primer_pair, primer_note = primer_controls(get_suggested())
    return primer_note, primer_pair


@app.cell(hide_code=True)
async def _(browser_io, mo, reference, silva_url):
    _stored = await browser_io.stored_pack(silva_url)
    _silva = reference.silva if reference else None
    _mb = round(sum(f["size"] for f in _silva["files"].values()) / 1e6) if _silva else 0
    silva_status = (
        f"SILVA pack stored in this browser ({_mb} MB)."
        if _stored
        else f"SILVA pack not stored ({_mb} MB)."
        if _silva
        else "No SILVA pack found: kernels cannot be made."
    )
    store_silva = mo.ui.run_button(label=f"Store the SILVA pack ({_mb} MB)", disabled=bool(_stored or not _silva))
    remove_silva = mo.ui.run_button(label="Remove the stored SILVA pack", disabled=not _stored)
    return remove_silva, silva_status, store_silva


if __name__ == "__main__":
    app.run()
