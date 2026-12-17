"""The SRAMP notebook's own code under CPython: MGnify's listing and files, the samples sramp can
take, the report's tables and figures, and the results' zip. (Kernels and sramp itself are
sramp's, run unchanged: tested in superresolution-amplicon.)"""

import asyncio
import gzip
import json
import zipfile
from pathlib import Path

import mgnify
import outputs_service
import pytest
import report
import sramp_service

API = mgnify.API
ROOT = "https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_results/ERP1/ERR1/V6/amplicon"


def _analysis(acc, sample, version="V6", kind="Amplicon"):
    return {
        "accession": acc,
        "experiment_type": kind,
        "pipeline_version": version,
        "run": {"accession": f"ERR{acc[-1]}", "sample_accession": sample},
        "sample": {"accession": sample, "ena_accessions": [sample]},
    }


ANALYSES = [
    _analysis("MGYA1", "SAMEA2", "V5"),
    _analysis("MGYA2", "SAMEA2"),
    _analysis("MGYA3", "SAMEA1"),
    _analysis("MGYA4", "SAMEA3", kind="Assembly"),
]
DETAIL = {
    "results_dir": ROOT,
    "downloads": [
        {
            "download_group": "taxonomies.closed_reference.SILVA-SSU",
            "url": f"{ROOT}/taxonomy-summary/SILVA-SSU/ERR2.mseq?sig=x",
            "file_size_bytes": 4,
        },
        {
            "download_group": "taxonomies.closed_reference.SILVA-SSU",
            "url": f"{ROOT}/taxonomy-summary/SILVA-SSU/ERR2.html",
        },
        {"download_group": "primer_identification", "url": f"{ROOT}/primer-identification/fwd_primers.fasta"},
        {"download_group": "primer_identification", "url": f"{ROOT}/primer-identification/rev_primers.fasta"},
        {"download_group": "asv.sequences", "url": "/slurm_workdir/asv.fasta"},
    ],
}
FILES = {
    "ERR2.mseq": b"mseq",
    "fwd_primers.fasta": b">515F\nGTGYCAGCMGCCGCGGTAA\n",
    "rev_primers.fasta": b">806R\nGGACTACNVGGGTWTCTAAT\n",
}


async def fake_fetch(url: str, start=None, end=None, **_) -> bytes:
    if url == f"{API}/studies/insdc/PRJEB1":
        return json.dumps({"accession": "MGYS1"}).encode()
    if url.startswith(f"{API}/studies/MGYS1/analyses/"):
        page = int(url.split("page=")[1].split("&")[0])
        return json.dumps({"count": len(ANALYSES), "items": ANALYSES[(page - 1) * 2 : page * 2]}).encode()
    if url.startswith(f"{API}/analyses/"):
        return json.dumps(DETAIL).encode()
    return FILES[url.split("?")[0].rsplit("/", 1)[-1]]


def test_a_study_lists_its_amplicon_analyses_by_either_accession():
    rows = asyncio.run(mgnify.study_analyses(fake_fetch, " PRJEB1 "))
    assert [r["analysis"] for r in rows] == ["MGYA3", "MGYA1", "MGYA2"]  # by sample; no assembly
    assert rows[0] == {"sample": "SAMEA1", "analysis": "MGYA3", "run": "ERR3", "pipeline": "V6"}
    assert [rows[i]["analysis"] for i in mgnify.preferred(rows)] == ["MGYA3", "MGYA2"]  # the newest pipeline


def test_the_files_sramp_reads_are_fetched_into_a_tree_by_sample(tmp_path):
    rows = [{"sample": "SAMEA2", "analysis": "MGYA2", "run": "ERR2", "pipeline": "V6"}]
    manifest = asyncio.run(mgnify.fetch_analyses(fake_fetch, str(tmp_path), rows))
    sample = tmp_path / "SAMEA2"
    assert gzip.decompress((sample / "taxonomy-summary/SILVA-SSU/ERR2.mseq.gz").read_bytes()) == b"mseq"
    assert (sample / "primer-identification/fwd_primers.fasta").exists()
    assert manifest["samples"][0]["files"] == [
        "taxonomy-summary/SILVA-SSU/ERR2.mseq",
        "primer-identification/fwd_primers.fasta",
        "primer-identification/rev_primers.fasta",
    ]
    assert json.loads((tmp_path / "manifest.json").read_text())["samples"][0]["analysis"] == "MGYA2"
    with pytest.raises(ValueError, match="one analysis per sample"):
        asyncio.run(mgnify.fetch_analyses(fake_fetch, str(tmp_path), rows * 2))


def test_a_webin_account_signs_in_and_its_token_goes_only_to_the_api(tmp_path):
    sent = []

    async def fetch(url, start=None, end=None, method="GET", headers=None, body=None):
        sent.append((url.split("?")[0], method, (headers or {}).get("Authorization"), body))
        if url == f"{API}/auth/sliding":
            if json.loads(body) != {"username": "Webin-1", "password": "pw"}:
                raise OSError(f"{url}: HTTP 401")
            return b'{"token": "jwt"}'
        if url.startswith(f"{API}/my-data/studies/"):
            return b'{"count": 1, "items": [{"accession": "MGYS9", "title": "Mine"}]}'
        return await fake_fetch(url)

    with pytest.raises(PermissionError, match="did not accept"):
        asyncio.run(mgnify.sign_in(fetch, "Webin-1", "wrong"))
    token = asyncio.run(mgnify.sign_in(fetch, "Webin-1", "pw"))
    assert asyncio.run(mgnify.my_studies(fetch, token)) == [{"accession": "MGYS9", "title": "Mine"}]
    rows = asyncio.run(mgnify.study_analyses(fetch, "MGYS1", token))
    asyncio.run(mgnify.fetch_analyses(fetch, str(tmp_path), rows[:1], token))
    assert sent[1][1:3] == ("POST", None)
    for url, _, auth, _ in sent[2:]:
        assert (auth == "Bearer jwt") == url.startswith(API), url  # pre-signed files: no token


def _sample(results: Path, name: str, fwd="GTGYCAGCMGCCGCGGTAA", rev="GGACTACNVGGGTWTCTAAT", mseq=True):
    (results / name / "primer-identification").mkdir(parents=True)
    if mseq:
        (results / name / "taxonomy-summary/SILVA-SSU").mkdir(parents=True)
        (results / name / "taxonomy-summary/SILVA-SSU" / f"{name}.mseq.gz").write_bytes(b"")
    for d, seq in (("fwd", fwd), ("rev", rev)):
        if seq:
            (results / name / "primer-identification" / f"{d}_primers.fasta").write_text(f">{d}\n{seq.lower()}\n")


def test_samples_without_an_mseq_or_primers_are_left_out_and_say_why(tmp_path):
    _sample(tmp_path, "a")
    _sample(tmp_path, "b", mseq=False)
    _sample(tmp_path, "c", rev=None)
    found = sramp_service.samples(str(tmp_path))
    assert found["a"]["problem"] is None and found["a"]["primers"] == ("GTGYCAGCMGCCGCGGTAA", "GGACTACNVGGGTWTCTAAT")
    assert "mseq" in found["b"]["problem"] and "primers" in found["c"]["problem"]


def _kernel(tmp_path: Path, fwd="GTGYCAGCMGCCGCGGTAA", rev="GGACTACNVGGGTWTCTAAT") -> str:
    kernel = tmp_path / "kernel"
    kernel.mkdir(exist_ok=True)
    (kernel / "provenance.json").write_text(
        json.dumps({"home_query_primers": True, "fwd_primer": fwd, "rev_primer": rev})
    )
    return str(kernel)


def test_a_run_mixing_primer_pairs_or_not_the_kernels_is_refused(tmp_path):
    results = tmp_path / "results"
    _sample(results, "a")
    _sample(results, "b", fwd="AAAA")
    with pytest.raises(SystemExit, match="different primer pairs"):
        sramp_service.run(str(results), _kernel(tmp_path), str(tmp_path / "out"))
    with pytest.raises(SystemExit, match="choose the pair the samples used"):
        sramp_service.run(str(results), _kernel(tmp_path), str(tmp_path / "out"), only=["b"])


def _composition(out: Path) -> None:
    for sample, (g1, bg) in {"s1": (0.7, 0.3), "s2": (0.2, 0.8)}.items():
        folder = out / "results" / "composition" / sample
        folder.mkdir(parents=True)
        (folder / f"{sample}.inferred_composition.csv").write_text(
            "sample,genome_id,observed_rel_abundance,inferred_mean,inferred_lo,inferred_hi,presence_prob,fit_status,resolution\n"
            f"{sample},g1,{g1},{g1},{g1 - 0.1},{g1 + 0.1},0.9,ok,identifiable\n"
            f"{sample},unexplained,{bg},{bg},,,1.0,ok,background\n"
        )
        (folder / f"{sample}.inference_diagnostics.csv").write_text(
            f"sample,status,n_reads,n_genomes,unexplained_fraction,extra\n{sample},ok,5000,1,{bg},x\n"
        )


def test_the_report_reads_every_samples_results(tmp_path):
    _composition(tmp_path)
    frame = report.composition(str(tmp_path), {"g1": "Genome one"})
    assert sorted(frame["label"].unique()) == ["Genome one", "Not explained by these genomes"]
    assert list(report.diagnostics(str(tmp_path)).columns) == [
        "sample",
        "status",
        "n_reads",
        "n_genomes",
        "unexplained_fraction",
    ]
    assert len(report.stacked(frame).data) == 2
    assert report.presence(frame).data[0].z.shape == (1, 2)
    assert report.composition(str(tmp_path / "none")).empty


def test_the_results_zip_carries_its_manifest_and_ro_crate(tmp_path):
    _composition(tmp_path / "sramp-results")
    record = {
        "run": {
            "study": "MGYS1",
            "selected": [{"sample_id": "s1", "sample_accession": "s1", "run": "ERR1", "analysis": "MGYA1"}],
        }
    }
    made = outputs_service.bundle(
        str(tmp_path / "out.zip"), {"sramp-results": str(tmp_path / "sramp-results")}, [], record, "t"
    )
    with zipfile.ZipFile(made["path"]) as z:
        crate = json.loads(z.read("ro-crate-metadata.json"))
        assert "run-manifest.json" in z.namelist()
        assert "sramp-results/results/composition/s1/s1.inferred_composition.csv" in z.namelist()
    ids = {e["@id"] for e in crate["@graph"]}
    assert {"#fetch", "#software/marimo-notebooks", "https://www.ebi.ac.uk/metagenomics/analyses/MGYA1"} <= ids
