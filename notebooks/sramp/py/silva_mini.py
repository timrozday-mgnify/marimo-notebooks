"""MAPseq's mini databases of SILVA-SSU: the prefilter and the database writer.

A mini database is the first 50 members (MAPseq's ``otulim``) of each cluster a home
query ranks in its top K = 500 by shared 10-mers with the representative. M5
(``scripts/mapseq_mini.py``) found it alone moves some ties and near-ties: MAPseq ignores
the k-mer lists in more than 1,000 clusters and half of the database's, a set that depends
on the database. M11 gives MAPseq full SILVA-SSU's set (``-dropkmers``,
``mapseq-wasm/patches/mapseq-dropkmers.patch``), and the mini database then gives full
SILVA's hits. This module is that selection and writer, run by the M5 script natively and
by ``genome_service`` in the browser.

The browser holds every representative anyway, so it ranks clusters by scanning them
(:func:`rank_clusters`) rather than through M5's 148M-posting inverted index: the same
scores, so the same ranks, with nothing but the representatives hosted.

numpy and the stdlib only.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path

import numpy as np

K = 10
MEMBERS = 50  # MAPseq's otulim: it reaches only a cluster's first 50 members.
# A 10-mer in more representatives than both of these is no evidence to the ranking
# (219 on SILVA-SSU). MAPseq's own rule, over its k-mer lists, drops a different 56: those
# reach MAPseq as -dropkmers (the SILVA pack's dropkmers.txt).
COMMON_CLUSTERS, COMMON_FRACTION = 1000, 0.5
_LUT = np.full(256, -1, np.int64)
for _ch, _v in zip(b"ACGTUacgtu", [0, 1, 2, 3, 3, 0, 1, 2, 3, 3], strict=True):
    _LUT[_ch] = _v
_COMP = bytes.maketrans(b"ACGTUacgtu", b"TGCAAtgcaa")


# ---------------------------------------------------------------------------
# Files
# ---------------------------------------------------------------------------


def read_clusters(path: Path) -> list[list[int]]:
    """``.mscluster``: one line per cluster, ``<id> <member> ...``, members as FASTA record indices."""
    with open(path) as fh:
        return [[int(x) for x in line.split()[1:]] for line in fh]


def records(fasta: Path, wanted: set[int] | None = None) -> Iterator[tuple[int, list[bytes]]]:
    """``(record index, its lines as written)`` for every record, or only the ``wanted`` ones."""
    index, lines = -1, None
    with open(fasta, "rb") as fh:
        for line in fh:
            if line[:1] == b">":
                if lines is not None:
                    yield index, lines
                index += 1
                lines = [line] if wanted is None or index in wanted else None
            elif lines is not None:
                lines.append(line)
    if lines is not None:
        yield index, lines


def sequence(lines: list[bytes]) -> bytes:
    return b"".join(line.strip() for line in lines[1:])


def accession(lines: list[bytes]) -> str:
    return lines[0][1:].split()[0].decode()


def read_queries(path: Path) -> dict[str, bytes]:
    return {accession(lines): sequence(lines) for _, lines in records(path)}


def read_tax(path: Path) -> tuple[list[str], dict[str, str]]:
    head, rows = [], {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                head.append(line)
            else:
                rows[line.split("\t", 1)[0]] = line
    return head, rows


def write_db(out: Path, clusters: list[list[int]], recs: dict[int, list[bytes]], tax: tuple[list[str], dict[str, str]]):
    """``db.fasta`` (records in original order), ``db.fasta.mscluster`` renumbered, ``db.tax``."""
    out.mkdir(parents=True, exist_ok=True)
    seqs = sorted({m for c in clusters for m in c})
    new = {m: j for j, m in enumerate(seqs)}
    with open(out / "db.fasta", "wb") as fh:
        for m in seqs:
            fh.writelines(recs[m])
    with open(out / "db.fasta.mscluster", "w") as fh:
        for j, c in enumerate(clusters):
            fh.write(f"{j} " + " ".join(str(new[m]) for m in c) + "\n")
    head, rows = tax
    with open(out / "db.tax", "w") as fh:
        fh.writelines(head)
        fh.writelines(rows[a] for a in (accession(recs[m]) for m in seqs) if a in rows)
    return len(clusters), len(seqs)


# ---------------------------------------------------------------------------
# The prefilter
# ---------------------------------------------------------------------------


def kmer_codes(seq: bytes) -> tuple[np.ndarray, np.ndarray]:
    """Each position's 10-mer as an integer, and whether it holds a base other than ACGTU."""
    s = _LUT[np.frombuffer(seq, np.uint8)]
    n = len(s) - K + 1
    if n <= 0:
        return np.zeros(0, np.int64), np.zeros(0, bool)
    codes, bad = np.zeros(n, np.int64), np.zeros(n, bool)
    for i in range(K):
        codes = (codes << 2) | np.maximum(s[i : i + n], 0)
        bad |= s[i : i + n] < 0
    return codes, bad


def sampled_kmers(seq: bytes) -> list[np.ndarray]:
    """Each strand's 10-mers at every ``len/150 + 1``-th position, as MAPseq samples a query."""
    step = len(seq) // 150 + 1
    out = []
    for s in (seq, seq.translate(_COMP)[::-1]):
        codes, bad = kmer_codes(s)
        out.append(codes[~bad & (np.arange(len(codes)) % step == 0)])
    return out


def selected(ranks: list[np.ndarray], top: int, n: int) -> list[int]:
    """The clusters any query ranks in its ``top``, either strand."""
    return sorted({int(x) % n for r in ranks for x in r[:top]})


# Bases scanned at once; bounds the scan's arrays to a few tens of MB.
_CHUNK = 1 << 22


def _rep_kmers(reps: list[bytes], wanted: np.ndarray) -> Iterator[np.ndarray]:
    """``cluster * 4**K + 10-mer`` for each distinct ``wanted`` 10-mer of each representative.

    Representatives are scanned a chunk at a time, whole, with an ``N`` between them so
    no 10-mer spans two.
    """
    first = 0
    while first < len(reps):
        last, size = first, 0
        while last < len(reps) and (size == 0 or size + len(reps[last]) < _CHUNK):
            size += len(reps[last]) + 1
            last += 1
        starts = np.cumsum([0] + [len(r) + 1 for r in reps[first : last - 1]])
        codes, bad = kmer_codes(b"N".join(reps[first:last]))
        at = np.flatnonzero(~bad & wanted[codes])
        # int64: numpy's intp, which searchsorted answers in, is 32-bit in wasm32.
        cluster = (first + np.searchsorted(starts, at, side="right") - 1).astype(np.int64)
        yield np.unique(cluster * (1 << 2 * K) + codes[at])
        first = last


def common_kmers(reps: list[bytes]) -> np.ndarray:
    """The 10-mers in more than ``COMMON_CLUSTERS`` and ``COMMON_FRACTION`` of the representatives."""
    counts = np.zeros(1 << 2 * K, np.int64)
    for pairs in _rep_kmers(reps, np.ones(1 << 2 * K, bool)):
        counts += np.bincount(pairs % (1 << 2 * K), minlength=1 << 2 * K)
    return np.flatnonzero((counts > COMMON_CLUSTERS) & (counts > COMMON_FRACTION * len(reps))).astype(np.uint32)


def rank_clusters(queries: list[bytes], reps: list[bytes], common: np.ndarray) -> list[np.ndarray]:
    """Each query's (strand, cluster) pairs best first, as ``strand * n + cluster``.

    The score is M5's (``mapseq_mini.ranked_clusters``): one point per sampled query
    10-mer, outside ``common``, that the cluster's representative holds. Cluster ``j`` is
    ``reps[j]``.
    """
    n = len(reps)
    # Per query and strand, how often each 10-mer was sampled.
    weights = np.zeros((2 * len(queries), 1 << 2 * K), np.int64)
    for q, seq in enumerate(queries):
        for strand, codes in enumerate(sampled_kmers(seq)):
            weights[2 * q + strand] = np.bincount(codes, minlength=1 << 2 * K)
    weights[:, common] = 0
    scores = np.zeros((len(weights), n), np.int64)
    for pairs in _rep_kmers(reps, np.asarray(weights.any(axis=0))):
        cluster, code = np.divmod(pairs, 1 << 2 * K)
        for row, w in enumerate(weights):
            np.add.at(scores[row], cluster, w[code])
    return [np.argsort(-np.concatenate([scores[2 * q], scores[2 * q + 1]]), kind="stable") for q in range(len(queries))]
