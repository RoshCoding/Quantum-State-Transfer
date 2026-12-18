"""Seeded device ensembles: apply a disorder model n times and evaluate a metric on each.

Trial k always uses child k of ``SeedSequence(seed).spawn(n)``, so a device is the same
whatever the number of workers and whichever other trials run. Worker processes use one
BLAS thread each (several threads per worker oversubscribe the cores: 2 workers with 8
threads each ran 28x slower in our benchmark), so results are bit-identical for any
``workers >= 2``. ``workers=1`` runs in the calling process with its BLAS threads as
configured; a multithreaded BLAS can change the last bit there (2.2e-16 seen at N = 200,
none at N = 64), and with ``OPENBLAS_NUM_THREADS=1`` (or the equivalent for your BLAS) it
is bit-identical too. Scripts that use ``workers > 1`` need an
``if __name__ == "__main__":`` guard, because workers are started with ``spawn``.
"""

from __future__ import annotations

import dataclasses
import hashlib
import multiprocessing
import os
import pickle
from collections.abc import Iterator, Sequence
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from itertools import repeat
from math import ceil
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from numpy.random import SeedSequence

from ._types import DisorderModel, MatrixLike, Metric
from .metrics import TransferPeak

__all__ = ["TransferPeak", "cached_ensemble", "run_ensemble"]

_BLAS_THREAD_VARS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
)


def _base_seed(seed: int | SeedSequence) -> SeedSequence:
    """A fresh SeedSequence for ``seed`` (a copy, so a passed SeedSequence is not changed)."""
    if isinstance(seed, SeedSequence):
        return SeedSequence(seed.entropy, spawn_key=seed.spawn_key, pool_size=seed.pool_size)
    if isinstance(seed, (int, np.integer)) and not isinstance(seed, bool):
        return SeedSequence(int(seed))
    raise TypeError(f"seed must be an int or a SeedSequence, got {seed!r}")


def _children(seed: int | SeedSequence, n: int) -> list[SeedSequence]:
    """Spawn n child seeds from a copy of ``seed``."""
    return _base_seed(seed).spawn(n)


def _trial(H0: MatrixLike, disorder: DisorderModel, metric: Metric, child: SeedSequence) -> float:
    """One device: draw it from ``child`` and evaluate the metric."""
    return float(metric(disorder(H0, np.random.default_rng(child))))


def _run_chunk(
    H0: MatrixLike, disorder: DisorderModel, metric: Metric, children: Sequence[SeedSequence]
) -> list[float]:
    """Worker entry point (module level, so it pickles): evaluate consecutive trials."""
    return [_trial(H0, disorder, metric, child) for child in children]


@contextmanager
def _single_thread_blas() -> Iterator[None]:
    """Start worker processes with one BLAS thread each, unless the user chose a number.

    Workers already run in parallel; a full BLAS thread pool in each would oversubscribe
    the cores. Spawned workers read these variables when they start.
    """
    added = [var for var in _BLAS_THREAD_VARS if var not in os.environ]
    for var in added:
        os.environ[var] = "1"
    try:
        yield
    finally:
        for var in added:
            os.environ.pop(var, None)


def run_ensemble(
    H0: MatrixLike,
    disorder: DisorderModel,
    metric: Metric,
    n: int,
    seed: int | SeedSequence,
    workers: int = 1,
) -> np.ndarray:
    """Return ``metric(disorder(H0, rng_k))`` for trials k = 0..n-1 as a float array.

    ``rng_k`` is seeded from child k of ``SeedSequence(seed).spawn(n)``. With ``workers > 1``
    the trials run in that many processes (start method ``spawn``); ``disorder`` and
    ``metric`` must then be picklable (module-level classes such as the frozen dataclasses
    of this package; no lambdas). Values are bit-identical for any ``workers >= 2``, and
    for ``workers=1`` when the calling process uses one BLAS thread (see the module notes).
    """
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 0:
        raise ValueError(f"n must be an integer >= 0, got {n!r}")
    if isinstance(workers, bool) or not isinstance(workers, (int, np.integer)) or workers < 1:
        raise ValueError(f"workers must be an integer >= 1, got {workers!r}")
    children = _children(seed, int(n))
    if workers == 1 or n <= 1:
        return np.array(_run_chunk(H0, disorder, metric, children), dtype=float)
    try:
        pickle.dumps((disorder, metric))
    except Exception as exc:
        raise TypeError(
            "workers > 1 needs a picklable disorder model and metric: use module-level "
            "classes (such as Coupling and TransferPeak), not lambdas or local functions"
        ) from exc
    size = ceil(n / (4 * workers))
    chunks = [children[i : i + size] for i in range(0, n, size)]
    context = multiprocessing.get_context("spawn")
    with (
        _single_thread_blas(),
        ProcessPoolExecutor(max_workers=int(workers), mp_context=context) as pool,
    ):
        parts = list(pool.map(_run_chunk, repeat(H0), repeat(disorder), repeat(metric), chunks))
    return np.array([v for part in parts for v in part], dtype=float)


def _feed(h: hashlib._Hash, tag: bytes, payload: bytes = b"") -> None:
    """Add a tagged, length-prefixed field to the hash, so fields cannot run together."""
    h.update(tag + len(payload).to_bytes(8, "little") + payload)


def _encode(h: hashlib._Hash, obj: object) -> None:
    """Hash ``obj`` canonically: dataclasses field by field, floats exactly, no ``repr``."""
    if obj is None:
        _feed(h, b"N")
    elif isinstance(obj, (bool, np.bool_)):
        _feed(h, b"B", b"1" if obj else b"0")
    elif isinstance(obj, (int, np.integer)):
        _feed(h, b"I", str(int(obj)).encode())
    elif isinstance(obj, (float, np.floating)):
        _feed(h, b"F", float(obj).hex().encode())
    elif isinstance(obj, (complex, np.complexfloating)):
        c = complex(obj)
        _feed(h, b"C", f"{c.real.hex()},{c.imag.hex()}".encode())
    elif isinstance(obj, str):
        _feed(h, b"S", obj.encode())
    elif isinstance(obj, (tuple, list)):
        _feed(h, b"T", str(len(obj)).encode())
        for item in obj:
            _encode(h, item)
    elif isinstance(obj, SeedSequence):
        _feed(h, b"Q")
        _encode(h, (obj.entropy, tuple(obj.spawn_key), obj.pool_size))
    elif dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        cls = type(obj)
        _feed(h, b"D", f"{cls.__module__}.{cls.__qualname__}".encode())
        for field in dataclasses.fields(obj):
            _feed(h, b"K", field.name.encode())
            _encode(h, getattr(obj, field.name))
    elif sp.issparse(obj):
        csr = sp.csr_array(obj, copy=True)
        csr.sum_duplicates()
        csr.sort_indices()
        _feed(h, b"M", f"csr{csr.shape}{csr.dtype.str}".encode())
        _feed(h, b"d", np.ascontiguousarray(csr.data).tobytes())
        _feed(h, b"i", csr.indices.astype(np.int64).tobytes())
        _feed(h, b"p", csr.indptr.astype(np.int64).tobytes())
    elif isinstance(obj, np.ndarray):
        a = np.ascontiguousarray(obj)
        _feed(h, b"A", f"{a.shape}{a.dtype.str}".encode())
        _feed(h, b"a", a.tobytes())
    else:
        raise TypeError(
            f"cannot build a cache key from {type(obj).__name__}: disorder models and "
            "metrics must be dataclasses of numbers, strings and tuples"
        )


def _cache_key(
    H0: MatrixLike, disorder: DisorderModel, metric: Metric, n: int, seed: int | SeedSequence
) -> str:
    """16 hex characters of a SHA-256 over the package version and every input."""
    from . import __version__

    h = hashlib.sha256()
    _feed(h, b"qst-ensemble/1", __version__.encode())
    H = H0 if sp.issparse(H0) else np.asarray(H0)
    for part in (H, disorder, metric, int(n), _base_seed(seed)):
        _encode(h, part)
    return h.hexdigest()[:16]


def cached_ensemble(
    cache_dir: str | os.PathLike[str],
    H0: MatrixLike,
    disorder: DisorderModel,
    metric: Metric,
    n: int,
    seed: int | SeedSequence,
    workers: int = 1,
) -> np.ndarray:
    """:func:`run_ensemble`, stored in ``cache_dir/<key>.npy`` and read back on a rerun.

    The key hashes H0, the disorder model, the metric, n, the seed and the package version,
    but not the library code itself: delete the cache folder after changing an algorithm.
    """
    path = Path(cache_dir) / f"{_cache_key(H0, disorder, metric, n, seed)}.npy"
    if path.exists():
        return np.load(path, allow_pickle=False)
    values = run_ensemble(H0, disorder, metric, n, seed, workers)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.stem}.{os.getpid()}.tmp")
    with tmp.open("wb") as f:
        np.save(f, values, allow_pickle=False)
    os.replace(tmp, path)
    return values
