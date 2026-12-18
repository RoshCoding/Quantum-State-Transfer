"""Time the dense and sparse evolve backends to choose ``SPARSE_CUTOFF``.

Run: ``uv run python scripts/bench_backends.py`` (about 1 to 2 minutes). For each graph
and size it prints the best of three runs for 51 and 1201 evenly spaced times up to
t = 50 (J = 1). Pass ``--quick`` for a small smoke run.
"""

from __future__ import annotations

import argparse
import platform
import time

import numpy as np
import scipy

from qst_transfer.evolve import evolve, site_state
from qst_transfer.graphs import grid_graph, path_graph


def best_of(H, psi0: np.ndarray, times: np.ndarray, backend: str, repeats: int = 3) -> float:
    """Return the fastest of ``repeats`` wall-clock timings of one ``evolve`` call."""
    best = np.inf
    for _ in range(repeats):
        t0 = time.perf_counter()
        evolve(H, psi0, times, backend=backend)
        best = min(best, time.perf_counter() - t0)
    return best


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="small sizes only")
    args = parser.parse_args()
    sizes = [100, 200] if args.quick else [200, 500, 1000, 2000, 4000]
    print(f"numpy {np.__version__}, scipy {scipy.__version__}, {platform.processor()}")
    print("graph    N   times   dense(s)  sparse(s)  sparse/dense")
    for kind in ("path", "grid"):
        for n in sizes:
            if kind == "path":
                H = path_graph(n, sparse=True)
            else:
                side = round(np.sqrt(n))
                H = grid_graph(side, side, sparse=True)
            N = H.shape[0]
            psi0 = site_state(N)
            for nt in (51, 1201):
                times = np.linspace(0.0, 50.0, nt)
                td = best_of(H, psi0, times, "dense")
                ts = best_of(H, psi0, times, "sparse")
                print(f"{kind:5s} {N:5d} {nt:6d} {td:10.3f} {ts:10.3f} {ts / td:12.2f}", flush=True)


if __name__ == "__main__":
    main()
