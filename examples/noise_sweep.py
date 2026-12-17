"""Phase 1 coupling-disorder sweep on an N=64 perfect state transfer chain.

Environment overrides (for a quick run):
``QST_EXAMPLE_TRIALS`` (default 100) and ``QST_EXAMPLE_OUTDIR`` (default ``results``).
"""

from __future__ import annotations

import csv
import os
from pathlib import Path

import numpy as np

from qst_transfer import (
    add_coupling_noise,
    evolve,
    peak_transfer,
    perfect_chain,
    probabilities,
    site_state,
)


def main() -> None:
    n = 64
    trials = int(os.environ.get("QST_EXAMPLE_TRIALS", "100"))
    sigmas = np.geomspace(1e-3, 0.3, 12)
    times = np.linspace(0.0, 2.0 * np.pi, 1200)
    H0 = perfect_chain(n)
    psi0 = site_state(n)

    out_path = Path(os.environ.get("QST_EXAMPLE_OUTDIR", "results")) / "noise_sweep.csv"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    rows: list[tuple[float, float, float, float]] = []
    for sigma in sigmas:
        seeds = np.random.SeedSequence(7).spawn(trials)
        peaks = np.empty(trials, dtype=float)
        for k, child in enumerate(seeds):
            H = add_coupling_noise(H0, float(sigma), rng=child)
            P = probabilities(evolve(H, psi0, times))
            peaks[k], _ = peak_transfer(P, times)
        p5, med, p95 = np.percentile(peaks, [5, 50, 95])
        rows.append((float(sigma), float(med), float(p5), float(p95)))
        print(f"sigma={sigma:.4g} median={med:.4f} p5={p5:.4f} p95={p95:.4f}")

    with out_path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["sigma", "median", "p5", "p95"])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
