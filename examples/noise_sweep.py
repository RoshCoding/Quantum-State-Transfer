"""Coupling-disorder sweep on a state transfer chain, driven by a TOML config.

Run ``python examples/noise_sweep.py [config.toml]`` (default: ``noise_sweep.toml`` next
to this script). For each sigma it draws a seeded ensemble of devices, caches it, and
writes one CSV row: mean and median with bootstrap intervals, 5th percentile, yield with
its Wilson interval, RIM_1 and the adjusted RIM (all of the transfer probability, not a
qubit fidelity). A second run reads the cache and finishes at once. The figure needs
matplotlib (``pip install 'qst-transfer[plot]'``).

Environment overrides for quick runs: ``QST_EXAMPLE_TRIALS``, ``QST_EXAMPLE_WORKERS`` and
``QST_EXAMPLE_OUTDIR`` (then the CSV, figure and cache all go into that folder).
"""

from __future__ import annotations

import csv
import os
import sys
import tomllib
from pathlib import Path

import numpy as np

from qst_transfer import (
    Coupling,
    TransferPeak,
    cached_ensemble,
    perfect_chain,
    summary,
    uniform_chain,
)

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#191919", "#666666"


def load_config(path: Path) -> dict:
    """Read the TOML config and apply the environment overrides."""
    cfg = tomllib.loads(path.read_text())
    ens, out = cfg["ensemble"], cfg["output"]
    ens["trials"] = int(os.environ.get("QST_EXAMPLE_TRIALS", ens["trials"]))
    ens["workers"] = int(os.environ.get("QST_EXAMPLE_WORKERS", ens["workers"]))
    outdir = os.environ.get("QST_EXAMPLE_OUTDIR")
    if outdir:
        for key in ("cache", "csv", "figure"):
            out[key] = str(Path(outdir) / Path(out[key]).name)
    return cfg


def run(cfg: dict) -> list[dict]:
    """Run one cached ensemble per sigma and return the summary rows."""
    chain, dis, ens, met = cfg["chain"], cfg["disorder"], cfg["ensemble"], cfg["metric"]
    builders = {"perfect": perfect_chain, "uniform": uniform_chain}
    H0 = builders[chain["kind"]](chain["n"])
    metric = TransferPeak(met["t_max"], met["dt"])
    baseline = metric(H0)
    sw = cfg["sweep"]
    rows = []
    for sigma in np.geomspace(sw["start"], sw["stop"], sw["num"]):
        model = Coupling(float(sigma), dis["dist"], dis["relative"])
        values = cached_ensemble(
            cfg["output"]["cache"], H0, model, metric, ens["trials"], ens["seed"], ens["workers"]
        )
        s = summary(values, threshold=ens["threshold"], baseline=baseline)
        rows.append({"sigma": float(sigma), **s.row()})
        print(
            f"sigma={sigma:.4g}  median={s.median:.4f} [{s.median_ci[0]:.4f}, "
            f"{s.median_ci[1]:.4f}]  p5={s.p5:.4f}  yield={s.yield_fraction:.2f} "
            f"[{s.yield_ci[0]:.2f}, {s.yield_ci[1]:.2f}]  RIM1={s.rim1:.4g}"
        )
    return rows


def write_csv(rows: list[dict], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot(rows: list[dict], cfg: dict, path: Path) -> None:
    """Two panels: median (bootstrap band) and 5th percentile; yield (Wilson band)."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError("the figure needs matplotlib: pip install 'qst-transfer[plot]'") from exc
    col = {k: np.array([r[k] for r in rows], dtype=float) for k in rows[0] if k != "adjusted_rim"}
    s = col["sigma"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 3.6), sharex=True)
    ax1.fill_between(s, col["median_lo"], col["median_hi"], color=BLUE, alpha=0.2, lw=0)
    ax1.plot(s, col["median"], color=BLUE, lw=2, marker="o", ms=4, label="median (95% CI)")
    ax1.plot(s, col["p5"], color=ORANGE, lw=2, ls="--", label="5th percentile")
    ax1.set_ylabel("best transfer probability")
    ax1.legend(frameon=False, fontsize=9, loc="lower left")
    ax2.fill_between(s, col["yield_lo"], col["yield_hi"], color=BLUE, alpha=0.2, lw=0)
    ax2.plot(s, col["yield"], color=BLUE, lw=2, marker="o", ms=4)
    ax2.set_ylabel(f"yield (P > {cfg['ensemble']['threshold']}, 95% Wilson CI)")
    chain, ens = cfg["chain"], cfg["ensemble"]
    kind = "relative" if cfg["disorder"]["relative"] else "absolute"
    for ax in (ax1, ax2):
        ax.set_xscale("log")
        ax.set_ylim(-0.02, 1.02)
        ax.set_xlabel(r"relative coupling error $\sigma$")
        ax.grid(True, color="#e6e6e6", lw=0.8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(colors=MUTED)
    fig.suptitle(
        f"{chain['kind']} chain, N = {chain['n']}: {ens['trials']} devices per point "
        f"(seed {ens['seed']}), {kind} {cfg['disorder']['dist']} coupling disorder",
        fontsize=10,
        color=INK,
    )
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main(config: Path) -> None:
    cfg = load_config(config)
    rows = run(cfg)
    write_csv(rows, Path(cfg["output"]["csv"]))
    plot(rows, cfg, Path(cfg["output"]["figure"]))
    print(f"wrote {cfg['output']['csv']} and {cfg['output']['figure']}")


if __name__ == "__main__":
    default = Path(__file__).with_name("noise_sweep.toml")
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else default)
