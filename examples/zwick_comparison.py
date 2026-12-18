"""Mean qubit infidelity of Christandl chains against N eps^2, compared with Zwick et al.

Run ``python examples/zwick_comparison.py [config.toml]`` (default:
``zwick_comparison.toml`` next to this script). Every bond gets uniform relative disorder
of half-width ``eps`` (``Coupling(eps / sqrt 3, dist="uniform")``), and each device is read
out at ``t = pi`` with its own arrival phase removed (Zwick's ``cos gamma = 1``). Zwick et
al. (QIC 15, 582, 2015) fit ``mean F = (1 + exp(-0.21 N eps^2)) / 2`` for chains whose two
boundary bonds are clean; here all bonds are disordered, so the curves sit slightly above
their law. The collapse onto ``N eps^2`` is only approximate: the second-order loss is
about ``(N + 4) / 9 * eps^2``, so ``(1 - F) / (N eps^2)`` falls from 0.14 at N = 16 to
0.12 at N = 128. The figure needs matplotlib (``pip install 'qst-transfer[plot]'``).
Environment overrides: ``QST_EXAMPLE_TRIALS``, ``QST_EXAMPLE_WORKERS``, ``QST_EXAMPLE_OUTDIR``.
"""

from __future__ import annotations

import csv
import os
import sys
import tomllib
from pathlib import Path

import numpy as np

from qst_transfer import Coupling, FidelityAtTime, bootstrap_ci, cached_ensemble, perfect_chain

INK, MUTED = "#191919", "#666666"
COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600"]  # one per N, in config order
MARKERS = ["o", "s", "^", "D"]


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
    """One cached ensemble per (N, eps); returns the CSV rows."""
    sw, ens = cfg["sweep"], cfg["ensemble"]
    metric = FidelityAtTime(np.pi, phase="oracle")
    rows = []
    for n in sw["n"]:
        H0 = perfect_chain(n)
        for eps in np.geomspace(sw["eps_start"], sw["eps_stop"], sw["eps_num"]):
            model = Coupling(float(eps) / np.sqrt(3), dist="uniform")
            values = cached_ensemble(
                cfg["output"]["cache"],
                H0,
                model,
                metric,
                ens["trials"],
                ens["seed"],
                ens["workers"],
            )
            lo, hi = bootstrap_ci(1 - values)
            rows.append(
                {
                    "n": n,
                    "eps": float(eps),
                    "n_eps2": n * float(eps) ** 2,
                    "mean_fidelity": float(values.mean()),
                    "infidelity": float(1 - values.mean()),
                    "infidelity_lo": lo,
                    "infidelity_hi": hi,
                }
            )
        print(
            f"N={n}: mean F from {rows[-sw['eps_num']]['mean_fidelity']:.5f} "
            f"to {rows[-1]['mean_fidelity']:.4f}"
        )
    return rows


def write_csv(rows: list[dict], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot(rows: list[dict], cfg: dict, path: Path) -> None:
    """Mean infidelity (bootstrap interval) against N eps^2, one series per N, plus Zwick."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError("the figure needs matplotlib: pip install 'qst-transfer[plot]'") from exc
    fig, ax = plt.subplots(figsize=(7, 4.4))
    for k, n in enumerate(cfg["sweep"]["n"]):
        sel = [r for r in rows if r["n"] == n]
        x = np.array([r["n_eps2"] for r in sel])
        y = np.array([r["infidelity"] for r in sel])
        err = np.array(
            [
                [r["infidelity"] - r["infidelity_lo"] for r in sel],
                [r["infidelity_hi"] - r["infidelity"] for r in sel],
            ]
        )
        ax.errorbar(
            x,
            y,
            yerr=err,
            color=COLOURS[k % 4],
            marker=MARKERS[k % 4],
            ms=5,
            lw=1.5,
            capsize=0,
            label=f"N = {n}",
        )
    x = np.geomspace(min(r["n_eps2"] for r in rows), max(r["n_eps2"] for r in rows), 200)
    c = cfg["zwick2015"]["c"]
    ax.plot(
        x,
        (1 - np.exp(-c * x)) / 2,
        color=INK,
        ls="--",
        lw=1.2,
        label=rf"Zwick 2015 fit, $(1 - e^{{-{c} N \varepsilon^2}})/2$",
    )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$N \varepsilon^2$")
    ax.set_ylabel("mean qubit infidelity 1 - F (95% CI)")
    ax.grid(True, color="#e6e6e6", lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(colors=MUTED)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    ens = cfg["ensemble"]
    ax.set_title(
        "Christandl chains, uniform relative disorder on all bonds, own phase at t = pi\n"
        f"{ens['trials']} devices per point (seed {ens['seed']})",
        fontsize=9,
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
    default = Path(__file__).with_name("zwick_comparison.toml")
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else default)
