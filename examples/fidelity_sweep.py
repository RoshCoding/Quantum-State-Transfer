"""Probability versus qubit fidelity under coupling disorder, driven by a TOML config.

Run ``python examples/fidelity_sweep.py [config.toml]`` (default: ``fidelity_sweep.toml``
next to this script). The same seeded devices are scored four ways:

1. excitation probability at the readout time;
2. qubit fidelity with no phase correction;
3. qubit fidelity with the nominal correction (the clean chain's transit phase, fixed at
   design time: what a real receiver can do);
4. qubit fidelity at each device's best time with its own phase removed (optimistic).

The CSV has the median and its 95 % bootstrap interval for each readout. The figure marks
2/3, the best average fidelity of a classical (measure and resend) channel; it needs
matplotlib (``pip install 'qst-transfer[plot]'``). Environment overrides for quick runs:
``QST_EXAMPLE_TRIALS``, ``QST_EXAMPLE_WORKERS`` and ``QST_EXAMPLE_OUTDIR``.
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
    FidelityAtTime,
    FidelityPeak,
    ProbabilityAtTime,
    bootstrap_ci,
    cached_ensemble,
    perfect_chain,
    transit_phase,
)

INK, MUTED = "#191919", "#666666"
READOUTS = {  # column prefix: (label, colour, line style)
    "probability": ("excitation probability", "#257de0", "-"),
    "none": ("qubit, no phase correction", "#f47230", ":"),
    "nominal": ("qubit, nominal phase correction", "#00b894", "--"),
    "best_oracle": ("qubit, best time and own phase", "#f2a600", "-."),
}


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


def metrics(cfg: dict) -> dict:
    """The four readouts; the nominal phase comes from the clean chain."""
    H0 = perfect_chain(cfg["chain"]["n"])
    ro = cfg["readout"]
    t_read = ro["t_over_pi"] * np.pi
    alpha0 = transit_phase(H0, t_read)
    return {
        "probability": ProbabilityAtTime(t_read),
        "none": FidelityAtTime(t_read),
        "nominal": FidelityAtTime(t_read, alpha0),
        "best_oracle": FidelityPeak(ro["t_max"], ro["dt"], "oracle"),
    }


def run(cfg: dict) -> list[dict]:
    """One cached ensemble per sigma and readout; returns the CSV rows."""
    H0 = perfect_chain(cfg["chain"]["n"])
    ens, sw = cfg["ensemble"], cfg["sweep"]
    readouts = metrics(cfg)
    rows = []
    for sigma in np.geomspace(sw["start"], sw["stop"], sw["num"]):
        row = {"sigma": float(sigma)}
        for name, metric in readouts.items():
            values = cached_ensemble(
                cfg["output"]["cache"],
                H0,
                Coupling(float(sigma)),
                metric,
                ens["trials"],
                ens["seed"],
                ens["workers"],
            )
            lo, hi = bootstrap_ci(values, np.median)
            row |= {name: float(np.median(values)), f"{name}_lo": lo, f"{name}_hi": hi}
        rows.append(row)
        print(f"sigma={sigma:.4g}  " + "  ".join(f"{k}={row[k]:.4f}" for k in readouts))
    return rows


def write_csv(rows: list[dict], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot(rows: list[dict], cfg: dict, path: Path) -> None:
    """Median of each readout with its bootstrap band, and the classical limit 2/3."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise ImportError("the figure needs matplotlib: pip install 'qst-transfer[plot]'") from exc
    col = {k: np.array([r[k] for r in rows]) for k in rows[0]}
    s = col["sigma"]
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    for name, (label, colour, style) in READOUTS.items():
        ax.fill_between(s, col[f"{name}_lo"], col[f"{name}_hi"], color=colour, alpha=0.18, lw=0)
        ax.plot(s, col[name], color=colour, ls=style, lw=2, label=label)
    ax.axhline(2 / 3, color=MUTED, ls=(0, (1, 3)), lw=1.2)
    ax.text(s[0], 2 / 3 + 0.015, "2/3: best classical channel", color=MUTED, fontsize=9)
    ax.set_xscale("log")
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel(r"relative coupling error $\sigma$")
    ax.set_ylabel("median over devices (95% CI)")
    ax.grid(True, color="#e6e6e6", lw=0.8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(colors=MUTED)
    ax.legend(frameon=False, fontsize=9, loc="lower left")
    ens, ro = cfg["ensemble"], cfg["readout"]
    t_label = "pi" if ro["t_over_pi"] == 1 else f"{ro['t_over_pi']:g} pi"
    ax.set_title(
        f"Christandl chain, N = {cfg['chain']['n']}: {ens['trials']} devices per point "
        f"(seed {ens['seed']}), readout at t = {t_label}",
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
    default = Path(__file__).with_name("fidelity_sweep.toml")
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else default)
