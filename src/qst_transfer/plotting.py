"""Figures and animations: run ``uv run python -m qst_transfer.plotting`` to regenerate media."""

from __future__ import annotations

import warnings
from os import PathLike
from pathlib import Path

import numpy as np

try:
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter
    from matplotlib.axes import Axes
    from matplotlib.colors import PowerNorm
    from matplotlib.lines import Line2D
except ImportError as exc:
    raise ImportError(
        "Plotting requires matplotlib; install with: pip install 'qst-transfer[plot]'"
    ) from exc

from .analysis import probabilities
from .evolve import evolve, site_state
from .hamiltonian import perfect_chain, uniform_chain


def probability_plot(
    P: np.ndarray,
    times: np.ndarray,
    target: int = -1,
    ax: Axes | None = None,
    label: str | None = None,
    mark_pi: bool = False,
) -> Axes:
    """Line plot of the excitation probability at one site versus time.

    This is a probability, not a qubit fidelity: see :func:`qst_transfer.average_fidelity`.
    """
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 3.5))
    ax.plot(times, P[:, target], label=label)
    if mark_pi:
        ax.axvline(np.pi, color="gray", linestyle="--", linewidth=1, label=r"$t=\pi$")
    ax.set_xlabel("time t (1/energy)")
    ax.set_ylabel("probability at target site")
    ax.set_ylim(0, 1.05)
    if label or mark_pi:
        ax.legend()
    return ax


def fidelity_plot(
    P: np.ndarray,
    times: np.ndarray,
    target: int = -1,
    ax: Axes | None = None,
    label: str | None = None,
    mark_pi: bool = False,
) -> Axes:
    """Deprecated alias of :func:`probability_plot` (it always plotted probability).

    Will be removed in version 0.4.
    """
    warnings.warn(
        "fidelity_plot plots probability, not fidelity; use probability_plot instead "
        "(fidelity_plot will be removed in version 0.4)",
        DeprecationWarning,
        stacklevel=2,
    )
    return probability_plot(P, times, target, ax, label, mark_pi)


def heatmap(
    P: np.ndarray, times: np.ndarray, ax: Axes | None = None, title: str | None = None
) -> Axes:
    """Image of P: x = site, y = time, color = probability."""
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 5))
    n = P.shape[1]
    im = ax.imshow(
        P,
        aspect="auto",
        origin="lower",
        extent=(-0.5, n - 0.5, float(times[0]), float(times[-1])),
        norm=PowerNorm(gamma=0.5, vmin=0, vmax=1),
        cmap="viridis",
    )
    ax.figure.colorbar(im, ax=ax, label="probability")
    ax.set_xlabel("site")
    ax.set_ylabel("time t (1/energy)")
    if title:
        ax.set_title(title)
    return ax


def animate(
    P: np.ndarray,
    times: np.ndarray,
    out: str | PathLike[str],
    target: int = -1,
    fps: int = 20,
    step: int = 1,
) -> None:
    """Save a GIF of the probability along the chain; needs no ffmpeg (uses Pillow)."""
    n = P.shape[1]
    sites = np.arange(n)
    fig, ax = plt.subplots(figsize=(6, 3), dpi=80)
    (line,) = ax.plot(sites, P[0], "o-", markersize=3)
    ax.axvline(sites[target], color="red", alpha=0.3, label="target site")
    ax.set_ylim(0, 1)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_xlabel("site")
    ax.set_ylabel("probability")
    ax.legend(loc="upper center")

    def update(k: int) -> tuple[Line2D]:
        line.set_ydata(P[k])
        ax.set_title(f"t = {times[k]:.2f}")
        return (line,)

    anim = FuncAnimation(fig, update, frames=range(0, len(times), step), blit=False)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    anim.save(str(out), writer=PillowWriter(fps=fps))
    plt.close(fig)


def make_figures(
    outdir: str | PathLike[str] = "media",
    times: np.ndarray | None = None,
    anim_times: np.ndarray | None = None,
) -> None:
    """Regenerate every figure used in the README.

    ``times`` (heatmaps and line plot) defaults to 1000 steps of 0.02; ``anim_times``
    (GIFs) defaults to 64 frames of 0.1, which covers the transfer time ``t = pi``.
    """
    plt.switch_backend("Agg")  # no window; works on servers and CI
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    if times is None:
        times = np.arange(1000) * 0.02
    if anim_times is None:
        anim_times = np.arange(64) * 0.1
    psi0 = site_state(64)
    P = {
        "uniform": probabilities(evolve(uniform_chain(64), psi0, times)),
        "perfect": probabilities(evolve(perfect_chain(64), psi0, times)),
    }
    for name, data in P.items():
        fig, ax = plt.subplots(figsize=(6, 5))
        heatmap(data, times, ax=ax, title=f"{name} chain")
        fig.savefig(out / f"heatmap_{name}.png", dpi=150, bbox_inches="tight")
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 3.5))
    for name, data in P.items():
        probability_plot(data, times, ax=ax, label=name)
    ax.axvline(np.pi, color="gray", linestyle="--", linewidth=1)
    fig.savefig(out / "probability.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    for name, H in (("uniform", uniform_chain(64)), ("perfect", perfect_chain(64))):
        data = probabilities(evolve(H, psi0, anim_times))
        animate(data, anim_times, out / f"{name}.gif", fps=15)


if __name__ == "__main__":
    make_figures()
