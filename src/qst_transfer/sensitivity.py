"""Sensitivity of transfer to the couplings: exact gradients and the second-order mean loss.

Gradients are first derivatives with respect to a **bond value** ``J_e``: changing bond
``e = (i, j)`` moves both symmetric entries ``H[i, j]`` and ``H[j, i]`` together. A pair
``(i, i)`` stands for the on-site energy ``H[i, i]``. The relative (differential)
sensitivity of O'Neil et al. (IEEE L-CSS 7, 1783, 2023) is ``J_e * dF/dJ_e``.

From ``H = V diag(w) V^T``, the derivative of ``f = <target| e^(-iHt) |source>`` is the
Duhamel integral in the eigenbasis,

    df/dJ_e = sum_kl V[target, k] Phi_kl M_kl V[source, l],
    M_kl = V[i, k] V[j, l] + V[j, k] V[i, l],
    Phi_kl = -i t exp(-i t (w_k + w_l)/2) sinc((w_k - w_l) t / 2),

which is exact and stable for degenerate and nearly degenerate levels (no special case).
One diagonalization gives every bond at once. Real symmetric H only.

At perfect transfer the first-order change of the probability (and of the oracle
fidelity) vanishes for every perturbation, because ``P = 1`` is a maximum; the amplitude's
gradient vanishes for coupling perturbations only (chiral symmetry), so on-site energies
still move the phase. :func:`expected_drop` gives the leading, second-order loss instead.
"""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np

from ._matrix import as_dense, site_pairs
from ._types import MatrixLike, Metric, Phase
from .evolve import _check_hermitian
from .metrics import _check_phase, average_fidelity

__all__ = [
    "amplitude_gradient",
    "edge_list",
    "expected_drop",
    "fidelity_gradient",
    "probability_gradient",
]

Edges = tuple[np.ndarray, np.ndarray]


def _real_symmetric(H: MatrixLike) -> np.ndarray:
    """H as a dense real symmetric float array; complex or non-symmetric H raises."""
    A = as_dense(H)
    if A.ndim != 2 or A.shape[0] != A.shape[1]:
        raise ValueError(f"H must be a square matrix, got shape {A.shape}")
    if np.iscomplexobj(A):
        if np.any(A.imag != 0):
            raise TypeError("sensitivity needs a real symmetric H; complex entries found")
        A = A.real
    A = A.astype(float)
    _check_hermitian(A)
    return A


def edge_list(H: MatrixLike) -> Edges:
    """Bonds of H as ``(rows, cols)``: non-zero upper-triangle entries in row-major order.

    This is the order in which :class:`qst_transfer.Coupling` draws its noise.
    """
    A = as_dense(H)
    rows, cols = np.nonzero(np.triu(A, 1))
    return rows, cols


def _edges(A: np.ndarray, edges: Iterable[tuple[int, int]] | Edges | None) -> Edges:
    if edges is None:
        return edge_list(A)
    if (
        isinstance(edges, tuple)
        and len(edges) == 2
        and all(isinstance(e, np.ndarray) and e.ndim == 1 for e in edges)
    ):  # (rows, cols) arrays, as edge_list returns; anything else is a list of pairs
        rows, cols = (np.asarray(e, dtype=int) for e in edges)
    else:
        pairs = np.asarray(list(edges), dtype=int).reshape(-1, 2)
        rows, cols = pairs[:, 0], pairs[:, 1]
    n = A.shape[0]
    if rows.shape != cols.shape or np.any((rows < -n) | (rows >= n) | (cols < -n) | (cols >= n)):
        raise ValueError(f"edges must be site pairs in range for {n} sites")
    return rows % n, cols % n


def amplitude_gradient(
    H: MatrixLike,
    t: float,
    source: int = 0,
    target: int = -1,
    edges: Iterable[tuple[int, int]] | Edges | None = None,
) -> tuple[complex, np.ndarray]:
    """Return ``(f, df)``: the amplitude at time ``t`` and ``df/dJ_e`` for every bond.

    ``edges`` defaults to :func:`edge_list`; it may also be a ``(rows, cols)`` pair of
    NumPy arrays (as :func:`edge_list` returns) or any sequence of site pairs, including
    bonds that are zero now and ``(i, i)`` for on-site energies.
    """
    A = _real_symmetric(H)
    n = A.shape[0]
    for name, site in (("source", source), ("target", target)):
        if not -n <= site < n:
            raise IndexError(f"{name} {site} is out of range for {n} sites")
    rows, cols = _edges(A, edges)
    t = float(t)
    w, V = np.linalg.eigh(A)
    a, b = V[target], V[source]
    f = complex(np.sum(a * b * np.exp(-1j * w * t)))
    half = 0.5 * t * (w[:, None] - w[None, :])
    phi = -1j * t * np.exp(-0.5j * t * (w[:, None] + w[None, :])) * np.sinc(half / np.pi)
    G = (V * a) @ phi @ (V * b).T  # G[i, j] = sum_kl V[i,k] a_k Phi_kl V[j,l] b_l
    df = np.where(rows == cols, G[rows, cols], G[rows, cols] + G[cols, rows])
    return f, df


def probability_gradient(
    H: MatrixLike,
    t: float,
    source: int = 0,
    target: int = -1,
    edges: Iterable[tuple[int, int]] | Edges | None = None,
) -> tuple[float, np.ndarray]:
    """Return ``(P, dP)`` with ``P = |f|^2`` and ``dP/dJ_e = 2 Re(conj(f) df/dJ_e)``."""
    f, df = amplitude_gradient(H, t, source, target, edges)
    return abs(f) ** 2, 2.0 * np.real(np.conj(f) * df)


def fidelity_gradient(
    H: MatrixLike,
    t: float,
    phase: Phase = None,
    source: int = 0,
    target: int = -1,
    edges: Iterable[tuple[int, int]] | Edges | None = None,
) -> tuple[float, np.ndarray]:
    """Return ``(F, dF)`` for the average fidelity at time ``t`` in phase mode ``phase``.

    ``dF = dg/3 + Re(conj(f) df)/3``, with ``dg = Re df`` (``None``),
    ``Re(df e^(-i alpha0))`` (a float) or ``Re(conj(f) df)/|f|`` (``"oracle"``, which
    raises ``ValueError`` where ``|f| < 1e-8``: ``|f|`` has no derivative at 0, and below
    that the direction of ``f`` is numerical noise, as in :func:`transit_phase`).
    """
    mode = _check_phase(phase)
    f, df = amplitude_gradient(H, t, source, target, edges)
    if mode is None:
        dg = df.real
    elif isinstance(mode, str):  # "oracle"
        if abs(f) < 1e-8:
            raise ValueError(f"|f| = {abs(f):.1e}: the oracle fidelity has no derivative at f = 0")
        dg = np.real(np.conj(f) * df) / abs(f)
    else:
        dg = np.real(df * np.exp(-1j * mode))
    return float(average_fidelity(f, mode)), dg / 3.0 + np.real(np.conj(f) * df) / 3.0


def expected_drop(
    H: MatrixLike,
    metric: Metric,
    sigma: float,
    h: float = 1e-3,
    exclude: Iterable[tuple[int, int]] = (),
) -> float:
    """Second-order mean loss ``E[m(H) - m(H')]`` under small relative coupling disorder.

    ``H'`` scales every bond by ``1 + sigma xi_e`` with independent ``xi_e`` of mean 0 and
    variance 1 (Gaussian or uniform, as :class:`qst_transfer.Coupling`). To second order
    ``E[m(H')] - m(H) = (sigma^2 / 2) sum_e d^2 m / d eps_e^2``, where ``eps_e`` is the
    relative change of bond ``e``; the curvatures come from central differences with
    relative step ``h`` (``2 * bonds + 1`` metric calls). ``metric`` is any
    ``metric(H) -> float``, such as :class:`qst_transfer.FidelityAtTime`. Bonds in
    ``exclude`` (site pairs) are not perturbed, as in ``Coupling(exclude=...)``.

    At perfect transfer the first-order term vanishes, so this is the leading loss: the
    second-order analogue of O'Neil et al.'s Theorem 1 (IEEE L-CSS 7, 1783, 2023). For a
    best-time metric it is only approximate, since the best time moves with the device.
    """
    A = _real_symmetric(H)
    n = A.shape[0]
    if not (np.isfinite(sigma) and sigma >= 0):
        raise ValueError(f"sigma must be finite and >= 0, got {sigma}")
    if not (np.isfinite(h) and 0 < h < 1):
        raise ValueError(f"h must be in (0, 1), got {h}")
    bonds = list(zip(*(r.tolist() for r in edge_list(A)), strict=True))
    skip = set()
    for i, j in site_pairs(exclude, "exclude"):
        if not (-n <= i < n and -n <= j < n):
            raise ValueError(f"exclude pair {(i, j)} is out of range for {n} sites")
        pair = tuple(sorted((int(i) % n, int(j) % n)))
        if pair not in bonds:
            raise ValueError(f"exclude pair {(i, j)} is not a bond of H")
        skip.add(pair)
    m0 = float(metric(A))
    total = 0.0
    for i, j in bonds:
        if (i, j) in skip:
            continue
        second = -2.0 * m0
        for sign in (1.0, -1.0):
            B = A.copy()
            B[i, j] = B[j, i] = A[i, j] * (1.0 + sign * h)
            second += float(metric(B))
        total += second / h**2
    return -0.5 * sigma**2 * total
