"""Open-system evolution of one excitation under dephasing and loss (Lindblad equation).

The state is the single-excitation density matrix ``rho`` (N x N) and obeys

    rho' = -i [H, rho] + sum_j gamma_j (P_j rho P_j - {P_j, rho} / 2) - {K, rho} / 2,

with ``P_j = |j><j|`` and ``K = diag(kappa_j)``. Dephasing (Haken-Strobl) leaves the site
populations alone and damps the coherence ``rho_ij`` at ``(gamma_i + gamma_j) / 2``; loss
removes the excitation at ``kappa_j``, so the trace decays. Rates are in the inverse time
unit of H; for qubits use ``units.dephasing_rate(T_phi) = 2 / T_phi`` and
``units.loss_rate(T1) = 1 / T1``. The vectorized generator has N^2 x N^2 entries, so keep N
below about 100.

Qubit fidelity also needs the coherence ``c_j = <j| rho |vac>`` between the excitation and
the empty chain (vacuum energy 0). It obeys ``c' = (-i H - (Gamma + K)/2) c``, with
``Gamma = diag(gamma_j)``: dephasing damps it at ``gamma_j / 2`` (``1 / T_phi`` for qubits,
half the site-site rate) and loss at ``kappa_j / 2``. :func:`vacuum_coherence` evolves it.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from numpy.typing import ArrayLike
from scipy.sparse.linalg import expm_multiply

from ._types import MatrixLike
from .evolve import _check_hermitian

__all__ = ["evolve_open", "lindblad_generator", "populations", "vacuum_coherence"]


def _size(H: MatrixLike) -> int:
    shape = H.shape if sp.issparse(H) else np.shape(H)
    if len(shape) != 2 or shape[0] != shape[1]:
        raise ValueError(f"H must be a square matrix, got shape {shape}")
    return int(shape[0])


def _rates(rate: ArrayLike, n: int, name: str) -> np.ndarray:
    """Broadcast a scalar or per-site rate to length n; reject negative or non-finite."""
    r = np.asarray(rate, dtype=float)
    if r.ndim > 1 or (r.ndim == 1 and r.shape[0] != n):
        raise ValueError(f"{name} must be a scalar or have length {n}, got shape {r.shape}")
    if not np.all(np.isfinite(r)) or np.any(r < 0):
        raise ValueError(f"{name} rates must be finite and >= 0")
    return np.broadcast_to(r, (n,)).copy()


def lindblad_generator(
    H: MatrixLike, dephasing: ArrayLike = 0.0, loss: ArrayLike = 0.0
) -> sp.csr_array:
    """Sparse N^2 x N^2 generator G with ``d vec(rho)/dt = G vec(rho)`` (row-major vec).

    ``vec(A rho B) = (A kron B^T) vec(rho)``, so the Hamiltonian part is
    ``-i (H kron I - I kron H^T)`` (``H^T``, not ``H^dagger``, so complex Hermitian H works).
    Both dissipators are diagonal: entry (i, j) is
    ``gamma_i delta_ij - (gamma_i + gamma_j)/2 - (kappa_i + kappa_j)/2``.
    Rates are scalars or per-site arrays.
    """
    if not sp.issparse(H):
        H = np.asarray(H)
    n = _size(H)
    g = _rates(dephasing, n, "dephasing")
    k = _rates(loss, n, "loss")
    Hs = sp.csr_array(H, dtype=np.result_type(H.dtype, np.complex128))
    eye = sp.identity(n, dtype=complex, format="csr")
    G = -1j * (sp.kron(Hs, eye, format="csr") - sp.kron(eye, Hs.T, format="csr"))
    diss = np.diag(g) - 0.5 * (g[:, None] + g[None, :]) - 0.5 * (k[:, None] + k[None, :])
    out = sp.csr_array(G + sp.diags_array(diss.ravel()))
    out.sum_duplicates()
    return out


def evolve_open(
    H: MatrixLike,
    rho0: ArrayLike,
    times: ArrayLike,
    dephasing: ArrayLike = 0.0,
    loss: ArrayLike = 0.0,
    check: bool = True,
) -> np.ndarray:
    """Return ``rho(t)`` for each of ``times`` as a ``(len(times), N, N)`` complex array.

    ``rho0`` is an N x N density matrix or a length-N state ``psi`` (then
    ``|psi><psi|``). Times must be non-negative; any order and spacing work (the
    evolution steps ``expm_multiply`` through them in sorted order). ``check=True``
    rejects a non-Hermitian or non-finite H, as :func:`evolve` does.
    """
    if not sp.issparse(H):
        H = np.asarray(H)
    n = _size(H)
    if check:
        _check_hermitian(H)
    rho = np.asarray(rho0)
    if rho.shape == (n,):
        rho = np.outer(rho, rho.conj())
    elif rho.shape != (n, n):
        raise ValueError(f"rho0 must have shape ({n}, {n}) or ({n},), got {rho.shape}")
    t = _forward_times(times)
    G = lindblad_generator(H, dephasing, loss)
    vec = rho.reshape(-1).astype(complex)  # reshape is row-major whatever rho's memory order
    return _propagate(G, vec, t).reshape(len(t), n, n)


def _forward_times(times: ArrayLike) -> np.ndarray:
    t = np.atleast_1d(np.asarray(times, dtype=float))
    if t.ndim != 1:
        raise ValueError(f"times must be a scalar or a 1-D array, got shape {t.shape}")
    if not np.all(np.isfinite(t)) or np.any(t < 0):
        raise ValueError("times must be finite and >= 0 (open evolution runs forward only)")
    return t


def _propagate(G: sp.csr_array, vec: np.ndarray, t: np.ndarray) -> np.ndarray:
    """``exp(G t_k) vec`` for each time, stepping ``expm_multiply`` through them in order."""
    # ||exp(G dt) v - v|| <= |dt| ||G||_1 ||v||: a step below machine epsilon changes nothing.
    norm1 = float(abs(G).sum(axis=0).max()) if G.nnz else 0.0
    out = np.empty((len(t), vec.size), dtype=complex)
    t_prev = 0.0
    for idx in np.argsort(t, kind="stable"):
        if (t[idx] - t_prev) * norm1 > np.finfo(float).eps:
            vec = expm_multiply(G * (t[idx] - t_prev), vec)
            t_prev = t[idx]
        out[idx] = vec
    return out


def vacuum_coherence(
    H: MatrixLike,
    psi0: ArrayLike,
    times: ArrayLike,
    dephasing: ArrayLike = 0.0,
    loss: ArrayLike = 0.0,
    check: bool = True,
) -> np.ndarray:
    """Coherence ``c_j(t) = <j| rho(t) |vac>`` for each of ``times``, shape ``(len(times), N)``.

    The sender's qubit ``a|0> + b|1>`` starts the chain in ``a|vac> + b|psi0>``; then
    ``<j| rho |vac> = b conj(a) c_j``. ``c`` obeys ``c' = (-i H - (Gamma + K)/2) c`` with
    ``c(0) = psi0`` (see the module notes); without dephasing or loss it equals
    :func:`qst_transfer.evolve`'s state. Rates and times are as in :func:`evolve_open`.
    The fidelity of the received qubit is ``average_fidelity(c[:, target], phase,
    population=P)`` with ``P`` the target population from :func:`evolve_open`.
    """
    if not sp.issparse(H):
        H = np.asarray(H)
    n = _size(H)
    if check:
        _check_hermitian(H)
    psi = np.asarray(psi0)
    if psi.shape != (n,):
        raise ValueError(f"psi0 must have shape ({n},), got {psi.shape}")
    t = _forward_times(times)
    decay = 0.5 * (_rates(dephasing, n, "dephasing") + _rates(loss, n, "loss"))
    A = sp.csr_array(-1j * sp.csr_array(H, dtype=complex) - sp.diags_array(decay))
    return _propagate(A, psi.astype(complex), t)


def populations(rho_t: ArrayLike) -> np.ndarray:
    """Site populations: the real diagonal of ``rho`` (shape ``(..., N)``)."""
    rho = np.asarray(rho_t)
    return np.real(np.diagonal(rho, axis1=-2, axis2=-1)).copy()
