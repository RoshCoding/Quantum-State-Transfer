"""Static disorder models: random perturbations of H that stand for fabrication errors.

Each model is a frozen dataclass called as ``model(H, rng) -> H'``. It returns a perturbed
copy of the same kind as ``H`` (dense in, dense out; sparse in, ``csr_array`` out), keeps
H exactly Hermitian, and draws its random numbers only from ``rng``. ``sigma`` is always a
standard deviation, whatever the distribution.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, sqrt
from typing import Literal

import numpy as np
import scipy.sparse as sp

from ._matrix import float_dtype
from ._types import DisorderModel, MatrixLike, RngLike, SparseH

__all__ = ["Compose", "Coupling", "OnSite", "unit_noise"]

Dist = Literal["gaussian", "uniform"]
_DISTS = ("gaussian", "uniform")
_SQRT3 = sqrt(3.0)


def unit_noise(rng: RngLike, size: int, dist: Dist = "gaussian") -> np.ndarray:
    """Draw ``size`` values with mean 0 and standard deviation exactly 1.

    ``"gaussian"`` is the standard normal; ``"uniform"`` is uniform on ``[-sqrt 3, sqrt 3]``.
    """
    gen = np.random.default_rng(rng)
    if dist == "gaussian":
        return gen.standard_normal(size)
    if dist == "uniform":
        return gen.uniform(-_SQRT3, _SQRT3, size)
    raise ValueError(f"dist must be one of {_DISTS}, got {dist!r}")


def _check_sigma_dist(sigma: object, dist: object) -> float:
    """Validate a model's sigma and dist; return sigma as a float."""
    if isinstance(sigma, bool) or not isinstance(sigma, (int, float, np.integer, np.floating)):
        raise TypeError(f"sigma must be a real number, got {sigma!r}")
    s = float(sigma)
    if not isfinite(s) or s < 0:
        raise ValueError(f"sigma must be finite and >= 0, got {sigma!r}")
    if dist not in _DISTS:
        raise ValueError(f"dist must be one of {_DISTS}, got {dist!r}")
    return s


def _square_size(H: MatrixLike) -> int:
    """Return N for an N x N matrix, or raise ``ValueError``."""
    shape = H.shape if sp.issparse(H) else np.shape(H)
    if len(shape) != 2 or shape[0] != shape[1]:
        raise ValueError(f"H must be a square matrix, got shape {shape}")
    return int(shape[0])


@dataclass(frozen=True)
class Coupling:
    """Random error on every bond (non-zero off-diagonal entry) of H.

    One value per bond is drawn for the bonds of the upper triangle in row-major order and
    mirrored, so H stays exactly Hermitian; the diagonal and the sparsity pattern are kept.
    ``relative=True`` scales a bond to ``J (1 + sigma xi)``, ``relative=False`` shifts it
    to ``J + sigma xi``. Bonds listed in ``exclude`` (site pairs; negative indices count
    from the end) keep their value, but a value is still drawn for them, so the other
    bonds get the same noise with or without the mask. Zero bonds stay zero.
    """

    sigma: float
    dist: Dist = "gaussian"
    relative: bool = True
    exclude: tuple[tuple[int, int], ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "sigma", _check_sigma_dist(self.sigma, self.dist))
        pairs = []
        for pair in self.exclude:
            if len(pair) != 2:
                raise ValueError(f"exclude entries must be site pairs, got {pair!r}")
            pairs.append((int(pair[0]), int(pair[1])))
        object.__setattr__(self, "exclude", tuple(pairs))
        object.__setattr__(self, "relative", bool(self.relative))

    def _excluded(self, rows: np.ndarray, cols: np.ndarray, n: int) -> np.ndarray:
        """Boolean mask over the bonds (rows[k], cols[k]) that ``exclude`` names."""
        mask = np.zeros(len(rows), dtype=bool)
        if not self.exclude:
            return mask
        index = {(int(r), int(c)): k for k, (r, c) in enumerate(zip(rows, cols, strict=True))}
        for i, j in self.exclude:
            if not (-n <= i < n and -n <= j < n):
                raise ValueError(f"exclude pair {(i, j)} is out of range for {n} sites")
            a, b = sorted((i % n, j % n))
            k = index.get((a, b))
            if k is None:
                raise ValueError(f"exclude pair {(i, j)} is not a bond of H")
            mask[k] = True
        return mask

    def _perturb(self, vals: np.ndarray, xi: np.ndarray, keep: np.ndarray) -> np.ndarray:
        """Apply the error to the bond values, leaving the excluded ones untouched."""
        new = vals * (1.0 + self.sigma * xi) if self.relative else vals + self.sigma * xi
        new[keep] = vals[keep]
        return new

    def __call__(self, H: MatrixLike, rng: RngLike = None) -> np.ndarray | SparseH:
        """Return a disordered copy of H, drawing from ``rng``."""
        n = _square_size(H)
        gen = np.random.default_rng(rng)
        if sp.issparse(H):
            return self._sparse(H, gen, n)
        out = np.array(H, dtype=float_dtype(H), copy=True)
        rows, cols = np.nonzero(np.triu(out, 1))
        xi = unit_noise(gen, len(rows), self.dist)
        new = self._perturb(out[rows, cols], xi, self._excluded(rows, cols, n))
        out[rows, cols] = new
        out[cols, rows] = np.conj(new)
        return out

    def _sparse(self, H: MatrixLike, gen: np.random.Generator, n: int) -> SparseH:
        """Sparse branch: same bond order, draws and values as the dense branch."""
        csr = sp.csr_array(H, dtype=float_dtype(H), copy=True)
        csr.sum_duplicates()  # also sorts indices, so COO below is in row-major order
        coo = csr.tocoo()
        r, c, v = coo.row, coo.col, coo.data.copy()
        upper = c > r
        bond = upper & (v != 0)
        xi = unit_noise(gen, int(bond.sum()), self.dist)
        v[bond] = self._perturb(v[bond], xi, self._excluded(r[bond], c[bond], n))
        # Keep the diagonal and the upper triangle, then rebuild the lower one as its mirror.
        keep = upper | (r == c)
        ru, cu, vu = r[upper], c[upper], v[upper]
        rows = np.concatenate([r[keep], cu])
        cols = np.concatenate([c[keep], ru])
        data = np.concatenate([v[keep], np.conj(vu)])
        out = sp.csr_array((data, (rows, cols)), shape=csr.shape)
        out.sort_indices()
        return out


@dataclass(frozen=True)
class OnSite:
    """Random error on every on-site energy (diagonal entry) of H.

    One value is drawn per site. ``relative=False`` (default) adds ``sigma xi``, an absolute
    error in the units of H; ``relative=True`` scales each energy by ``1 + sigma xi``, so
    zero energies stay zero.
    """

    sigma: float
    dist: Dist = "gaussian"
    relative: bool = False

    def __post_init__(self) -> None:
        object.__setattr__(self, "sigma", _check_sigma_dist(self.sigma, self.dist))
        object.__setattr__(self, "relative", bool(self.relative))

    def __call__(self, H: MatrixLike, rng: RngLike = None) -> np.ndarray | SparseH:
        """Return a copy of H with disordered on-site energies, drawing from ``rng``."""
        n = _square_size(H)
        xi = unit_noise(rng, n, self.dist)
        if sp.issparse(H):
            csr = sp.csr_array(H, dtype=float_dtype(H), copy=True)
            csr.sum_duplicates()
            new = self._shift(csr.diagonal(), xi)
            coo = csr.tocoo()
            r, c, v = coo.row, coo.col, coo.data.copy()
            on_diag = r == c
            v[on_diag] = new[r[on_diag]]
            # Sites with no stored diagonal entry get one only if their energy is now non-zero.
            missing = np.setdiff1d(np.flatnonzero(new), r[on_diag])
            rows = np.concatenate([r, missing])
            cols = np.concatenate([c, missing])
            out = sp.csr_array((np.concatenate([v, new[missing]]), (rows, cols)), shape=csr.shape)
            out.sort_indices()
            return out
        out = np.array(H, dtype=float_dtype(H), copy=True)
        idx = np.arange(n)
        out[idx, idx] = self._shift(np.diagonal(out).copy(), xi)
        return out

    def _shift(self, d: np.ndarray, xi: np.ndarray) -> np.ndarray:
        """New on-site energies from the old ones ``d`` and unit noise ``xi``."""
        return d * (1.0 + self.sigma * xi) if self.relative else d + self.sigma * xi


@dataclass(frozen=True)
class Compose:
    """Apply several disorder models in order, all drawing from the same generator."""

    parts: tuple[DisorderModel, ...]

    def __post_init__(self) -> None:
        parts = tuple(self.parts)
        if not all(callable(p) for p in parts):
            raise TypeError("every part of Compose must be a disorder model (callable)")
        object.__setattr__(self, "parts", parts)

    def __call__(self, H: MatrixLike, rng: RngLike = None) -> MatrixLike:
        """Return H after every part, drawing from one generator in order."""
        gen = np.random.default_rng(rng)
        for part in self.parts:
            H = part(H, gen)
        return H
