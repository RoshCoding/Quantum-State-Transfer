"""Hamiltonians on graphs: weighted adjacency matrices of common networks (hbar = 1).

Every builder returns a dense ``numpy`` array by default and a ``scipy.sparse.csr_array``
with ``sparse=True``. ``H[i, j]`` is the hopping amplitude between sites i and j (the
weighted adjacency matrix); diagonal entries are on-site energies. Only real weights are
accepted. networkx is optional and imported only inside :func:`from_networkx`.
"""

from __future__ import annotations

from collections.abc import Hashable, Sequence
from typing import TYPE_CHECKING, Any, Literal, overload

import numpy as np
import scipy.sparse as sp
from numpy.typing import ArrayLike

from ._types import SparseH

if TYPE_CHECKING:
    import networkx as nx

__all__ = [
    "balanced_tree",
    "from_edges",
    "from_networkx",
    "grid_graph",
    "hypercube_graph",
    "path_graph",
    "ring_graph",
]


def _real_values(value: ArrayLike, length: int, name: str) -> np.ndarray:
    """Broadcast a real scalar, or check a real array of ``length``, and return floats."""
    arr = np.asarray(value)
    if np.iscomplexobj(arr):
        raise TypeError(f"{name} must be real; complex couplings are not supported")
    arr = arr.astype(float)
    if arr.ndim == 0:
        arr = np.full(length, float(arr))
    elif arr.shape != (length,):
        raise ValueError(f"{name} must be a scalar or have length {length}, got shape {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must be finite")
    return arr


def _check_count(value: int, minimum: int, name: str) -> int:
    """Check an integer size argument and return it as ``int``."""
    if isinstance(value, bool) or not isinstance(value, int | np.integer):
        raise TypeError(f"{name} must be an integer, got {value!r}")
    if value < minimum:
        raise ValueError(f"{name} must be at least {minimum}, got {value}")
    return int(value)


@overload
def from_edges(
    n: int,
    edges: ArrayLike,
    weights: ArrayLike | None = ...,
    onsite: ArrayLike | None = ...,
    *,
    sparse: Literal[False] = ...,
) -> np.ndarray: ...
@overload
def from_edges(
    n: int,
    edges: ArrayLike,
    weights: ArrayLike | None = ...,
    onsite: ArrayLike | None = ...,
    *,
    sparse: Literal[True],
) -> SparseH: ...
@overload
def from_edges(
    n: int,
    edges: ArrayLike,
    weights: ArrayLike | None = ...,
    onsite: ArrayLike | None = ...,
    *,
    sparse: bool,
) -> np.ndarray | SparseH: ...
def from_edges(
    n: int,
    edges: ArrayLike,
    weights: ArrayLike | None = None,
    onsite: ArrayLike | None = None,
    *,
    sparse: bool = False,
) -> np.ndarray | SparseH:
    """Build H for ``n`` sites from undirected ``edges`` (pairs ``(i, j)``, each listed once).

    ``weights`` (scalar or one per edge, default 1) sets each coupling and is written to
    both ``(i, j)`` and ``(j, i)``; ``onsite`` (scalar or one per site) fills the diagonal.
    Raises ``ValueError`` for an endpoint outside ``[0, n)``, a self-loop (use ``onsite``),
    a pair listed twice in either order (summing would silently double a coupling), or a
    weight count that does not match. Explicit zero weights stay stored in sparse output.
    """
    n = _check_count(n, 1, "n")
    e = np.asarray(edges)
    if e.size == 0:
        e = np.empty((0, 2), dtype=int)
    if e.ndim != 2 or e.shape[1] != 2:
        raise ValueError(f"edges must have shape (m, 2), got {e.shape}")
    if not np.issubdtype(e.dtype, np.integer):
        raise TypeError(f"edges must contain integers, got dtype {e.dtype}")
    i, j = e[:, 0].astype(np.int64), e[:, 1].astype(np.int64)
    bad = (i < 0) | (i >= n) | (j < 0) | (j >= n)
    if bad.any():
        k = int(np.argmax(bad))
        raise ValueError(f"edge {k} = ({i[k]}, {j[k]}) has an endpoint outside [0, {n})")
    loops = i == j
    if loops.any():
        k = int(np.argmax(loops))
        raise ValueError(f"edge {k} = ({i[k]}, {j[k]}) is a self-loop; use onsite instead")
    pairs = np.stack([np.minimum(i, j), np.maximum(i, j)], axis=1)
    uniq, counts = np.unique(pairs, axis=0, return_counts=True)
    if (counts > 1).any():
        a, b = uniq[int(np.argmax(counts > 1))]
        raise ValueError(f"edge ({a}, {b}) is listed more than once (in either order)")
    w = _real_values(1.0 if weights is None else weights, len(i), "weights")
    diag = None if onsite is None else _real_values(onsite, n, "onsite")

    if sparse:
        rows = [i, j]
        cols = [j, i]
        data = [w, w]
        if diag is not None:
            rows.append(np.arange(n))
            cols.append(np.arange(n))
            data.append(diag)
        coo = sp.coo_array(
            (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)
        )
        out = sp.csr_array(coo)
        out.sort_indices()
        return out
    H = np.zeros((n, n))
    H[i, j] = w
    H[j, i] = w
    if diag is not None:
        H[np.arange(n), np.arange(n)] = diag
    return H


@overload
def path_graph(
    n: int, couplings: ArrayLike = ..., *, sparse: Literal[False] = ...
) -> np.ndarray: ...
@overload
def path_graph(n: int, couplings: ArrayLike = ..., *, sparse: Literal[True]) -> SparseH: ...
@overload
def path_graph(n: int, couplings: ArrayLike = ..., *, sparse: bool) -> np.ndarray | SparseH: ...
def path_graph(n: int, couplings: ArrayLike = 1.0, *, sparse: bool = False) -> np.ndarray | SparseH:
    """Open chain of ``n`` sites; ``couplings`` is a scalar or the n-1 bond values in order."""
    n = _check_count(n, 1, "n")
    edges = np.stack([np.arange(n - 1), np.arange(1, n)], axis=1)
    return from_edges(n, edges, _real_values(couplings, n - 1, "couplings"), sparse=sparse)


@overload
def ring_graph(n: int, coupling: float = ..., *, sparse: Literal[False] = ...) -> np.ndarray: ...
@overload
def ring_graph(n: int, coupling: float = ..., *, sparse: Literal[True]) -> SparseH: ...
@overload
def ring_graph(n: int, coupling: float = ..., *, sparse: bool) -> np.ndarray | SparseH: ...
def ring_graph(n: int, coupling: float = 1.0, *, sparse: bool = False) -> np.ndarray | SparseH:
    """Closed ring of ``n >= 3`` sites with uniform ``coupling`` (site n-1 bonds to site 0)."""
    n = _check_count(n, 3, "n")
    edges = np.stack([np.arange(n), (np.arange(n) + 1) % n], axis=1)
    return from_edges(n, edges, coupling, sparse=sparse)


@overload
def grid_graph(
    lx: int, ly: int, jx: ArrayLike = ..., jy: ArrayLike = ..., *, sparse: Literal[False] = ...
) -> np.ndarray: ...
@overload
def grid_graph(
    lx: int, ly: int, jx: ArrayLike = ..., jy: ArrayLike = ..., *, sparse: Literal[True]
) -> SparseH: ...
@overload
def grid_graph(
    lx: int, ly: int, jx: ArrayLike = ..., jy: ArrayLike = ..., *, sparse: bool
) -> np.ndarray | SparseH: ...
def grid_graph(
    lx: int, ly: int, jx: ArrayLike = 1.0, jy: ArrayLike = 1.0, *, sparse: bool = False
) -> np.ndarray | SparseH:
    """Rectangular ``lx`` by ``ly`` lattice; site ``(x, y)`` has index ``x + lx * y``.

    ``jx`` (scalar or lx-1 values) couples columns x and x+1 in every row; ``jy`` (scalar
    or ly-1 values) couples rows y and y+1. H is the Kronecker sum of the two paths, so
    evolution factorizes into the two chains.
    """
    lx = _check_count(lx, 1, "lx")
    ly = _check_count(ly, 1, "ly")
    hx = path_graph(lx, jx, sparse=True)
    hy = path_graph(ly, jy, sparse=True)
    H = sp.kron(sp.eye_array(ly), hx, format="csr") + sp.kron(hy, sp.eye_array(lx), format="csr")
    out = sp.csr_array(H)
    out.sort_indices()
    return out if sparse else out.toarray()


@overload
def balanced_tree(
    branching: int, depth: int, coupling: float = ..., *, sparse: Literal[False] = ...
) -> np.ndarray: ...
@overload
def balanced_tree(
    branching: int, depth: int, coupling: float = ..., *, sparse: Literal[True]
) -> SparseH: ...
@overload
def balanced_tree(
    branching: int, depth: int, coupling: float = ..., *, sparse: bool
) -> np.ndarray | SparseH: ...
def balanced_tree(
    branching: int, depth: int, coupling: float = 1.0, *, sparse: bool = False
) -> np.ndarray | SparseH:
    """Tree where every node above the leaves has ``branching`` children, ``depth`` levels.

    Nodes are numbered level by level from the root 0; the children of node k are
    ``branching * k + 1`` to ``branching * k + branching``. Size ``sum(b**l, l = 0..depth)``.
    """
    b = _check_count(branching, 1, "branching")
    d = _check_count(depth, 1, "depth")
    n = sum(b**level for level in range(d + 1))
    children = np.arange(1, n)
    parents = (children - 1) // b
    return from_edges(n, np.stack([parents, children], axis=1), coupling, sparse=sparse)


@overload
def hypercube_graph(
    d: int, coupling: float = ..., *, sparse: Literal[False] = ...
) -> np.ndarray: ...
@overload
def hypercube_graph(d: int, coupling: float = ..., *, sparse: Literal[True]) -> SparseH: ...
@overload
def hypercube_graph(d: int, coupling: float = ..., *, sparse: bool) -> np.ndarray | SparseH: ...
def hypercube_graph(d: int, coupling: float = 1.0, *, sparse: bool = False) -> np.ndarray | SparseH:
    """``d``-dimensional hypercube on ``2**d`` sites; sites whose bit strings differ in one bit
    are coupled. Opposite corners (0 and ``2**d - 1``) transfer perfectly at ``pi / (2 J)``."""
    d = _check_count(d, 1, "d")
    n = 2**d
    sites = np.arange(n)
    edges = [
        np.stack([sites[sites & (1 << k) == 0], sites[sites & (1 << k) == 0] | (1 << k)], axis=1)
        for k in range(d)
    ]
    return from_edges(n, np.concatenate(edges), coupling, sparse=sparse)


@overload
def from_networkx(
    G: nx.Graph,
    weight: str | None = ...,
    nodelist: Sequence[Hashable] | None = ...,
    onsite: str | ArrayLike | None = ...,
    *,
    sparse: Literal[False] = ...,
) -> tuple[np.ndarray, list[Any]]: ...
@overload
def from_networkx(
    G: nx.Graph,
    weight: str | None = ...,
    nodelist: Sequence[Hashable] | None = ...,
    onsite: str | ArrayLike | None = ...,
    *,
    sparse: Literal[True],
) -> tuple[SparseH, list[Any]]: ...
@overload
def from_networkx(
    G: nx.Graph,
    weight: str | None = ...,
    nodelist: Sequence[Hashable] | None = ...,
    onsite: str | ArrayLike | None = ...,
    *,
    sparse: bool,
) -> tuple[np.ndarray | SparseH, list[Any]]: ...
def from_networkx(
    G: nx.Graph,
    weight: str | None = "weight",
    nodelist: Sequence[Hashable] | None = None,
    onsite: str | ArrayLike | None = None,
    *,
    sparse: bool = False,
) -> tuple[np.ndarray | SparseH, list[Any]]:
    """Build H from an undirected networkx graph; returns ``(H, nodes)``.

    Row k of H belongs to ``nodes[k]`` (``nodelist``, default ``list(G)``), so use
    ``nodes.index(label)`` to find a start site. Edge attribute ``weight`` gives the
    coupling (missing means 1; ``weight=None`` sets all to 1). ``onsite`` is a node
    attribute name (missing means 0) or one value per node in ``nodes`` order. Directed
    graphs, multigraphs and self-loops are rejected.
    """
    try:
        import networkx as nx
    except ImportError:
        raise ImportError(
            "from_networkx requires networkx; install with: pip install 'qst-transfer[graphs]'"
        ) from None
    if G.is_directed():
        raise ValueError("directed graphs are not supported; convert with G.to_undirected()")
    if G.is_multigraph():
        raise ValueError("multigraphs are not supported; combine parallel edges first")
    if nx.number_of_selfloops(G):
        raise ValueError("self-loops are not supported; use onsite for on-site energies")
    nodes = list(G) if nodelist is None else list(nodelist)
    if len(nodes) != G.number_of_nodes() or set(nodes) != set(G):
        raise ValueError("nodelist must list every node of G exactly once")
    index = {node: k for k, node in enumerate(nodes)}
    edges = np.array([(index[u], index[v]) for u, v in G.edges()], dtype=np.int64)
    weights = [
        1.0 if weight is None else data.get(weight, 1.0) for _, _, data in G.edges(data=True)
    ]
    if isinstance(onsite, str):
        onsite = [G.nodes[node].get(onsite, 0.0) for node in nodes]
    H = from_edges(len(nodes), edges, np.asarray(weights).reshape(-1), onsite, sparse=sparse)
    return H, nodes
