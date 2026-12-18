# Quantum State Transfer
![ci](https://github.com/RoshCoding/Quantum-State-Transfer/actions/workflows/ci.yml/badge.svg)

Exact simulation of a single quantum excitation hopping along a 1D chain or any network
(a tight-binding model, equivalent to one excitation in an XX spin chain).
Units: hbar = 1, so energies are in 1/time. Compares a uniform chain with the
"perfect state transfer" chain of Christandl et al.

![heatmap perfect](media/heatmap_perfect.png)

## Physics
- The state starts on site 0. The Hamiltonian is a real-symmetric tridiagonal
  matrix H; the state at time t is exp(-iHt) acting on the start state, computed
  exactly from the eigendecomposition of H.
- **Uniform chain** (equal couplings): the excitation *disperses* (the
  probability spreads like Bessel functions), reflects off the ends, and never
  refocuses (best last-site probability about 0.37). A constant on-site energy
  is a global phase for probabilities only (for qubit fidelity it shifts the
  relative phase against the vacuum).
- **Perfect chain** (couplings J_j = (lam/2) sqrt(j (N - j))): the energy levels
  are exactly evenly spaced, so the wave refocuses and arrives on the last site
  with probability 1 at t = pi/lam, then returns at 2 pi/lam.

## Results
| Chain | Best last-site probability | Time |
|---|---|---|
| Uniform (N=64, J=10) | about 0.37 | t = 3.4 |
| Perfect (N=64, lam=1) | 1.0 | t = pi |

![last-site probability versus time](media/probability.png)
![uniform heatmap](media/heatmap_uniform.png)
![perfect animation](media/perfect.gif)
![uniform animation](media/uniform.gif)

## Install and run
```bash
git clone git@github.com:RoshCoding/Quantum-State-Transfer.git
cd Quantum-State-Transfer
uv sync                            # core + dev (including plot & graphs extras)
uv sync --all-extras               # install all optional extras
# pip install 'qst-transfer[plot]' # once published to PyPI
uv run qst --chain perfect --dt 0.01 --steps 400
uv run python -m qst_transfer.plotting  # regenerate figures in media/
uv run pytest                      # run the tests
```

## Use from Python
The distribution is `qst-transfer` and the import package is `qst_transfer`
(not `qst`: the unrelated PyPI package `QST` would share its folder on macOS and
Windows, whose filesystems ignore case). A short alias keeps code readable:

```python
import numpy as np
import qst_transfer as qst

H = qst.perfect_chain(64)
times = np.arange(400) * 0.01
P = qst.probabilities(qst.evolve(H, qst.site_state(64, 0), times))
print(qst.peak_transfer(P, times))  # about (0.99996, 3.14)
```

## Graphs
The same code runs on any network: rings, grids, trees, hypercubes, your own edge list,
or a networkx graph. Builders return dense arrays, or sparse matrices with `sparse=True`
for large systems; `evolve` handles both.

```python
import numpy as np
import qst_transfer as qst

J = qst.perfect_couplings(8)  # Christandl couplings along each direction
H = qst.grid_graph(8, 8, jx=J, jy=J)  # site (x, y) has index x + 8 * y
P = qst.probabilities(qst.evolve(H, qst.site_state(64, 0), np.pi))
print(P[0, -1])  # 1.0: corner to opposite corner at t = pi

H = qst.hypercube_graph(10, sparse=True)  # 1024 sites
P = qst.probabilities(qst.evolve(H, qst.site_state(1024, 0), np.pi / 2))
print(P[0, -1])  # 1.0: opposite corners at t = pi / (2 J)
```

Units, index conventions, the dense and sparse backends and the hopping convention
(`J (XX + YY)` versus `(J / 2)(XX + YY)`) are described in
[docs/conventions.md](docs/conventions.md).

## Disorder ensembles
Real devices are built with errors, and each device is one random draw. The package
draws seeded ensembles of disordered devices and reports the distribution with intervals:

```python
import qst_transfer as qst

H = qst.perfect_chain(64)
values = qst.run_ensemble(H, qst.Coupling(0.03), qst.TransferPeak(6.4), n=200, seed=7)
s = qst.summary(values, threshold=0.9)
print(s.median, s.p5, s.yield_fraction, s.yield_ci)  # about 0.945 0.908 0.975 (0.943, 0.989)
```

`Coupling(sigma)` scales every bond by `1 + sigma xi` (`sigma` is a standard deviation;
`dist="uniform"`, `relative=False` and `exclude=` change the model), `OnSite` perturbs
on-site energies, and `Compose` chains models. Device k always uses the k-th child of
`SeedSequence(seed)`, so results do not depend on `workers=`. `evolve_open` adds dephasing
and loss for small chains. Best transfer probability of a 64-site Christandl chain over
`0 <= t <= 6.4` under relative Gaussian coupling errors (200 devices, seed 7):

| sigma | mean | median | 5th percentile | yield (P > 0.9) |
|---|---|---|---|---|
| 0.001 | 0.9999 | 0.9999 | 0.9998 | 1.00 |
| 0.01 | 0.9935 | 0.9937 | 0.9891 | 1.00 |
| 0.03 | 0.9438 | 0.9453 | 0.9080 | 0.975 (95% CI 0.943 to 0.989) |
| 0.1 | 0.5405 | 0.5316 | 0.3474 | 0.00 (95% CI 0 to 0.019) |
| 0.3 | 0.0265 | 0.0086 | 0.0001 | 0.00 |

Perfect transfer is sharp: a 3 % coupling error already pushes the yield below 100 %,
and 10 % destroys it. Small errors cost transfer quadratically (doubling `sigma` from 0.01
to 0.02 multiplies the median loss by 3.9). `examples/noise_sweep.py` runs the full sweep
from `examples/noise_sweep.toml`, caches each ensemble and writes a CSV and this figure:

![median, 5th percentile and yield versus coupling error](media/noise_sweep.png)

## Testing
The tests check norm conservation, perfect transfer at t = pi, the binomial site
distribution of the Christandl chain, agreement with the analytic Bessel-function
solution of the uniform chain, Hamiltonian noise/barrier invariants, CLI
reproducibility and argument validation, plotting helpers, evolution of complex
Hermitian matrices against `scipy.linalg.expm`, and agreement with the output of the
original C code. Graph tests compare with exact results: rings against the wrapped
Bessel solution, perfect transfer on the 4-site ring, hypercubes and Christandl grids,
uniform grids as products of chains, trees as weighted chains, and dense against sparse
evolution. Property tests (Hypothesis) check these invariants on random graphs.
Disorder tests check the models' symmetry, sparsity pattern and seeding, identical
ensembles for any number of workers, the quadratic loss law, and the Wilson and bootstrap
intervals (including simulated coverage). Open-system tests compare with a direct
integration of the Lindblad equation and the exact two-site dephasing solution.

## History and credits
The original C + LAPACK version is preserved at tag `v1.0-cosmos`, originally developed in the UC Davis COSMOS program (with the guidance of Prof. Scalettar).

## Reference
M. Christandl, N. Datta, A. Ekert, A. J. Landahl, *Perfect State Transfer in
Quantum Spin Networks*, Phys. Rev. Lett. 92, 187902 (2004).

## License
MIT (see LICENSE).
