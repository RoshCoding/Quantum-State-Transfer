# Quantum State Transfer
![ci](https://github.com/RoshCoding/Quantum-State-Transfer/actions/workflows/ci.yml/badge.svg)

Exact simulation of a single quantum excitation hopping along a 1D chain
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

![last-site probability versus time](media/fidelity.png)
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

## Testing
The tests check norm conservation, perfect transfer at t = pi, the binomial site
distribution of the Christandl chain, agreement with the analytic Bessel-function
solution of the uniform chain, Hamiltonian noise/barrier invariants, CLI
reproducibility and argument validation, plotting helpers, evolution of complex
Hermitian matrices against `scipy.linalg.expm`, and agreement with the output of the
original C code.

## History and credits
The original C + LAPACK version is preserved at tag `v1.0-cosmos`, originally developed in the UC Davis COSMOS program (with the guidance of Prof. Scalettar).

## Reference
M. Christandl, N. Datta, A. Ekert, A. J. Landahl, *Perfect State Transfer in
Quantum Spin Networks*, Phys. Rev. Lett. 92, 187902 (2004).

## License
MIT (see LICENSE).
