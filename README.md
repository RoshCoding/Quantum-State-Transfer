# Quantum State Transfer
![ci](https://github.com/RoshCoding/Quantum-State-Transfer/actions/workflows/ci.yml/badge.svg)

Exact simulation of a single quantum excitation hopping along a 1D chain or any network
(a tight-binding model, equivalent to one excitation in an XX spin chain).
Units: hbar = 1, so energies are in 1/time. Compares a uniform chain with the
"perfect state transfer" chain of Christandl et al.

![heatmap perfect](https://raw.githubusercontent.com/RoshCoding/Quantum-State-Transfer/main/media/heatmap_perfect.png)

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
  with probability 1 at t = pi/lam, then returns at 2 pi/lam. It arrives with the
  phase (-i)^(N-1), so a qubit read out without a phase correction has average
  fidelity exactly 2/3 for every even N, no better than a classical channel.

## Results
| Chain | Best last-site probability | Time |
|---|---|---|
| Uniform (N=64, J=10) | about 0.37 | t = 3.4 |
| Perfect (N=64, lam=1) | 1.0 | t = pi |

![last-site probability versus time](https://raw.githubusercontent.com/RoshCoding/Quantum-State-Transfer/main/media/probability.png)
![uniform heatmap](https://raw.githubusercontent.com/RoshCoding/Quantum-State-Transfer/main/media/heatmap_uniform.png)
![perfect animation](https://raw.githubusercontent.com/RoshCoding/Quantum-State-Transfer/main/media/perfect.gif)
![uniform animation](https://raw.githubusercontent.com/RoshCoding/Quantum-State-Transfer/main/media/uniform.gif)

## Install
```bash
pip install qst-transfer              # core: NumPy and SciPy only
pip install "qst-transfer[plot]"      # adds matplotlib, for figures
pip install "qst-transfer[graphs]"    # adds networkx, for from_networkx
qst --chain perfect --dt 0.01 --steps 400   # command-line tool
```
Python 3.11 or newer. The examples, tests and documentation are in the
[GitHub repository](https://github.com/RoshCoding/Quantum-State-Transfer).

From source, with [uv](https://docs.astral.sh/uv/):
```bash
git clone https://github.com/RoshCoding/Quantum-State-Transfer.git
cd Quantum-State-Transfer
uv sync                                  # core + dev (including plot & graphs extras)
uv run qst --chain perfect --dt 0.01 --steps 400
uv run python -m qst_transfer.plotting   # regenerate figures in media/
uv run pytest                            # run the tests
uv run mypy                              # type-check the package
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
[docs/conventions.md](https://github.com/RoshCoding/Quantum-State-Transfer/blob/main/docs/conventions.md).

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
to 0.02 multiplies the median loss by 3.9). [`examples/noise_sweep.py`](https://github.com/RoshCoding/Quantum-State-Transfer/blob/main/examples/noise_sweep.py) runs the full sweep
from [`examples/noise_sweep.toml`](https://github.com/RoshCoding/Quantum-State-Transfer/blob/main/examples/noise_sweep.toml), caches each ensemble and writes a CSV and this figure:

![median, 5th percentile and yield versus coupling error](https://raw.githubusercontent.com/RoshCoding/Quantum-State-Transfer/main/media/noise_sweep.png)

`summary` also reports `rim1`, the mean infidelity `1 - mean`: the robustness-infidelity
measure `RIM_1` of Khalid et al. (2023), who recommend it for comparing designs
(`rim(values, p)` gives `RIM_p`). With the clean device's value as `baseline` it adds
the adjusted RIM of O'Neil et al. (2023), the loss caused by the disorder alone. Their
group's MATLAB code characterizes the robustness of spin-network transfer controllers;
this package provides seeded ensembles and these statistics in Python.

## Qubit fidelity
Sending a qubit is not the same as moving an excitation. The receiver gets the qubit's
state with the transfer amplitude's phase on it, so every fidelity names a phase
correction and a readout time ([`docs/conventions.md`](https://github.com/RoshCoding/Quantum-State-Transfer/blob/main/docs/conventions.md)):

```python
import numpy as np
import qst_transfer as qst

H = qst.perfect_chain(64)
alpha0 = qst.transit_phase(H, np.pi)  # pi/2: the clean chain's arrival phase
for name, metric in {
    "probability": qst.ProbabilityAtTime(np.pi),
    "no correction": qst.FidelityAtTime(np.pi),
    "nominal correction": qst.FidelityAtTime(np.pi, phase=alpha0),
}.items():
    values = qst.run_ensemble(H, qst.Coupling(0.03), metric, n=200, seed=7)
    print(name, round(float(np.median(values)), 4))  # 0.9427, 0.6571, 0.9808
```

Medians over the same 200 devices (seed 7) of the 64-site chain under relative Gaussian
coupling errors, read out at t = pi (last column: each device's best time with its own
phase removed, an optimistic bound):

| sigma | probability | qubit, no correction | qubit, nominal correction | qubit, best time |
|---|---|---|---|---|
| 0.01 | 0.9935 | 0.6656 | 0.9978 | 0.9979 |
| 0.03 | 0.9427 | 0.6571 | 0.9808 | 0.9816 |
| 0.1 | 0.5074 | 0.5846 | 0.8220 | 0.8316 |

The probability alone misleads both ways. It flatters the textbook chain, whose
uncorrected qubit fidelity is only 2/3, and it overstates how bad the uniform chain is
for a qubit: the clean uniform chain (N = 64, J = 10, no on-site energy) reaches
probability 0.366 but fidelity 0.763 with its phase corrected (0.561 without). With a
phase correction the infidelity is about a third of the probability loss. For coupling
disorder the fixed (nominal) correction is almost as good as knowing each device's
phase, because the chain's symmetry fixes the arrival phase.

![probability and qubit fidelity versus coupling error](https://raw.githubusercontent.com/RoshCoding/Quantum-State-Transfer/main/media/fidelity_sweep.png)

[`examples/fidelity_sweep.py`](https://github.com/RoshCoding/Quantum-State-Transfer/blob/main/examples/fidelity_sweep.py) draws this figure, and [`examples/zwick_comparison.py`](https://github.com/RoshCoding/Quantum-State-Transfer/blob/main/examples/zwick_comparison.py)
compares the mean infidelity of 16- to 128-site chains with the scaling law of Zwick et
al. (QIC 15, 582, 2015). `FidelityAtTime` also takes `dephasing=` and `loss=` rates: a
qubit dephasing time of 20 us (`qst.dephasing_rate(20.0)`) lowers the clean 64-site
chain's fidelity at t = pi us, with the nominal phase correction, to 0.915.

At perfect transfer the first-order sensitivity to every coupling is zero, so small
errors cost fidelity quadratically. `qst.expected_drop(H, metric, sigma)` gives that
second-order loss for any metric from `2 * bonds + 1` evaluations (69.3 sigma^2 in
probability for the 64-site chain, within 1 % of Monte Carlo), and
`qst.fidelity_gradient` gives exact per-bond gradients away from the optimum.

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
Fidelity tests check Bose's formula against a full 4-qubit simulation averaged over the
Bloch sphere, the qubit fidelity under dephasing against Kay's exact single-error
formula, gradients against finite differences, the second-order loss against Monte
Carlo, and the published disorder results of Zwick et al. through the fidelity metric.

## History and credits
The original C + LAPACK version is preserved at tag `v1.0-cosmos`, originally developed in the UC Davis COSMOS program (with the guidance of Prof. Scalettar).

## References
- M. Christandl, N. Datta, A. Ekert, A. J. Landahl, *Perfect State Transfer in
  Quantum Spin Networks*, Phys. Rev. Lett. 92, 187902 (2004).
- Bose, *Quantum Communication through an Unmodulated Spin Chain*, Phys. Rev. Lett.
  91, 207901 (2003): the averaged qubit fidelity.
- Kay, *A Review of Perfect State Transfer and its Application as a Constructive
  Tool*, Int. J. Quantum Inf. 8, 641 (2010): the perfect-transfer conditions and the
  dephasing fidelity used in the tests.
- Zwick et al., *Robustness of spin-coupling distributions for perfect quantum state
  transfer*, Phys. Rev. A 84, 022311 (2011), and *Quantum state transfer in disordered
  spin chains: How much engineering is reasonable?*, Quant. Inf. Comput. 15, 582
  (2015): the disorder results reproduced by the tests and the scaling law above.
- Khalid et al., *Statistically characterizing robustness and fidelity of quantum
  controls and quantum control algorithms*, Phys. Rev. A 107, 032606 (2023): the
  robustness-infidelity measure `RIM_p`.
- O'Neil et al., *Analyzing and Unifying Robustness Measures for Excitation Transfer
  Control in Spin Networks*, IEEE Control Syst. Lett. 7, 1783 (2023): the adjusted RIM
  and relative sensitivity.

## License
MIT (see LICENSE).
