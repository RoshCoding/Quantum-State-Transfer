# Conventions

The rules every function in `qst_transfer` follows. When a paper and this page disagree on
a convention, convert to this page's before comparing numbers.

## Model

- One excitation on a network of sites (the single-excitation sector of an XX spin model,
  equivalently a tight-binding model). The state is a vector of N complex amplitudes.
- `H` is the **weighted adjacency matrix**: `H[i, j]` is the coupling (hopping amplitude)
  between sites i and j, and `H[i, i]` is the on-site energy of site i. `H` must be
  Hermitian; the builders return real symmetric matrices.
- Evolution is `psi(t) = exp(-i H t) psi(0)` with `hbar = 1`. `evolve` computes it exactly.

## Hopping amplitude versus spin coupling (factor 2)

`H[i, j] = J` means the excitation hops with amplitude `J`. In spin language this is

```text
J (s+_i s-_j + s-_i s+_j) = (J / 2) (X_i X_j + Y_i Y_j).
```

Papers that write `J (X_i X_j + Y_i Y_j)` have hopping amplitude `2 J`, so their `J` must be
doubled before it goes into `H`. `perfect_chain` uses hopping amplitudes
`(lam / 2) sqrt(j (N - j))` and transfers at `t = pi / lam`; check a paper's form before
comparing its couplings or times with these.

## Units

- Time in microseconds (us), energies and couplings in radians per microsecond (rad/us).
- Lab frequencies are usually quoted as `f = g / 2 pi` in MHz or GHz. Convert with
  `mhz(f)` or `ghz(f)`, which multiply by `2 pi` (forgetting it is a silent factor 6.28).
  Convert times with `ns(t)` (ns to us) and `to_ns(t)` (us to ns).
- Example: a Christandl chain with level spacing 1 MHz is `perfect_chain(n, lam=mhz(1))`
  and transfers at `t = pi / lam = 0.5 us`, so `to_ns(pi / mhz(1))` is 500.
- Code that never mentions units is simply dimensionless (`J = 1`, times in `1 / J`).

## Adjacency versus Laplacian

Quantum-walk papers sometimes use the graph Laplacian `L = D - A` (D is the diagonal of
vertex degrees) instead of the adjacency matrix A. This package always uses A.

- On an irregular graph (for example a path, a tree or a grid) the two describe different
  physics: `D` acts as a site-dependent on-site energy.
- On a d-regular graph (every site has d neighbours, for example a ring or a hypercube)
  `L = d I - A`. That is a constant shift **and a sign change** of A. The sign change
  reverses the direction of time: `exp(-i L t) = exp(-i d t) exp(+i A t)`. For a start on a
  single site (any real initial state) the probabilities are the same as under A; for a
  complex initial state, such as `(|0> + i |1>) / sqrt 2`, they differ.

## Probabilities versus qubit fidelity

A constant on-site energy (for example the default `-13.6` of `uniform_chain`) multiplies
the state by a global phase, so it changes no probability. For a qubit it is a phase
relative to the empty state, so it does change an uncorrected qubit fidelity. Any fidelity
statement names its phase convention and readout time.

- **Embedding.** Each site is a qubit with `|0>` empty and `|1>` excited, and the energy of
  the empty chain (the vacuum) is fixed to 0. The sender's qubit `a|0> + b|1>` becomes
  `a|vac> + b|source>`.
- **Amplitude.** `f(t) = <target| exp(-iHt) |source>`; the transfer probability is
  `P = |f|^2`. For the Christandl chain `f(t) = (-i)^(N-1) sin^(N-1)(lam t / 2)`.
- **Fidelity.** Averaged over the Bloch sphere, the received qubit's fidelity is Bose's
  `F = 1/2 + g/3 + P/6` (PRL 91, 207901, 2003); `average_fidelity(f, phase)`. Perfect
  transfer gives 1, no transfer 1/2, and 2/3 is the best a classical (measure and resend)
  channel achieves.
- **Phase modes** set `g`:
  - `phase=None`: no correction, `g = Re f`. The textbook chain at `t = pi/lam` then gives
    exactly 2/3 for every even N, 1/3 for N = 3 mod 4 and 1 for N = 1 mod 4.
  - `phase=alpha0` (a float): a fixed receiver rotation chosen at design time,
    `g = Re(f e^(-i alpha0))`. `transit_phase(H0, t)` gives the clean device's `alpha0`
    (pi/2 for the 64-site chain). This is what a real receiver can do.
  - `phase="oracle"`: each device's own phase is removed, `g = |f|`; an upper bound, and
    the convention of Zwick et al. (`cos gamma = 1`).
- **Readout.** A *fixed time* (`ProbabilityAtTime`, `FidelityAtTime`, normally
  `t = pi/lam`) is what a receiver does; a *best time* (`TransferPeak`, `FidelityPeak`)
  lets each device pick its own and is optimistic.
- **Infidelity is about a third of the probability loss.** With `|f| = 1 - d` and the
  phase corrected, `1 - F = (2/3) d - d^2/6` while `1 - P = 2d - d^2`.
- **Chiral symmetry.** With couplings only between neighbours of opposite parity (a chain)
  and no on-site energy, `f` is purely imaginary for even N and purely real for odd N
  under *any* coupling disorder. The nominal correction then equals the oracle until the
  sign of `f` flips (which needs `|f|` to pass through 0, so only at large disorder).
  On-site disorder breaks this.
- **Arrival window.** `arrival_window(y, times, threshold)` is the contiguous interval
  around the maximum where `y >= threshold`, with edges interpolated linearly. For the
  Christandl chain and `P >= P_thr` it is `(2/lam) arcsin(x) <= t <= (2/lam)(pi - arcsin x)`
  with `x = P_thr^(1/(2(N-1)))`: 3.0598 to 3.2234 for N = 64 and `P_thr = 0.9`. Its width
  shrinks like `1/sqrt(N)`.

## Sensitivity

- Gradients (`amplitude_gradient`, `probability_gradient`, `fidelity_gradient`) are
  derivatives with respect to a **bond value** `J_e`: both symmetric entries `H[i, j]` and
  `H[j, i]` move together. A pair `(i, i)` means the on-site energy. They are exact (the
  Duhamel integral in the eigenbasis, stable for degenerate levels) and need a real
  symmetric H.
- `J_e dF/dJ_e` is the **relative (differential) sensitivity**. It is not the
  log-sensitivity of O'Neil et al. (IEEE L-CSS 7, 1783, 2023), which also divides by the
  error and is undefined at perfect transfer.
- **At perfect transfer the first order vanishes.** `P = 1` is a maximum, so `dP` (and the
  oracle `dF`) is zero for every perturbation; `df` itself is zero for coupling
  perturbations (chiral symmetry), while on-site energies still turn the phase.
  The leading loss is second order: `expected_drop(H, metric, sigma)` gives
  `E[m(H) - m(H')] = -(sigma^2 / 2) sum_e d^2 m / d eps_e^2` for independent relative
  coupling errors of standard deviation `sigma`. For the 64-site chain at `t = pi` the
  probability loss is `69.3 sigma^2` (a 2000-device Monte Carlo agrees within 1 %), and the
  oracle infidelity a third of that.

## Indexing

Sites are numbered from 0. For the builders:

| Builder | Site numbering |
|---|---|
| `path_graph`, chains | 0 to N-1 along the chain; `couplings[j]` joins j and j+1 |
| `ring_graph` | as a path, plus a bond between N-1 and 0 |
| `grid_graph(lx, ly)` | site `(x, y)` is `x + lx * y`; `jx[x]` joins columns x, x+1 and `jy[y]` rows y, y+1 |
| `balanced_tree(b, d)` | level by level from the root 0; children of k are `b k + 1` to `b k + b` |
| `hypercube_graph(d)` | site k is the bit string of k; bonds join strings that differ in one bit; 0 and `2**d - 1` are opposite corners |
| `from_networkx(G)` | row k is `nodes[k]`, the returned node list (default `list(G)`) |

## Dense and sparse matrices

- Every builder returns a dense `numpy` array by default and a `scipy.sparse.csr_array`
  with `sparse=True`. Functions that modify `H` (`add_barrier`, `add_coupling_noise`) return
  the kind they were given. Use sparse for graphs with thousands of sites: a dense
  100 x 100 grid (10 000 sites) needs 800 MB.
- `evolve(H, psi0, times, backend=...)` accepts either kind and always returns a dense
  `(len(times), N)` array of amplitudes:
  - `"dense"` diagonalizes `H` once; best for small N and many times.
  - `"sparse"` steps `scipy.sparse.linalg.expm_multiply` from `t = 0` through the times in
    the order given (any spacing, repeats or negative times); best for large sparse `H`.
  - `"auto"` (default) uses sparse only for a sparse `H` with more than `SPARSE_CUTOFF`
    sites (1500, from `scripts/bench_backends.py`). A dense `H` is never converted.
- `evolve(..., check=True)` rejects an `H` that is not Hermitian (to a relative `1e-12`) or
  has non-finite entries. NumPy's `eigh` reads only one triangle, so an asymmetric `H` would
  otherwise give wrong results with no error.

## Randomness and disorder

- Every random function takes `rng`: an int seed, a `numpy.random.Generator`, a
  `SeedSequence` or `None` (fresh randomness). Nothing uses NumPy's global random state.
  `bootstrap_ci` and `summary` default to `rng=0`, so their intervals are reproducible.
- `sigma` is always a **standard deviation**, whatever the distribution: `"gaussian"` draws
  `xi ~ N(0, 1)`, `"uniform"` draws `xi` uniformly on `[-sqrt 3, sqrt 3]`. Papers that
  quote uniform errors on `[-eps, eps]` (Zwick et al.) have `sigma = eps / sqrt 3`.
- **Couplings** (`Coupling`): a bond is a non-zero off-diagonal entry. One `xi` is drawn per
  bond, in row-major order of the upper triangle, and mirrored, so `H` stays exactly
  Hermitian and its pattern is unchanged. Relative by default, `J -> J (1 + sigma xi)`;
  `relative=False` gives `J -> J + sigma xi` in the units of `H` (Zwick's absolute model
  with maximum error `J_max eps` is `sigma = J_max eps / sqrt 3`). `add_coupling_noise(H,
  sigma, rng)` is `Coupling(sigma)(H, rng)`; for chains it reproduces the random numbers of
  v0.1.0 exactly.
- **Excluded bonds** (`Coupling(..., exclude=((0, 1), (-2, -1)))`, both chain ends) keep
  their value, but their `xi` is still drawn, so the other bonds get the same errors with or
  without the mask. The same holds for `sigma = 0`: every model always draws its numbers.
- **On-site energies** (`OnSite`): one `xi` per site, absolute by default
  (`E -> E + sigma xi`); `relative=True` gives `E -> E (1 + sigma xi)`.
  `Compose((Coupling(s), OnSite(s, relative=True)))` is the "relative Gaussian error on
  every non-zero entry" model of Khalid et al. (2023).
- **Ensembles** (`run_ensemble`) give device k the k-th child of
  `SeedSequence(seed).spawn(n)`, never `seed + k`. A device therefore does not depend on
  `n` or on the number of worker processes. Using the same seed at every `sigma` (as the
  example sweep does) gives smooth curves, but neighbouring points share their random
  numbers and are not independent evidence.

## Statistics of an ensemble

A fabricated device is one draw, so results are distributions. Every reported number names
the quantity it summarizes (transfer probability here; qubit fidelity with a named phase
convention in later releases).

- **Median and mean** come with percentile-bootstrap intervals (`bootstrap_ci`, 2000
  resamples). **5th percentile:** the worst device in twenty.
- **Yield:** the fraction of devices **strictly above** a threshold, with a Wilson interval
  (`wilson_interval`), which keeps a sensible width at 0 % and 100 % (0 of 10 gives an upper
  end of 0.28). With 100 devices a yield near 50 % is known to about +-10 points, with 1000
  to about +-3.
- **RIM_p** (`rim`, Khalid et al. 2023) is `(mean |1 - F|^p)^(1/p)`; `RIM_1 = 1 - mean` is
  the mean infidelity. The **adjusted RIM**, `RIM_1 - (1 - F_clean)`, removes the clean
  device's own error and measures only the loss caused by disorder (O'Neil et al. 2023).

## Dephasing and loss (open systems)

`evolve_open` evolves the single-excitation density matrix `rho` under

```text
rho' = -i [H, rho] + sum_j gamma_j (P_j rho P_j - {P_j, rho} / 2) - {K, rho} / 2,
P_j = |j><j|,  K = diag(kappa_j).
```

- **Dephasing** `gamma` (the Haken-Strobl model) leaves populations alone and damps the
  coherence between sites i and j at `(gamma_i + gamma_j) / 2`. For qubits with
  pure-dephasing time `T_phi` that coherence involves two qubits, so
  **`gamma = 2 / T_phi`, not `1 / T_phi`**: `T_phi = 20 us` is `gamma = 0.1` per us. Use
  `units.dephasing_rate(t_phi)`.
- **Loss** `kappa = 1 / T1` (`units.loss_rate(t1)`) removes the excitation, so the trace of
  `rho` decays as `exp(-kappa t)` when every site has the same rate.
- Rates are in the inverse time unit of `H` (per us with the units above) and may differ
  per site.
- **Qubit fidelity under noise** also needs the coherence `c_j = <j| rho |vac>` between the
  excitation and the empty chain, which obeys `c' = (-i H - (Gamma + K)/2) c`: dephasing
  damps it at `gamma_j / 2` (`1 / T_phi` for a qubit) and loss at `kappa_j / 2`.
  `vacuum_coherence` evolves it, and `FidelityAtTime(t, phase, dephasing=, loss=)` returns
  `1/2 + g(c_target)/3 + P_target/6`. The tests check this against Kay's exact formula for
  a single dephasing error during transfer (Int. J. Quantum Inf. 8, 641, 2010).
