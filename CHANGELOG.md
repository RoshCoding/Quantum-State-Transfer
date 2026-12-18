# Changelog

All notable changes to `qst-transfer`. Versions follow the git tags (`v0.1.0`, ...).

## [0.3.0] - 2026-12-18

Seeded disorder ensembles with interval statistics, dephasing and loss, qubit fidelity
with named phase corrections, and exact sensitivity to the couplings.

### Added
- **Disorder models** (`qst_transfer.disorder`): `Coupling` (relative or absolute, Gaussian
  or uniform with `sigma` as the standard deviation, `exclude=` to keep chosen bonds
  clean), `OnSite` (absolute or relative), `Compose`, and `unit_noise`. Models are frozen,
  picklable dataclasses called as `model(H, rng)`.
- **Ensembles** (`qst_transfer.ensemble`): `run_ensemble(H0, disorder, metric, n, seed,
  workers=1)`, where device k uses the k-th child of `SeedSequence(seed)`, and
  `cached_ensemble`, which stores each ensemble in a `.npy` file keyed by its inputs.
- **Statistics** (`qst_transfer.stats`): `bootstrap_ci`, `wilson_interval`, `yield_above`,
  `rim` (RIM_p of Khalid et al. 2023) and `summary`, which returns an `EnsembleSummary`.
- **Metric** `TransferPeak(t_max, dt, source, target)` (`qst_transfer.metrics`).
- **Open systems** (`qst_transfer.open_system`): `evolve_open` with site dephasing and loss,
  `lindblad_generator` and `populations`; `units.dephasing_rate` (`2 / T_phi`) and
  `units.loss_rate` (`1 / T1`).
- `examples/noise_sweep.py` now reads `examples/noise_sweep.toml`, caches its ensembles,
  reports intervals, yield and RIM, and draws `media/noise_sweep.png`.
- **Qubit fidelity** (`qst_transfer.metrics`): `amplitude`, `transfer_probability`,
  `average_fidelity` (Bose's Bloch average with phase mode `None`, a fixed angle, or
  `"oracle"`), `transit_phase`, `refine_peak` and `arrival_window`; metrics
  `ProbabilityAtTime`, `FidelityAtTime` (optionally with dephasing and loss) and
  `FidelityPeak`.
- **Open systems:** `vacuum_coherence`, the coherence with the empty chain that a qubit
  fidelity under dephasing and loss needs.
- **Sensitivity** (`qst_transfer.sensitivity`): `edge_list`, exact per-bond
  `amplitude_gradient`, `probability_gradient` and `fidelity_gradient`, and
  `expected_drop`, the second-order mean loss of any metric under small relative coupling
  disorder.
- `examples/fidelity_sweep.py` (probability against three qubit-fidelity readouts) and
  `examples/zwick_comparison.py` (mean infidelity against `N eps^2`, with the Zwick et al.
  2015 fit), with `media/fidelity_sweep.png` and `media/zwick_comparison.png`.
- `plotting.probability_plot`.

### Changed
- `add_coupling_noise(H, sigma, rng)` is now `Coupling(sigma)(H, rng)`, with the same
  random numbers as before.
- `perfect_chain`, `perfect_couplings` and `uniform_chain` reject a size that is not an
  integer of at least 1 (a float size used to be accepted, and `uniform_chain(0)` failed
  with an unclear NumPy error). `peak_transfer` names the expected shape when `P` is not
  a `(len(times), N)` array.
- The README figure `media/fidelity.png` is now `media/probability.png` (it shows
  probability).
- Ready for PyPI: the README's images and links are absolute URLs (PyPI cannot resolve
  paths inside the repository), and it installs with `pip install qst-transfer`. Metadata
  adds the `Operating System :: OS Independent` classifier and a changelog URL. CI builds
  the sdist as well as the wheel and checks both with `twine check --strict`.
- `CITATION.cff`, so GitHub offers a citation for the repository.
- The README explains `RIM_1` and the adjusted RIM and lists its references: Bose,
  Kay, Zwick et al., Khalid et al. and O'Neil et al. next to Christandl et al.
- The command line has `qst --version`, and rejects a non-finite `--dt`, `--noise` or
  `--barrier-height` with exit code 2 (`--noise nan` used to run without noise; `inf`
  values ended in a traceback).
- Type annotations are checked with mypy in CI. Every builder has an overload for a
  plain `bool` `sparse` argument, so `path_graph(n, sparse=flag)` type-checks.
- `.github/workflows/publish.yml` uploads a release tag to TestPyPI or PyPI with
  trusted publishing. It runs only when started by hand, and checks that the tag is on
  `main` and matches the package version before uploading.

### Deprecated
- `plotting.fidelity_plot`: it always plotted probability. Use `probability_plot`; the old
  name warns and will be removed in 0.4.

### Removed
- The `io` extra (`pyyaml`, `pyarrow`): nothing used it.

## [0.2.0] - 2026-12-17

Transfer on any network, sparse evolution for large systems, and unit conversions.

### Added
- **Graph builders** (`qst_transfer.graphs`, also at top level): `from_edges` (the general
  builder), `path_graph`, `ring_graph`, `grid_graph` (site `(x, y)` is `x + lx * y`),
  `balanced_tree`, `hypercube_graph`, and `from_networkx`, which returns the node order with
  the matrix so labels map to rows. `from_edges` rejects out-of-range endpoints, self-loops,
  pairs listed twice and complex weights.
- **Dense or sparse matrices:** every builder, including `perfect_chain` and
  `uniform_chain`, returns a dense array by default and a `scipy.sparse.csr_array` with
  `sparse=True`.
- **Sparse evolution:** `evolve(H, psi0, times, backend="auto" | "dense" | "sparse")`. The
  sparse backend steps `expm_multiply` between the requested times, so any time grid
  works. `"auto"` uses it for a sparse `H` with more than `SPARSE_CUTOFF = 1500` sites,
  a value measured with `scripts/bench_backends.py`.
- **Hermitian check:** `evolve(..., check=True)` rejects a non-Hermitian or non-finite `H`
  instead of silently reading one triangle.
- **Units** (`qst_transfer.units`): `mhz`, `ghz` (to rad/us, including the `2 pi`), `ns`,
  `to_ns`.
- `perfect_couplings(n, lam)`: the Christandl couplings as an array.
- `ring_reference(n, coupling, t)`: exact probabilities on a ring, from the Bessel
  solution of the infinite line wrapped around the ring.
- `docs/conventions.md`: model, the factor 2 between hopping amplitude and `J (XX + YY)`,
  units, adjacency versus Laplacian, indexing, backends and randomness.
- Tests (40 to 150 in the default suite): exact transfer on rings, the 4-site ring,
  hypercubes, Christandl grids and trees; uniform grids against products of Bessel chains;
  exact ring revivals (n = 3, 4, 6); dense against sparse evolution; Hypothesis property
  tests on random graphs; the time `peak_transfer` reports; and the CLI output time grid.
- CI jobs `reference` (runs the paper-reference tests, `pytest -m deep`) and `wheel`
  (builds the wheel, installs it alone in a fresh environment, checks that it pulls in
  only numpy and scipy, and runs the `qst` command).

### Changed
- `add_coupling_noise` perturbs every bond (every non-zero off-diagonal entry) of any
  graph, dense or sparse, instead of only `(i, i + 1)`. Chains get exactly the same random
  numbers as in 0.1.0, so seeded results are unchanged. A chain bond that is exactly zero
  no longer consumes a random number.
- `add_barrier` and `add_coupling_noise` return the same kind of matrix they are given.
- `evolve` accepts a scalar time, and times in any order, repeated or negative.

### Fixed
- `add_coupling_noise` and `add_barrier` kept the type of an integer matrix, so an integer
  `H` silently received no coupling noise and a dense integer `H` had its barrier height
  truncated (present since 0.1.0). Integer input is now converted to float.

## [0.1.0] - 2026-12-17

First packaged release: the earlier scripts (tag `v1.1`) as an installable, tested package.

### Changed (breaking, from v1.1)
- Distribution `qst-transfer`, import package `qst_transfer` (was `qst`, which would clash
  with the unrelated PyPI package `QST` on case-insensitive filesystems). Run the CLI as
  `qst` or `python -m qst_transfer`.
- `add_coupling_noise(H, sigma, rng=...)` replaces `seed=`; `rng` takes an int, a
  `Generator`, a `SeedSequence` or `None`.
- Python 3.11 or newer (was 3.14 only); core dependencies numpy >= 1.26 and scipy >= 1.12.
- The placeholder `hello()` is removed.

### Added
- Chain builders `uniform_chain`, `perfect_chain`, `add_barrier`, `add_coupling_noise`;
  `evolve`, `site_state`, `probabilities`, `peak_transfer`, `bessel_reference`.
- Optional plotting (`qst-transfer[plot]`), never imported by the core package.
- CLI argument validation (exit code 2 with a message) and the `--n` long form.
- `examples/noise_sweep.py`, a seeded coupling-disorder sweep writing a CSV.
- 40 default tests (norm, perfect transfer, Bessel agreement, agreement with the original
  C code, CLI), property tests of Kay's perfect-transfer conditions, and deep tests
  reproducing Zwick et al. (2011, 2015).
- CI on Python 3.11 to 3.14, a core-only install check and a test at the dependency floors.
