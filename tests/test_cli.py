import re

import numpy as np
import pytest

from qst_transfer.analysis import probabilities
from qst_transfer.cli import main
from qst_transfer.evolve import evolve, site_state
from qst_transfer.hamiltonian import perfect_chain


def test_cli_perfect_peak(capsys, tmp_path):
    out = tmp_path / "p.txt"
    main(["--chain", "perfect", "--dt", "0.01", "--steps", "400", "-o", str(out)])
    assert "peak" in capsys.readouterr().out
    P = np.loadtxt(out)
    assert P.shape == (400, 64)
    assert P[:, -1].max() > 0.9999


def test_cli_noise_reproducible(tmp_path):
    out1 = tmp_path / "n1.txt"
    out2 = tmp_path / "n2.txt"
    args = ["--chain", "perfect", "--noise", "0.05", "--seed", "7", "--steps", "100"]
    main([*args, "-o", str(out1)])
    main([*args, "-o", str(out2)])
    assert out1.read_text() == out2.read_text()


def test_cli_barrier_lowers_peak(capsys):
    main(["--chain", "perfect", "--dt", "0.01", "--steps", "400"])
    clean_out = capsys.readouterr().out
    main(
        [
            "--chain",
            "perfect",
            "--dt",
            "0.01",
            "--steps",
            "400",
            "--barrier-site",
            "32",
            "--barrier-height",
            "5.0",
        ]
    )
    barrier_out = capsys.readouterr().out
    clean_peak = float(re.search(r"peak .*?=\s*([0-9.]+)", clean_out).group(1))
    barrier_peak = float(re.search(r"peak .*?=\s*([0-9.]+)", barrier_out).group(1))
    assert barrier_peak < clean_peak


def test_cli_output_rows_are_times_k_dt(tmp_path):
    """Row k of the -o file holds the probabilities at t = k * dt, starting from t = 0."""
    out = tmp_path / "p.txt"
    main(
        ["--chain", "perfect", "-n", "8", "--dt", "0.25", "--steps", "5", "--start", "2"]
        + ["-o", str(out)]
    )
    P = np.loadtxt(out)
    assert np.max(np.abs(P[0] - np.eye(8)[2])) < 1e-12  # t = 0: the initial state
    expected = probabilities(evolve(perfect_chain(8), site_state(8, 2), np.arange(5) * 0.25))
    assert np.max(np.abs(P - expected)) < 1e-11  # the file stores 13 significant digits


def test_cli_long_n_flag(capsys):
    main(["--n", "8", "--steps", "10"])
    assert "n=8" in capsys.readouterr().out


@pytest.mark.parametrize(
    "bad",
    [
        ["-n", "1"],
        ["--steps", "0"],
        ["--dt", "0"],
        ["--dt", "-0.1"],
        ["--dt", "nan"],
        ["--start", "64"],
        ["--target", "-65"],
        ["--barrier-site", "100"],
        ["--noise", "-0.1"],
        ["--noise", "nan"],  # used to pass both checks and run without noise
        ["--dt", "inf"],
        ["--barrier-site", "3", "--barrier-height", "inf"],
    ],
)
def test_cli_rejects_invalid_arguments(bad, capsys):
    with pytest.raises(SystemExit) as exc:
        main(bad)
    assert exc.value.code == 2
    assert "must be" in capsys.readouterr().err


def test_cli_version(capsys):
    from qst_transfer import __version__

    with pytest.raises(SystemExit) as exc:
        main(["--version"])
    assert exc.value.code == 0
    assert capsys.readouterr().out.strip() == f"qst {__version__}"
