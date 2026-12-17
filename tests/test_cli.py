import re

import numpy as np
import pytest

from qst_transfer.cli import main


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
    ],
)
def test_cli_rejects_invalid_arguments(bad, capsys):
    with pytest.raises(SystemExit) as exc:
        main(bad)
    assert exc.value.code == 2
    assert "must be" in capsys.readouterr().err
