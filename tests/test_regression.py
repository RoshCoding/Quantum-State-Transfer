from pathlib import Path

import numpy as np

from qst_transfer.analysis import probabilities
from qst_transfer.evolve import evolve, site_state
from qst_transfer.hamiltonian import perfect_chain, uniform_chain

DATA = Path(__file__).parent / "data"
T = np.arange(500) * 0.1


def _check(H, fname):
    ref = np.loadtxt(DATA / fname)
    P = probabilities(evolve(H, site_state(64), T))
    assert np.abs(P - ref).max() < 1e-6

def test_matches_c_perfect():
    _check(perfect_chain(64), "c_perfect.txt")
    
def test_matches_c_uniform():
    _check(uniform_chain(64), "c_uniform.txt")


