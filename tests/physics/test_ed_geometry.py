"""Independent dense Fock-basis verification of benchmarks/ed/ed_bpqmc.py."""
from __future__ import annotations

from itertools import product
import unittest

import numpy as np

from benchmarks.ed.ed_bpqmc import run_ed


def dense_two_site_chain(u1: float, u2: float, nbos: int = 2) -> dict:
    # 2-site 1D chain with 1 directed bond per site => HamT = 2t * sigma_x
    dim_1 = nbos + 1
    occ1 = []
    for n0 in range(nbos + 1):
        occ1.append((n0, nbos - n0))
    states = [(a, b) for a in occ1 for b in occ1]
    idx = {s: k for k, s in enumerate(states)}
    dim = len(states)
    ham = np.zeros((dim, dim))
    kin = np.zeros((dim, dim))
    dbl = np.zeros(dim)
    sq = np.zeros(dim)

    for col, (a, b) in enumerate(states):
        a_arr = np.array(a, dtype=float)
        b_arr = np.array(b, dtype=float)
        ham[col, col] = u1 * np.sum((a_arr - b_arr) ** 2) + u2 * np.sum((a_arr + b_arr) ** 2)
        dbl[col] = np.sum(a_arr * b_arr) / 2.0
        sq[col] = np.sum(a_arr**2 + b_arr**2) / 2.0

        # Hopping t=1 along 2 directed bonds (0->1 and 1->0), plus h.c. => factor 2
        for src, dst in ((0, 1), (1, 0)):
            if a[src] > 0:
                na = list(a)
                fac = 2.0 * np.sqrt((na[dst] + 1) * na[src])
                na[dst] += 1
                na[src] -= 1
                row = idx[(tuple(na), b)]
                ham[row, col] += fac
                kin[row, col] += fac
            if b[src] > 0:
                nb = list(b)
                fac = 2.0 * np.sqrt((nb[dst] + 1) * nb[src])
                nb[dst] += 1
                nb[src] -= 1
                row = idx[(a, tuple(nb))]
                ham[row, col] += fac
                kin[row, col] += fac

    evals, evecs = np.linalg.eigh(ham)
    psi0 = evecs[:, 0]
    return {
        "energy": float(evals[0]) / 2.0,
        "kinetic": float(psi0 @ kin @ psi0) / 2.0,
        "doubleOcc": float(np.sum((psi0**2) * dbl)),
        "squareOcc": float(np.sum((psi0**2) * sq)),
    }


class IndependentEDGeometryTests(unittest.TestCase):
    def test_ed_matches_dense_two_site_chain_with_u1_and_u2(self):
        ref = dense_two_site_chain(u1=1.3, u2=-0.25, nbos=2)
        ed = run_ed(
            {
                "lattice_type": "1d_chain",
                "trial_type": "rank2_product",
                "Nlx": 2,
                "Nly": 1,
                "t_hop": 1.0,
                "U1": 1.3,
                "U2": -0.25,
                "Nbos": 2,
            }
        )["observables"]
        for key, val in ref.items():
            with self.subTest(observable=key):
                self.assertAlmostEqual(ed[key], val, places=11)

    def test_ed_rank1_energy_equals_sum_of_kinetic_and_u2_square(self):
        ed = run_ed(
            {
                "lattice_type": "triangular",
                "trial_type": "rank1",
                "Nlx": 2,
                "Nly": 2,
                "t_hop": 1.0,
                "U1": 0.0,
                "U2": -0.3,
                "Nbos": 4,
            }
        )["observables"]
        self.assertAlmostEqual(ed["energy"], ed["kinetic"] - 0.3 * ed["squareOcc"], places=11)
        self.assertAlmostEqual(ed["doubleOcc"], 0.0, places=12)

    def test_ed_kagome_imbalance_breaks_sublattice_symmetry(self):
        ed_sym = run_ed(
            {
                "lattice_type": "kagome",
                "trial_type": "rank2_product",
                "Nlx": 1,
                "Nly": 1,
                "t_hop": 1.0,
                "U1": 1.0,
                "U2": -0.1,
                "Nbos": 2,
                "imbalance": 0.0,
            }
        )["observables"]
        ed_imb = run_ed(
            {
                "lattice_type": "kagome",
                "trial_type": "rank2_product",
                "Nlx": 1,
                "Nly": 1,
                "t_hop": 1.0,
                "U1": 1.0,
                "U2": -0.1,
                "Nbos": 2,
                "imbalance": 0.5,
            }
        )["observables"]
        self.assertLess(ed_imb["energy"], ed_sym["energy"])


if __name__ == "__main__":
    unittest.main()
