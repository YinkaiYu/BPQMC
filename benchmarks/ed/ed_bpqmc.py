#!/usr/bin/env python3
"""Exact diagonalization reference for BPQMC using QuSpin.

Supports canonical two-flavor (`rank2_product`) and single-flavor (`rank1`)
Bose-Hubbard Hamiltonians on `1d_chain`, `triangular`, and `kagome` lattices:

  H = t * sum_{<ij>} (a_i^+ a_j + b_i^+ b_j + h.c.)
      + U1 * sum_i (n_{a,i} - n_{b,i})^2
      + U2 * sum_i (n_{a,i} + n_{b,i})^2
      + sum_{i, no in {1,3}} s_no * imbalance * (n_{a,i} + n_{b,i})

For `rank1`, only flavor `a` is present with U1 = 0 and H_int = U2 * sum_i n_{a,i}^2.
Ground-state observables use the same per-unit-cell normalizations as BPQMC.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from quspin.basis import boson_basis_1d, tensor_basis
from quspin.operators import hamiltonian


def build_lattice_geometry(lattice_type: str, nlx: int, nly: int) -> dict:
    if lattice_type == "1d_chain":
        if nly != 1:
            raise ValueError("1d_chain requires Nly == 1")
        norb, nbond = 1, 1
        a1 = np.array([1.0, 0.0])
        a2 = np.array([0.0, 1.0])
        b1 = np.array([2.0 * math.pi, 0.0])
        b2 = np.array([0.0, 2.0 * math.pi])
    elif lattice_type == "triangular":
        norb, nbond = 1, 3
        a1 = np.array([1.0, 0.0])
        a2 = np.array([0.5, 0.5 * math.sqrt(3.0)])
        b1 = np.array([2.0 * math.pi, -2.0 * math.pi / math.sqrt(3.0)])
        b2 = np.array([0.0, 4.0 * math.pi / math.sqrt(3.0)])
    elif lattice_type == "kagome":
        norb, nbond = 3, 2
        a1 = np.array([2.0, 0.0])
        a2 = np.array([1.0, math.sqrt(3.0)])
        b1 = np.array([math.pi, -math.pi / math.sqrt(3.0)])
        b2 = np.array([0.0, 2.0 * math.pi / math.sqrt(3.0)])
    else:
        raise ValueError(f"Unsupported lattice_type: {lattice_type}")

    lq = nlx * nly
    ndim = lq * norb

    def cell_idx(ix: int, iy: int) -> int:
        return (iy % nly) * nlx + (ix % nlx)

    def site_idx(cell: int, no: int) -> int:
        return no * lq + cell

    cell_coords = []
    for iy in range(nly):
        for ix in range(nlx):
            cell_coords.append((ix, iy))

    directed_bonds: list[tuple[int, int]] = []
    orbital_of = np.zeros(ndim, dtype=int)
    for no in range(norb):
        for iy in range(nly):
            for ix in range(nlx):
                c = cell_idx(ix, iy)
                ii = site_idx(c, no)
                orbital_of[ii] = no
                if lattice_type == "1d_chain":
                    jj = site_idx(cell_idx(ix + 1, 0), 0)
                    directed_bonds.append((ii, jj))
                elif lattice_type == "triangular":
                    for dx, dy in ((1, 0), (0, 1), (-1, 1)):
                        jj = site_idx(cell_idx(ix + dx, iy + dy), 0)
                        directed_bonds.append((ii, jj))
                else:
                    if no == 0:
                        directed_bonds.append((ii, site_idx(cell_idx(ix, iy + 1), 1)))
                        directed_bonds.append((ii, site_idx(cell_idx(ix - 1, iy + 1), 2)))
                    elif no == 1:
                        directed_bonds.append((ii, site_idx(cell_idx(ix - 1, iy), 2)))
                        directed_bonds.append((ii, site_idx(cell_idx(ix, iy), 0)))
                    else:
                        directed_bonds.append((ii, site_idx(cell_idx(ix, iy), 0)))
                        directed_bonds.append((ii, site_idx(cell_idx(ix, iy), 1)))

    imj_vectors = np.zeros((lq, 2))
    for c, (ix, iy) in enumerate(cell_coords):
        imj_vectors[c] = ix * a1 + iy * a2

    imj_table = np.zeros((lq, lq), dtype=int)
    for i, (ix, iy) in enumerate(cell_coords):
        for j, (jx, jy) in enumerate(cell_coords):
            imjx = (ix - jx) % nlx
            imjy = (iy - jy) % nly
            imj_table[i, j] = cell_idx(imjx, imjy)

    k_points = {"Gamma": np.array([0.0, 0.0])}
    if lattice_type != "1d_chain" and nlx % 3 == 0 and nly % 3 == 0:
        k_points["K"] = (2.0 / 3.0) * b1 + (1.0 / 3.0) * b2
    if nlx % 2 == 0:
        k_points["M"] = 0.5 * b1

    return {
        "lattice_type": lattice_type,
        "norb": norb,
        "nbond": nbond,
        "lq": lq,
        "ndim": ndim,
        "cell_idx": cell_idx,
        "site_idx": site_idx,
        "orbital_of": orbital_of,
        "directed_bonds": directed_bonds,
        "imj_table": imj_table,
        "imj_vectors": imj_vectors,
        "k_points": k_points,
    }


def _fourier_at_k(corr_r: np.ndarray, imj_vectors: np.ndarray, k_vec: np.ndarray) -> float:
    phases = np.exp(1j * (imj_vectors @ k_vec))
    return float(np.real(np.sum(phases * corr_r) / len(corr_r)))


def run_ed(params: dict) -> dict:
    lattice_type = params["lattice_type"]
    trial_type = params.get("trial_type", "rank2_product")
    nlx = int(params["Nlx"])
    nly = int(params["Nly"])
    t_hop = float(params.get("t_hop", 1.0))
    u1 = float(params.get("U1", 0.0))
    u2 = float(params.get("U2", 0.0))
    nbos = int(params["Nbos"])
    imbalance = float(params.get("imbalance", 0.0))
    beta = params.get("Beta")

    geom = build_lattice_geometry(lattice_type, nlx, nly)
    ndim = geom["ndim"]
    lq = geom["lq"]
    norb = geom["norb"]

    b1 = boson_basis_1d(L=ndim, Nb=nbos, sps=nbos + 1)
    hop_list = []
    for ii, jj in geom["directed_bonds"]:
        hop_list.append([t_hop, ii, jj])
        hop_list.append([t_hop, jj, ii])

    imb_list = []
    if norb >= 3 and abs(imbalance) > 1.0e-12:
        for ii in range(ndim):
            if geom["orbital_of"][ii] == 0:
                imb_list.append([-imbalance, ii])
            elif geom["orbital_of"][ii] == 2:
                imb_list.append([imbalance, ii])

    if trial_type == "rank1":
        if abs(u1) > 1.0e-12:
            raise ValueError("rank1 ED is single-flavor and requires U1 == 0")
        static = [["+-", hop_list]]
        if imb_list:
            static.append(["n", imb_list])
        if abs(u2) > 1.0e-12:
            n2_list = [[u2, ii, ii] for ii in range(ndim)]
            static.append(["nn", n2_list])
        ham = hamiltonian(static, [], basis=b1, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)
        kin_op = hamiltonian([["+-", hop_list]], [], basis=b1, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)
        sq_op = hamiltonian([["nn", [[1.0, ii, ii] for ii in range(ndim)]]], [], basis=b1, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)

        if beta is None:
            evals, evecs = ham.eigsh(k=1, which="SA") if b1.Ns > 20 else (lambda m: np.linalg.eigh(m))(ham.toarray())
            e0 = float(evals[0])
            psi0 = evecs[:, 0]

            def expval(op):
                return float(np.real(np.vdot(psi0, op.dot(psi0))))
        else:
            evals, evecs = np.linalg.eigh(ham.toarray())
            shift = evals[0]
            w = np.exp(-float(beta) * (evals - shift))
            w /= np.sum(w)
            e0 = float(np.sum(w * evals))

            def expval(op):
                mat = op.toarray()
                diag = np.einsum("ij,ij->j", evecs.conj(), mat @ evecs)
                return float(np.real(np.sum(w * diag)))

        kin_val = expval(kin_op) / lq
        sq_val = expval(sq_op) / lq
        sf_corr_up = np.zeros(lq, dtype=float)
        for i in range(lq):
            for j in range(lq):
                imj = geom["imj_table"][i, j]
                for no in range(norb):
                    ii = geom["site_idx"](i, no)
                    jj = geom["site_idx"](j, no)
                    op_ij = hamiltonian([["+-", [[1.0, ii, jj]]]], [], basis=b1, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)
                    sf_corr_up[imj] += expval(op_ij) / (norb * lq)

        obs = {
            "energy": e0 / lq,
            "energy_total": e0,
            "kinetic": kin_val,
            "density": float(nbos) / lq,
            "density_up": float(nbos) / lq,
            "density_do": 0.0,
            "doubleOcc": 0.0,
            "squareOcc": sq_val,
            "SF_Gamma": _fourier_at_k(sf_corr_up, geom["imj_vectors"], geom["k_points"]["Gamma"]),
            "PF_Gamma": 0.0,
        }
        if "K" in geom["k_points"]:
            obs["SF_K"] = _fourier_at_k(sf_corr_up, geom["imj_vectors"], geom["k_points"]["K"])
        if "M" in geom["k_points"]:
            obs["SF_M"] = _fourier_at_k(sf_corr_up, geom["imj_vectors"], geom["k_points"]["M"])
        return {"parameters": params, "hilbert_dim": int(b1.Ns), "observables": obs}

    # rank2_product: two flavors (a, b) with Nbos each
    tb = tensor_basis(b1, b1)
    static = [["+-|", hop_list], ["|+-", hop_list]]
    if imb_list:
        static.append(["n|", imb_list])
        static.append(["|n", imb_list])
    u_sum = u1 + u2
    u_cross = 2.0 * (u2 - u1)
    if abs(u_sum) > 1.0e-12:
        n2_list = [[u_sum, ii, ii] for ii in range(ndim)]
        static.append(["nn|", n2_list])
        static.append(["|nn", n2_list])
    if abs(u_cross) > 1.0e-12:
        static.append(["n|n", [[u_cross, ii, ii] for ii in range(ndim)]])

    ham = hamiltonian(static, [], basis=tb, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)
    kin_op = hamiltonian([["+-|", hop_list], ["|+-", hop_list]], [], basis=tb, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)
    dbl_op = hamiltonian([["n|n", [[1.0, ii, ii] for ii in range(ndim)]]], [], basis=tb, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)
    sq_op = hamiltonian(
        [["nn|", [[1.0, ii, ii] for ii in range(ndim)]], ["|nn", [[1.0, ii, ii] for ii in range(ndim)]]],
        [],
        basis=tb,
        dtype=np.float64,
        check_symm=False,
        check_herm=False,
        check_pcon=False,
    )

    if beta is None:
        evals, evecs = ham.eigsh(k=1, which="SA") if tb.Ns > 20 else (lambda m: np.linalg.eigh(m))(ham.toarray())
        e0 = float(evals[0])
        psi0 = evecs[:, 0]

        def expval(op):
            return float(np.real(np.vdot(psi0, op.dot(psi0))))
    else:
        evals, evecs = np.linalg.eigh(ham.toarray())
        shift = evals[0]
        w = np.exp(-float(beta) * (evals - shift))
        w /= np.sum(w)
        e0 = float(np.sum(w * evals))

        def expval(op):
            mat = op.toarray()
            diag = np.einsum("ij,ij->j", evecs.conj(), mat @ evecs)
            return float(np.real(np.sum(w * diag)))

    kin_val = expval(kin_op) / lq
    dbl_val = expval(dbl_op) / lq
    sq_val = expval(sq_op) / lq

    sf_corr = np.zeros(lq, dtype=float)
    pf_corr = np.zeros(lq, dtype=float)
    for i in range(lq):
        for j in range(lq):
            imj = geom["imj_table"][i, j]
            for no in range(norb):
                ii = geom["site_idx"](i, no)
                jj = geom["site_idx"](j, no)
                op_sf = hamiltonian([["+-|", [[1.0, ii, jj]]], ["|+-", [[1.0, ii, jj]]]], [], basis=tb, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)
                op_pf = hamiltonian([["+-|+-", [[1.0, ii, jj, ii, jj]]]], [], basis=tb, dtype=np.float64, check_symm=False, check_herm=False, check_pcon=False)
                sf_corr[imj] += expval(op_sf) / (norb * lq)
                pf_corr[imj] += expval(op_pf) / (norb * lq)

    obs = {
        "energy": e0 / lq,
        "energy_total": e0,
        "kinetic": kin_val,
        "density": 2.0 * float(nbos) / lq,
        "density_up": float(nbos) / lq,
        "density_do": float(nbos) / lq,
        "doubleOcc": dbl_val,
        "squareOcc": sq_val,
        "SF_Gamma": _fourier_at_k(sf_corr, geom["imj_vectors"], geom["k_points"]["Gamma"]),
        "PF_Gamma": _fourier_at_k(pf_corr, geom["imj_vectors"], geom["k_points"]["Gamma"]),
    }
    if "K" in geom["k_points"]:
        obs["SF_K"] = _fourier_at_k(sf_corr, geom["imj_vectors"], geom["k_points"]["K"])
        obs["PF_K"] = _fourier_at_k(pf_corr, geom["imj_vectors"], geom["k_points"]["K"])
    if "M" in geom["k_points"]:
        obs["SF_M"] = _fourier_at_k(sf_corr, geom["imj_vectors"], geom["k_points"]["M"])
        obs["PF_M"] = _fourier_at_k(pf_corr, geom["imj_vectors"], geom["k_points"]["M"])
    return {"parameters": params, "hilbert_dim": int(tb.Ns), "observables": obs}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--params", type=Path, help="JSON file with ED parameters")
    parser.add_argument("--lattice", choices=("1d_chain", "triangular", "kagome"), default="triangular")
    parser.add_argument("--trial-type", choices=("rank2_product", "rank1"), default="rank2_product")
    parser.add_argument("--nlx", type=int, default=3)
    parser.add_argument("--nly", type=int, default=1)
    parser.add_argument("--t-hop", type=float, default=1.0)
    parser.add_argument("--u1", type=float, default=1.0)
    parser.add_argument("--u2", type=float, default=0.0)
    parser.add_argument("--nbos", type=int, default=2)
    parser.add_argument("--imbalance", type=float, default=0.0)
    parser.add_argument("--beta", type=float, default=None)
    parser.add_argument("-o", "--output", type=Path, help="optional JSON output path")
    args = parser.parse_args()

    if args.params is not None:
        params = json.loads(args.params.read_text(encoding="utf-8"))
    else:
        params = {
            "lattice_type": args.lattice,
            "trial_type": args.trial_type,
            "Nlx": args.nlx,
            "Nly": args.nly,
            "t_hop": args.t_hop,
            "U1": args.u1,
            "U2": args.u2,
            "Nbos": args.nbos,
            "imbalance": args.imbalance,
            "Beta": args.beta,
        }

    result = run_ed(params)
    payload = json.dumps(result, indent=2) + "\n"
    if args.output is not None:
        args.output.write_text(payload, encoding="utf-8", newline="\n")
    else:
        print(payload, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
