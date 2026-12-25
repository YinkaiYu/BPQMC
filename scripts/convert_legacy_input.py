#!/usr/bin/env python3
"""Convert legacy code_BPQMC paramC_sets.txt (and optional confin.txt) to canonical bpqmc.nml.

Legacy-to-canonical mapping:
  - Legacy RU2 >= 0  -> canonical U1 >= 0  ((n_a - n_b)^2)
  - Legacy RU1 <= 0  -> canonical U2 <= 0  ((n_a + n_b)^2)
  - Auxiliary flavor index nf=1 (RU1) and nf=2 (RU2) are swapped consistently:
      shiftWarm(1), shiftWarm(2) -> shiftWarm(2), shiftWarm(1)
      iniBias(1), iniBias(2)     -> iniBias(2), iniBias(1)
      confin.txt phi_list(1/2)   -> phi_list(2/1) when confin is explicit (iseed != 0)
"""
from __future__ import annotations

import argparse
from pathlib import Path
import sys


def _parse_bool(token: str) -> bool:
    cleaned = token.strip().strip(".").lower()
    if cleaned in {"t", "true", "1"}:
        return True
    if cleaned in {"f", "false", "0"}:
        return False
    raise ValueError(f"Invalid Fortran logical token: {token!r}")


def _normalize_lattice(name: str) -> str:
    low = name.strip().strip("'\"").lower()
    aliases = {
        "1d": "1d_chain",
        "chain": "1d_chain",
        "1d-chain": "1d_chain",
        "1d_chain": "1d_chain",
        "tri": "triangular",
        "triangle": "triangular",
        "triangular": "triangular",
        "kag": "kagome",
        "kagome": "kagome",
    }
    if low not in aliases:
        raise ValueError(f"Unsupported legacy lattice name: {name!r}")
    return aliases[low]


def _is_number(token: str) -> bool:
    try:
        float(token.replace("d", "e").replace("D", "E"))
        return True
    except ValueError:
        return False


def _is_bool_token(token: str) -> bool:
    return token.strip().strip(".").lower() in {"t", "true", "f", "false"}


def parse_legacy_param_file(path: Path, lattice_override: str | None = None) -> dict:
    lines = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        stripped = raw.strip()
        if not stripped or stripped.startswith("#") or stripped.startswith("!"):
            continue
        # Stop before trailing human comment block if any (e.g. "RT RU1 RU2 Nbos")
        tokens = stripped.split()
        if not _is_number(tokens[0]) and not _is_bool_token(tokens[0]) and len(lines) > 0:
            break
        lines.append(tokens)

    if len(lines) < 7:
        raise ValueError(f"{path}: expected at least 7 non-empty data lines, got {len(lines)}")

    idx = 0
    detected_lattice = None
    if len(lines[0]) == 1 and not _is_number(lines[0][0]) and not _is_bool_token(lines[0][0]):
        detected_lattice = _normalize_lattice(lines[0][0])
        idx += 1

    # Coupling line: either [RT, RU1, RU2, Nbos] or [RU1, RU2, Nbos] (1d-chain branch)
    coup = lines[idx]
    idx += 1
    if len(coup) == 4:
        t_hop = float(coup[0])
        ru1 = float(coup[1])
        ru2 = float(coup[2])
        nbos = int(float(coup[3]))
    elif len(coup) == 3:
        t_hop = 1.0
        ru1 = float(coup[0])
        ru2 = float(coup[1])
        nbos = int(float(coup[2]))
        if detected_lattice is None and lattice_override is None:
            detected_lattice = "1d_chain"
    else:
        raise ValueError(f"{path}: unexpected coupling line token count: {coup}")

    lat1 = lines[idx]
    idx += 1
    nlx, nly, ltrot, beta = int(lat1[0]), int(lat1[1]), int(lat1[2]), float(lat1[3])

    lat2 = lines[idx]
    idx += 1
    nlx_therm, nly_therm, ltrot_therm = int(lat2[0]), int(lat2[1]), int(lat2[2])

    samp = lines[idx]
    idx += 1
    nwrap, nbin, nsweep, shift_loc = int(samp[0]), int(samp[1]), int(samp[2]), float(samp[3])

    tau_line = lines[idx]
    idx += 1
    is_tau, nthermal = _parse_bool(tau_line[0]), int(tau_line[1])

    warm_line = lines[idx]
    idx += 1
    is_warm = _parse_bool(warm_line[0])
    nwarm = int(warm_line[1])
    shift_warm_legacy = [float(warm_line[2]), float(warm_line[3])]

    # Optional HMC line (detected if first token is a Fortran logical)
    updater = "local"
    hmc = {
        "Nfrog": 10,
        "NfrogJitter": 0,
        "hmc_hybrid_local_sweeps": 0,
        "hmc_dt": 0.05,
        "hmc_mass": 1.0,
        "hmc_block_tau": 0,
        "hmc_block_sites": 0,
    }
    if idx < len(lines) and _is_bool_token(lines[idx][0]):
        hline = lines[idx]
        idx += 1
        is_global = _parse_bool(hline[0])
        updater = "hmc" if is_global else "local"
        if len(hline) >= 2:
            hmc["Nfrog"] = int(hline[1])
        if len(hline) >= 3:
            hmc["hmc_dt"] = float(hline[2])
        if len(hline) >= 4:
            hmc["NfrogJitter"] = int(hline[3])
        if len(hline) >= 5:
            hmc["hmc_mass"] = float(hline[4])
        if len(hline) >= 6:
            hmc["hmc_block_tau"] = int(hline[5])
        if len(hline) >= 7:
            hmc["hmc_block_sites"] = int(hline[6])

    ini_line = lines[idx]
    idx += 1
    ini_type = int(ini_line[0])
    ini_ampl = float(ini_line[1])
    ini_bias_legacy = [float(ini_line[2]), float(ini_line[3])]

    if idx < len(lines) and len(lines[idx]) >= 3 and _is_number(lines[idx][0]):
        ham_line = lines[idx]
        ini_ham = int(ham_line[0])
        ini_twist = float(ham_line[1])
        imbalance = float(ham_line[2])
    else:
        ini_ham = 0
        ini_twist = 0.0
        imbalance = 0.0

    if lattice_override is not None:
        lattice_type = _normalize_lattice(lattice_override)
    elif detected_lattice is not None:
        lattice_type = detected_lattice
    elif nly == 1:
        lattice_type = "1d_chain"
    else:
        lattice_type = "kagome"

    # Canonical U1/U2 mapping: legacy RU2 -> U1, legacy RU1 -> U2
    u1 = ru2
    u2 = ru1
    shift_warm = [shift_warm_legacy[1], shift_warm_legacy[0]]
    ini_bias = [ini_bias_legacy[1], ini_bias_legacy[0]]

    return {
        "lattice_type": lattice_type,
        "updater": updater,
        "t_hop": t_hop,
        "U1": u1,
        "U2": u2,
        "Nbos": nbos,
        "imbalance": imbalance,
        "Nlx": nlx,
        "Nly": nly,
        "Ltrot": ltrot,
        "Beta": beta,
        "NlxTherm": nlx_therm,
        "NlyTherm": nly_therm,
        "LtrotTherm": ltrot_therm,
        "Nwrap": nwrap,
        "Nbin": nbin,
        "Nsweep": nsweep,
        "shiftLoc": shift_loc,
        "is_tau": is_tau,
        "Nthermal": nthermal,
        "is_warm": is_warm,
        "Nwarm": nwarm,
        "shiftWarm": shift_warm,
        "hmc": hmc,
        "iniType": ini_type,
        "iniAmpl": ini_ampl,
        "iniBias": ini_bias,
        "iniHam": ini_ham,
        "iniTwist": ini_twist,
    }


def render_namelist(
    cfg: dict,
    trial_type: str = "rank2_product",
    updater_override: str | None = None,
    allow_sign_problem: bool = False,
) -> str:
    updater = updater_override or cfg["updater"]
    u1 = cfg["U1"]
    u2 = cfg["U2"]
    if not allow_sign_problem:
        if u1 < -1.0e-10:
            raise ValueError(f"Canonical U1 (from legacy RU2) must be >= 0, got {u1}")
        if u2 > 1.0e-10:
            raise ValueError(f"Canonical U2 (from legacy RU1) must be <= 0, got {u2}")
        if trial_type == "rank1" and (abs(u1) > 1.0e-10 or cfg["Nbos"] % 2 != 0):
            raise ValueError("Sign-free rank1 requires U1 = 0 and even Nbos")

    def fbool(val: bool) -> str:
        return ".true." if val else ".false."

    def f64(val: float) -> str:
        s = f"{float(val):.12g}"
        return s.replace("e", "d").replace("E", "d") if ("e" in s or "E" in s) else f"{s}d0"

    hmc = cfg["hmc"]
    return (
        "&bpqmc_meta\n"
        "    schema = 'bpqmc_v1'\n"
        "/\n"
        "&model\n"
        f"    lattice_type = '{cfg['lattice_type']}'\n"
        f"    trial_type = '{trial_type}'\n"
        f"    updater = '{updater}'\n"
        f"    t_hop = {f64(cfg['t_hop'])}\n"
        f"    U1 = {f64(u1)}\n"
        f"    U2 = {f64(u2)}\n"
        f"    Nbos = {cfg['Nbos']}\n"
        f"    imbalance = {f64(cfg['imbalance'])}\n"
        f"    allow_sign_problem = {fbool(allow_sign_problem)}\n"
        "/\n"
        "&lattice\n"
        f"    Nlx = {cfg['Nlx']}\n"
        f"    Nly = {cfg['Nly']}\n"
        f"    Ltrot = {cfg['Ltrot']}\n"
        f"    Beta = {f64(cfg['Beta'])}\n"
        f"    NlxTherm = {cfg['NlxTherm']}\n"
        f"    NlyTherm = {cfg['NlyTherm']}\n"
        f"    LtrotTherm = {cfg['LtrotTherm']}\n"
        "/\n"
        "&sampling\n"
        f"    Nwrap = {cfg['Nwrap']}\n"
        f"    Nbin = {cfg['Nbin']}\n"
        f"    Nsweep = {cfg['Nsweep']}\n"
        f"    shiftLoc = {f64(cfg['shiftLoc'])}\n"
        f"    is_tau = {fbool(cfg['is_tau'])}\n"
        f"    Nthermal = {cfg['Nthermal']}\n"
        f"    is_warm = {fbool(cfg['is_warm'])}\n"
        f"    Nwarm = {cfg['Nwarm']}\n"
        f"    shiftWarm = {f64(cfg['shiftWarm'][0])}, {f64(cfg['shiftWarm'][1])}\n"
        "/\n"
        "&hmc\n"
        f"    Nfrog = {hmc['Nfrog']}\n"
        f"    NfrogJitter = {hmc['NfrogJitter']}\n"
        f"    hmc_hybrid_local_sweeps = {hmc['hmc_hybrid_local_sweeps']}\n"
        f"    hmc_dt = {f64(hmc['hmc_dt'])}\n"
        f"    hmc_mass = {f64(hmc['hmc_mass'])}\n"
        f"    hmc_block_tau = {hmc['hmc_block_tau']}\n"
        f"    hmc_block_sites = {hmc['hmc_block_sites']}\n"
        "/\n"
        "&init\n"
        f"    iniType = {cfg['iniType']}\n"
        f"    iniAmpl = {f64(cfg['iniAmpl'])}\n"
        f"    iniBias = {f64(cfg['iniBias'][0])}, {f64(cfg['iniBias'][1])}\n"
        f"    iniHam = {cfg['iniHam']}\n"
        f"    iniTwist = {f64(cfg['iniTwist'])}\n"
        "/\n"
    )


def convert_confin(src: Path, dst: Path) -> None:
    """Swap nf=1 (legacy RU1 -> canonical U2) and nf=2 (legacy RU2 -> canonical U1) in explicit confin.txt."""
    tokens = src.read_text(encoding="utf-8").split()
    if not tokens:
        raise ValueError(f"{src}: empty confin file")
    seed = int(tokens[0])
    if seed == 0:
        dst.write_text("0\n", encoding="utf-8", newline="\n")
        return
    values = tokens[1:]
    if len(values) % 2 != 0:
        raise ValueError(f"{src}: expected even number of auxiliary-field entries after seed, got {len(values)}")
    out = [str(seed)]
    for i in range(0, len(values), 2):
        # Swap (nf=1, nf=2) -> (nf=2, nf=1)
        out.append(values[i + 1])
        out.append(values[i])
    dst.write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="legacy paramC_sets.txt file")
    parser.add_argument("-o", "--output", type=Path, default=Path("bpqmc.nml"), help="output bpqmc.nml path")
    parser.add_argument("--lattice", choices=("1d_chain", "triangular", "kagome"), help="override inferred lattice_type")
    parser.add_argument("--trial-type", choices=("rank2_product", "rank1"), default="rank2_product")
    parser.add_argument("--updater", choices=("local", "hmc"), help="override updater")
    parser.add_argument("--allow-sign-problem", action="store_true")
    parser.add_argument("--confin", type=Path, help="optional legacy confin.txt to swap nf=1/nf=2")
    parser.add_argument("--confin-out", type=Path, help="output path for converted confin.txt")
    args = parser.parse_args()

    cfg = parse_legacy_param_file(args.input, lattice_override=args.lattice)
    text = render_namelist(
        cfg,
        trial_type=args.trial_type,
        updater_override=args.updater,
        allow_sign_problem=args.allow_sign_problem,
    )
    args.output.write_text(text, encoding="utf-8", newline="\n")
    if args.confin is not None:
        confin_dst = args.confin_out or args.output.with_name("confin.txt")
        convert_confin(args.confin, confin_dst)
    print(
        f"Converted {args.input} -> {args.output} "
        f"(lattice={cfg['lattice_type']}, U1={cfg['U1']}, U2={cfg['U2']}, updater={args.updater or cfg['updater']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
