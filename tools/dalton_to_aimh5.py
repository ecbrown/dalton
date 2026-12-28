#!/usr/bin/env python3
"""Canonical 14-group AIM HDF5 (.aimh5 / .h5, libver v110) converter for DALTON AIM-WFX-3.0 / PGA-WFX-2.0."""

from __future__ import annotations

import argparse
import math
import os
import re
import sys
import tempfile
from typing import Any, Dict, List, Optional, Sequence, Tuple

import h5py
import numpy as np

AIMH5_FORMAT = "aimh5"
AIMH5_FORMAT_NAME = "AIM HDF5"
AIMH5_FORMAT_VERSION = "1.0.0"
AIMH5_UNITS = "hartree_atomic_units"
AIMH5_LIBVER = "v110"
AIMH5_CANONICAL_GROUPS = (
    "geometry",
    "system",
    "basis",
    "orbitals",
    "rdm",
    "fields",
    "multicomponent",
    "integrals",
    "approx_density",
    "aim",
    "metadata",
    "trajectory",
    "response",
    "wfx_passthrough",
)

# Keith Cartesian primitive type mapping for types 1..56 (1-based)
# (s:1, p:2-4, d:5-10, f:11-20, g:21-35, h:36-56)
_KEITH_LXYZ: List[Tuple[int, int, int]] = [
    (0, 0, 0),  # 1: S
    (1, 0, 0), (0, 1, 0), (0, 0, 1),  # 2-4: P
    (2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1),  # 5-10: D
    (3, 0, 0), (0, 3, 0), (0, 0, 3),  # 11-13: F
    (2, 1, 0), (2, 0, 1), (0, 2, 1), (1, 2, 0), (1, 0, 2), (0, 1, 2), (1, 1, 1),  # 14-20
    (4, 0, 0), (0, 4, 0), (0, 0, 4),  # 21-23: G
    (3, 1, 0), (3, 0, 1), (1, 3, 0), (0, 3, 1), (1, 0, 3), (0, 1, 3),
    (2, 2, 0), (2, 0, 2), (0, 2, 2), (2, 1, 1), (1, 2, 1), (1, 1, 2),  # 24-35
    (5, 0, 0), (0, 5, 0), (0, 0, 5),  # 36-38: H
    (4, 1, 0), (4, 0, 1), (1, 4, 0), (0, 4, 1), (1, 0, 4), (0, 1, 4),
    (3, 2, 0), (3, 0, 2), (2, 3, 0), (0, 3, 2), (2, 0, 3), (0, 2, 3),
    (3, 1, 1), (1, 3, 1), (1, 1, 3), (2, 2, 1), (2, 1, 2), (1, 2, 2),  # 39-56
]

_TAG_RE_CACHE: Dict[str, re.Pattern[str]] = {}


ELEMENT_SYMBOLS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr "
    "Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg "
    "Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()


def _tag_pattern(tag: str) -> re.Pattern[str]:
    pat = _TAG_RE_CACHE.get(tag)
    if pat is None:
        esc = re.escape(tag)
        pat = re.compile(rf"<{esc}>\s*(.*?)\s*</{esc}>", re.DOTALL)
        _TAG_RE_CACHE[tag] = pat
    return pat


def _find_tag(text: str, tag: str) -> Optional[str]:
    m = _tag_pattern(tag).search(text)
    return m.group(1) if m else None


def _find_all_tags(text: str, tag: str) -> List[str]:
    return [m.group(1) for m in _tag_pattern(tag).finditer(text)]


def _parse_floats(block: str) -> np.ndarray:
    tokens = block.replace("D", "E").replace("d", "e").split()
    if not tokens:
        return np.zeros((0,), dtype=np.float64)
    return np.asarray([float(tok) for tok in tokens], dtype=np.float64)


def _parse_floats_numeric(block: str) -> np.ndarray:
    """Numbers of a block, skipping any token that is not one (older files carried prose in it)."""
    vals: List[float] = []
    for tok in block.replace("D", "E").replace("d", "e").split():
        try:
            vals.append(float(tok))
        except ValueError:
            continue
    return np.asarray(vals, dtype=np.float64)


def _parse_native_terms(block: Optional[str]) -> Optional[Dict[str, Any]]:
    """<AIM Native Energy Terms>: STATE, IDENTITY, then 'name value' lines."""
    if block is None:
        return None
    state, identity, names, vals = "", "", [], []
    for ln in block.splitlines():
        parts = ln.split(None, 1)
        if len(parts) < 2:
            continue
        if parts[0] == "STATE":
            state = parts[1].strip()
        elif parts[0] == "IDENTITY":
            identity = parts[1].strip()
        else:
            names.append(parts[0])
            vals.append(float(parts[1].split()[0].replace("D", "E")))
    if not names:
        return None
    return {"state": state, "identity": identity, "names": names, "values": np.asarray(vals, dtype=np.float64)}


def _parse_ints(block: str) -> np.ndarray:
    tokens = block.split()
    if not tokens:
        return np.zeros((0,), dtype=np.int32)
    return np.asarray([int(float(tok)) for tok in tokens], dtype=np.int32)


def keith_type_to_lxyz(ptype: int) -> Tuple[int, int, int]:
    if 1 <= ptype <= len(_KEITH_LXYZ):
        return _KEITH_LXYZ[ptype - 1]
    raise ValueError(f"Unsupported Keith primitive type without explicit Lx Ly Lz: {ptype}")


def lxyz_to_keith_type(lx: int, ly: int, lz: int) -> int:
    key = (int(lx), int(ly), int(lz))
    try:
        return _KEITH_LXYZ.index(key) + 1
    except ValueError:
        l_tot = key[0] + key[1] + key[2]
        idx = len(_KEITH_LXYZ) + 1
        for cur_l in range(6, l_tot + 1):
            for i in range(cur_l, -1, -1):
                for j in range(cur_l - i, -1, -1):
                    k = cur_l - i - j
                    if (i, j, k) == key:
                        return idx
                    idx += 1
        raise ValueError(f"Invalid Cartesian exponent triple: {key}")


def _decode_h5_str(val: Any) -> str:
    if isinstance(val, bytes):
        return val.decode("utf-8", errors="replace").rstrip("\x00")
    if isinstance(val, np.bytes_):
        return bytes(val).decode("utf-8", errors="replace").rstrip("\x00")
    if isinstance(val, np.ndarray):
        if val.ndim == 0:
            return _decode_h5_str(val.item())
        if val.size > 0:
            return _decode_h5_str(val.flat[0])
        return ""
    return str(val).rstrip("\x00")


def _put_str_scalar(grp: h5py.Group, name: str, value: str) -> None:
    if name in grp:
        del grp[name]
    raw = value.encode("utf-8") if value else b" "
    grp.create_dataset(name, data=np.bytes_(raw))


def _put_str_array(grp: h5py.Group, name: str, values: Sequence[str], width: Optional[int] = None) -> None:
    if name in grp:
        del grp[name]
    enc = [v.encode("utf-8") for v in values]
    if width is None:
        width = max([len(x) for x in enc] + [1])
    arr = np.asarray(enc, dtype=f"S{width}")
    grp.create_dataset(name, data=arr)


def _put_i32_scalar(grp: h5py.Group, name: str, value: int) -> None:
    if name in grp:
        del grp[name]
    grp.create_dataset(name, data=np.int32(value))


def _put_f64_scalar(grp: h5py.Group, name: str, value: float) -> None:
    if name in grp:
        del grp[name]
    grp.create_dataset(name, data=np.float64(value))


def _set_aimh5_attrs(obj: h5py.Group, producer: str, source_format: str, title: str = "") -> None:
    obj.attrs["format"] = np.bytes_(AIMH5_FORMAT)
    obj.attrs["format_name"] = np.bytes_(AIMH5_FORMAT_NAME)
    obj.attrs["format_version"] = np.bytes_(AIMH5_FORMAT_VERSION)
    obj.attrs["units"] = np.bytes_(AIMH5_UNITS)
    obj.attrs["index_base"] = np.int32(0)
    obj.attrs["hdf5_libver"] = np.bytes_(AIMH5_LIBVER)
    obj.attrs["producer"] = np.bytes_(producer)
    obj.attrs["source_format"] = np.bytes_(source_format)
    if title:
        obj.attrs["title"] = np.bytes_(title)


def _dfact2(n: int) -> float:
    """Double factorial (2n - 1)!! for n >= 0."""
    res = 1.0
    for k in range(1, 2 * n, 2):
        res *= float(k)
    return res


def _gto_overlap_1d(l1: int, l2: int, ax: float, bx: float, alpha: float, beta: float) -> float:
    gamma = alpha + beta
    px = (alpha * ax + beta * bx) / gamma
    pa = px - ax
    pb = px - bx
    total = 0.0
    for i in range(l1 + 1):
        c1 = math.comb(l1, i) * (pa ** (l1 - i))
        for j in range(l2 + 1):
            if (i + j) % 2 != 0:
                continue
            k = (i + j) // 2
            c2 = math.comb(l2, j) * (pb ** (l2 - j))
            total += c1 * c2 * _dfact2(k) / ((2.0 * gamma) ** k)
    return total * math.sqrt(math.pi / gamma)


def _compute_primitive_overlap(
    coords: np.ndarray,
    ctr0: np.ndarray,
    lx: np.ndarray,
    ly: np.ndarray,
    lz: np.ndarray,
    exps: np.ndarray,
) -> np.ndarray:
    """Compute exact unnormalized Cartesian Gaussian primitive overlap matrix S_uv."""
    n = int(exps.size)
    smat = np.zeros((n, n), dtype=np.float64)
    cxyz = coords[ctr0]
    for i in range(n):
        ai = float(exps[i])
        xi, yi, zi = float(cxyz[i, 0]), float(cxyz[i, 1]), float(cxyz[i, 2])
        lxi, lyi, lzi = int(lx[i]), int(ly[i]), int(lz[i])
        for j in range(i, n):
            aj = float(exps[j])
            xj, yj, zj = float(cxyz[j, 0]), float(cxyz[j, 1]), float(cxyz[j, 2])
            dx = xi - xj
            dy = yi - yj
            dz = zi - zj
            r2 = dx * dx + dy * dy + dz * dz
            pref = math.exp(-ai * aj * r2 / (ai + aj))
            sx = _gto_overlap_1d(lxi, int(lx[j]), xi, xj, ai, aj)
            sy = _gto_overlap_1d(lyi, int(ly[j]), yi, yj, ai, aj)
            sz = _gto_overlap_1d(lzi, int(lz[j]), zi, zj, ai, aj)
            val = pref * sx * sy * sz
            smat[i, j] = val
            smat[j, i] = val
    return smat


def _split_multi_molecule_wfx(raw_text: str) -> List[Tuple[str, str]]:
    """Split multi-molecule #mol_id or multi-<Title> WFX text into (slug, text) pairs."""
    mol_blocks = list(re.finditer(r"(?m)^#\s*mol_id\s*[:=]?\s*(\S+)\s*$", raw_text))
    if mol_blocks:
        out: List[Tuple[str, str]] = []
        for idx, match in enumerate(mol_blocks):
            start = match.end()
            end = mol_blocks[idx + 1].start() if idx + 1 < len(mol_blocks) else len(raw_text)
            slug = re.sub(r"[^A-Za-z0-9._-]+", "_", match.group(1).strip()) or f"mol_{idx}"
            out.append((slug, raw_text[start:end].strip()))
        return out

    title_matches = list(_tag_pattern("Title").finditer(raw_text))
    if len(title_matches) > 1:
        out = []
        for idx, match in enumerate(title_matches):
            start = match.start()
            end = title_matches[idx + 1].start() if idx + 1 < len(title_matches) else len(raw_text)
            t = re.sub(r"[^A-Za-z0-9._-]+", "_", match.group(1).strip()) or f"mol_{idx}"
            out.append((f"{idx:03d}_{t[:40]}", raw_text[start:end].strip()))
        return out

    return [("default", raw_text)]


def _parse_wfx_mo_coeffs(block_text: str, n_prim: int) -> Tuple[np.ndarray, Optional[np.ndarray]]:
    """Parse <Molecular Orbital Primitive Coefficients> or <Extended MO Primitive Coefficients>."""
    mo_splits = list(_tag_pattern("MO Number").finditer(block_text))
    if not mo_splits:
        vals = _parse_floats(block_text)
        if vals.size % n_prim != 0:
            raise ValueError("MO primitive coefficient count is not divisible by n_prim")
        return vals.reshape((-1, n_prim)), None

    rows: List[np.ndarray] = []
    for idx, m in enumerate(mo_splits):
        start = m.end()
        end = mo_splits[idx + 1].start() if idx + 1 < len(mo_splits) else len(block_text)
        vec = _parse_floats(block_text[start:end])
        if vec.size != n_prim:
            raise ValueError(
                f"MO #{m.group(1).strip()} has {vec.size} coefficients, expected {n_prim}"
            )
        rows.append(vec)
    return np.vstack(rows), None


def _parse_wfx_text(raw_text: str) -> Dict[str, Any]:
    """Parse DALTON AIM-WFX-3.0 / PGA-WFX-2.0 text into normalized Python/NumPy dictionaries."""
    title = (_find_tag(raw_text, "Title") or "DALTON AIM Wavefunction").strip()
    keywords = (_find_tag(raw_text, "Keywords") or "GTO").strip()
    model = (_find_tag(raw_text, "Model") or "Unknown").strip()
    aim_ver = (_find_tag(raw_text, "AIM Extended WFX Version") or "").strip()
    pga_ver = (_find_tag(raw_text, "PGA Extended WFX Version") or "").strip()
    rel_ham = (_find_tag(raw_text, "Relativistic Hamiltonian") or "").strip()
    ksm = (_find_tag(raw_text, "Kramers Symmetry Mode") or "").strip()

    n_atoms = int(_parse_ints(_find_tag(raw_text, "Number of Nuclei") or "0")[0])
    n_prim = int(_parse_ints(_find_tag(raw_text, "Number of Primitives") or "0")[0])
    n_mo_occ = int(_parse_ints(_find_tag(raw_text, "Number of Occupied Molecular Orbitals") or "0")[0])
    if n_atoms < 1 or n_prim < 1 or n_mo_occ < 1:
        raise ValueError(f"Incomplete WFX header: n_atoms={n_atoms}, n_prim={n_prim}, n_mo_occ={n_mo_occ}")

    n_pert_s = _find_tag(raw_text, "Number of Perturbations")
    n_pert = int(_parse_ints(n_pert_s)[0]) if n_pert_s is not None else 0
    net_charge_s = _find_tag(raw_text, "Net Charge")
    net_charge = float(_parse_floats(net_charge_s)[0]) if net_charge_s is not None else 0.0
    n_elec = float(_parse_floats(_find_tag(raw_text, "Number of Electrons") or "0")[0])
    na_s = _find_tag(raw_text, "Number of Alpha Electrons")
    nb_s = _find_tag(raw_text, "Number of Beta Electrons")
    mult_s = _find_tag(raw_text, "Electronic Spin Multiplicity")

    z_charges = _parse_floats(_find_tag(raw_text, "Nuclear Charges") or "")
    if z_charges.size != n_atoms:
        raise ValueError(f"Expected {n_atoms} Nuclear Charges, got {z_charges.size}")
    at_nums_s = _find_tag(raw_text, "Atomic Numbers")
    if at_nums_s is not None:
        at_nums = _parse_floats(at_nums_s)
    else:
        at_nums = np.rint(z_charges).astype(np.float64)

    coords = _parse_floats(_find_tag(raw_text, "Nuclear Cartesian Coordinates") or "").reshape((n_atoms, 3))
    vel_s = _find_tag(raw_text, "Nuclear Cartesian Velocities")
    velocities = _parse_floats(vel_s).reshape((n_atoms, 3)) if vel_s is not None else None

    ctr1 = _parse_ints(_find_tag(raw_text, "Primitive Centers") or "")
    ptyp = _parse_ints(_find_tag(raw_text, "Primitive Types") or "")
    exps = _parse_floats(_find_tag(raw_text, "Primitive Exponents") or "")
    if ctr1.size != n_prim or ptyp.size != n_prim or exps.size != n_prim:
        raise ValueError("Primitive Centers/Types/Exponents length mismatch")
    ctr0 = (ctr1 - 1).astype(np.int32)

    lxyz_s = _find_tag(raw_text, "Primitive Exponents Lx Ly Lz")
    if lxyz_s is not None:
        lxyz = _parse_ints(lxyz_s).reshape((n_prim, 3))
        lx, ly, lz = lxyz[:, 0].astype(np.int32), lxyz[:, 1].astype(np.int32), lxyz[:, 2].astype(np.int32)
    else:
        triples = [keith_type_to_lxyz(int(t)) for t in ptyp]
        lx = np.asarray([t[0] for t in triples], dtype=np.int32)
        ly = np.asarray([t[1] for t in triples], dtype=np.int32)
        lz = np.asarray([t[2] for t in triples], dtype=np.int32)

    occ = _parse_floats(_find_tag(raw_text, "Molecular Orbital Occupation Numbers") or "")
    ene = _parse_floats(_find_tag(raw_text, "Molecular Orbital Energies") or "")
    spin_s = _find_tag(raw_text, "Molecular Orbital Spin Types") or ""
    spin_lines = [ln.strip() for ln in spin_s.splitlines() if ln.strip()]
    if len(spin_lines) != n_mo_occ:
        spin_lines = ["Alpha and Beta"] * n_mo_occ

    mo_coeffs_re, _ = _parse_wfx_mo_coeffs(_find_tag(raw_text, "Molecular Orbital Primitive Coefficients") or "", n_prim)
    if mo_coeffs_re.shape != (n_mo_occ, n_prim):
        raise ValueError(f"Expected MO coeff shape {(n_mo_occ, n_prim)}, got {mo_coeffs_re.shape}")

    ext_mo_count = 0
    ext_coeffs_re: Optional[np.ndarray] = None
    ext_cnt_s = _find_tag(raw_text, "Extended MO Count")
    ext_blk_s = _find_tag(raw_text, "Extended MO Primitive Coefficients")
    if ext_cnt_s is not None and ext_blk_s is not None:
        ext_mo_count = int(_parse_ints(ext_cnt_s)[0])
        ext_coeffs_re, _ = _parse_wfx_mo_coeffs(ext_blk_s, n_prim)
        if ext_coeffs_re.shape != (ext_mo_count, n_prim):
            raise ValueError(
                f"Expected extended MO coeff shape {(ext_mo_count, n_prim)}, got {ext_coeffs_re.shape}"
            )

    e_tot_s = _find_tag(raw_text, "Energy = T + Vne + Vee + Vnn")
    vir_s = _find_tag(raw_text, "Virial Ratio (-V/T)")
    c_au_s = _find_tag(raw_text, "Speed of Light au")

    # State-specific 1-RDMs
    ss1_blocks: List[Tuple[int, str, np.ndarray]] = []
    ss1_s = _find_tag(raw_text, "State Specific 1-RDMs")
    if ss1_s is not None:
        dim = ext_mo_count if ext_mo_count > 0 else n_mo_occ
        for blk in _find_all_tags(ss1_s, "RDM Block"):
            lines = blk.splitlines()
            hdr = lines[0].split() if lines else []
            st1 = int(hdr[0])
            if st1 < 1:
                raise ValueError(f"State ordinal in <RDM Block> must be >= 1, got {st1}")
            kind = hdr[1] if len(hdr) > 1 else "TOTAL"
            mat = _parse_floats("\n".join(lines[1:])).reshape((dim, dim))
            ss1_blocks.append((st1 - 1, kind, mat))

    # Spin densities of non-singlet SA roots: a Dalton extension section, kept out of <State Specific 1-RDMs>
    spin_blocks: List[Tuple[int, str, np.ndarray]] = []
    sp_s = _find_tag(raw_text, "Dalton State Specific Spin Densities")
    if sp_s is not None:
        dim = ext_mo_count if ext_mo_count > 0 else n_mo_occ
        for blk in _find_all_tags(sp_s, "RDM Block"):
            lines = blk.splitlines()
            hdr = lines[0].split() if lines else []
            st1 = int(hdr[0])
            if st1 < 1:
                raise ValueError(f"State ordinal in <RDM Block> must be >= 1, got {st1}")
            kind = hdr[1] if len(hdr) > 1 else "SPIN_DENSITY"
            mat = _parse_floats("\n".join(lines[1:])).reshape((dim, dim))
            spin_blocks.append((st1 - 1, kind, mat))

    # Active 2-RDMs
    act2_n_act = 0
    act2_indices0 = np.zeros((0,), dtype=np.int32)
    act2_blocks: List[Tuple[int, np.ndarray]] = []
    a2_s = _find_tag(raw_text, "Active 2-RDMs")
    if a2_s is not None:
        first_2blk = a2_s.find("<2RDM Block>")
        hdr_text = a2_s[:first_2blk] if first_2blk >= 0 else a2_s
        hdr_ints = _parse_ints(hdr_text)
        if hdr_ints.size >= 1:
            act2_n_act = int(hdr_ints[0])
            if act2_n_act > 0 and hdr_ints.size >= 1 + act2_n_act:
                act2_indices0 = (hdr_ints[1 : 1 + act2_n_act] - 1).astype(np.int32)
        if act2_n_act > 0:
            n4 = act2_n_act ** 4
            for blk in _find_all_tags(a2_s, "2RDM Block"):
                lines = blk.splitlines()
                st1 = int(lines[0].split()[0])
                if st1 < 1:
                    raise ValueError(f"State ordinal in <2RDM Block> must be >= 1, got {st1}")
                ten = _parse_floats("\n".join(lines[1:])).reshape((n4,))
                act2_blocks.append((st1 - 1, ten))

    # Fields
    efield = np.zeros((3,), dtype=np.float64)
    bfield = np.zeros((3,), dtype=np.float64)
    emf_s = _find_tag(raw_text, "External Electromagnetic Fields")
    if emf_s is not None:
        vals = _parse_floats_numeric(emf_s)
        if vals.size >= 6:
            efield = vals[:3]
            bfield = vals[3:6]
    ef_s = _find_tag(raw_text, "External Electric Field")
    if ef_s is not None:
        vals = _parse_floats(ef_s)
        if vals.size >= 3:
            efield = vals[:3]
    bf_s = _find_tag(raw_text, "External Magnetic Field")
    if bf_s is not None:
        vals = _parse_floats(bf_s)
        if vals.size >= 3:
            bfield = vals[:3]
    gauge_s = _find_tag(raw_text, "Field Gauge Origin")
    vecpot_s = _find_tag(raw_text, "External Vector Potential")
    giao_s = _find_tag(raw_text, "London GIAO Flag")
    freq_s = _find_tag(raw_text, "Linear Response Frequency")

    # 2c KR-SA-GASSCF optional sections (non-4c spinor metadata preserved cleanly)
    qkr_s = _find_tag(raw_text, "Quaternion Kramers Spinor Basis")
    krdm1_s = _find_tag(raw_text, "Kramers State Specific Spinor 1-RDMs")
    krdm2_s = _find_tag(raw_text, "Kramers State Specific Active 2-RDMs")
    gas_s = _find_tag(raw_text, "GAS Subspace Specification")
    krconv_s = _find_tag(raw_text, "KR-SA-GASSCF Convergence")
    ens_s = _find_tag(raw_text, "State Ensemble Metadata")
    trdm_s = _find_tag(raw_text, "Transition 1-RDMs")
    strdm_s = _find_tag(raw_text, "Spin Transition Reduced 1-RDMs")
    lr1_s = _find_tag(raw_text, "Linear Response 1-RDMs")
    si_s = _find_tag(raw_text, "State Interaction Transition Moments")

    is_spinor = bool(qkr_s or ksm or "KRAMERS" in model.upper() or "KR-" in model.upper())
    is_spin_free = (not is_spinor) or ("-SF" in rel_ham.upper()) or ("SPIN-FREE" in rel_ham.upper())

    return {
        "title": title,
        "keywords": keywords,
        "model": model,
        "aim_ver": aim_ver,
        "pga_ver": pga_ver,
        "rel_ham": rel_ham,
        "ksm": ksm,
        "n_atoms": n_atoms,
        "n_prim": n_prim,
        "n_mo_occ": n_mo_occ,
        "n_pert": n_pert,
        "net_charge": net_charge,
        "n_elec": n_elec,
        "na": int(_parse_ints(na_s)[0]) if na_s is not None else None,
        "nb": int(_parse_ints(nb_s)[0]) if nb_s is not None else None,
        "mult": int(_parse_ints(mult_s)[0]) if mult_s is not None else None,
        "atomic_numbers": at_nums,
        "nuclear_charges": z_charges,
        "coordinates_bohr": coords,
        "nuclear_velocities_au": velocities,
        "ctr0": ctr0,
        "ptyp": ptyp,
        "lx": lx,
        "ly": ly,
        "lz": lz,
        "exps": exps,
        "occ": occ,
        "ene": ene,
        "spin_types": spin_lines,
        "mo_coeffs_re": mo_coeffs_re,
        "ext_mo_count": ext_mo_count,
        "ext_coeffs_re": ext_coeffs_re,
        "e_tot": float(_parse_floats(e_tot_s)[0]) if e_tot_s is not None else None,
        "virial": float(_parse_floats(vir_s)[0]) if vir_s is not None else None,
        "c_au": float(_parse_floats(c_au_s)[0]) if c_au_s is not None else 137.035999084,
        "native_terms": _parse_native_terms(_find_tag(raw_text, "AIM Native Energy Terms")),
        "native_operator_txt": (_find_tag(raw_text, "Dalton One-Electron Operator")
                                or _find_tag(raw_text, "AIM One-Electron Operator")),
        "native_environment_txt": _find_tag(raw_text, "AIM Native Environment"),
        "correlated_metadata_txt": _find_tag(raw_text, "AIM Correlated Energy Metadata"),
        "field_sign_convention": _find_tag(raw_text, "AIM External Field Sign Convention"),
        "field_gradient": (_parse_floats_numeric(_find_tag(raw_text, "AIM External Field Gradient"))
                           if _find_tag(raw_text, "AIM External Field Gradient") is not None else None),
        "pair_density_unavailable": 1 if _find_tag(raw_text, "AIM Pair Density Unavailable") is not None else 0,
        "no_exchange": 1 if _find_tag(raw_text, "AIM No Exchange") is not None else 0,
        "ss1_blocks": ss1_blocks,
        "spin_blocks": spin_blocks,
        "act2_n_act": act2_n_act,
        "act2_indices0": act2_indices0,
        "act2_blocks": act2_blocks,
        "efield": efield,
        "bfield": bfield,
        "has_ext_field": bool(emf_s or ef_s or bf_s),
        "gauge_origin": _parse_floats(gauge_s)[:3] if gauge_s is not None else None,
        "vector_potential": _parse_floats(vecpot_s)[:3] if vecpot_s is not None else None,
        "london_giao": int(_parse_ints(giao_s)[0]) if giao_s is not None else None,
        "lr_frequencies": _parse_floats(freq_s) if freq_s is not None else None,
        "is_spinor": 1 if is_spinor else 0,
        "is_spin_free": 1 if is_spin_free else 0,
        "qkr_wfx": qkr_s,
        "krdm1_wfx": krdm1_s,
        "krdm2_wfx": krdm2_s,
        "gas_wfx": gas_s,
        "krconv_wfx": krconv_s,
        "ens_wfx": ens_s,
        "trdm_wfx": trdm_s,
        "strdm_wfx": strdm_s,
        "lr1_wfx": lr1_s,
        "si_wfx": si_s,
        "raw_text": raw_text,
    }


def _populate_mol_group(mol_root: h5py.Group, parsed: Dict[str, Any], compute_overlap: bool = True) -> None:
    source_fmt = "AIM-WFX-3.0" if parsed["aim_ver"] else ("PGA-WFX-2.0" if parsed["pga_ver"] else "WFX")
    _set_aimh5_attrs(mol_root, producer="DALTON", source_format=source_fmt, title=parsed["title"])

    groups = {name: mol_root.create_group(name) for name in AIMH5_CANONICAL_GROUPS}

    # 1. geometry
    gg = groups["geometry"]
    _put_i32_scalar(gg, "n_atoms", parsed["n_atoms"])
    gg.create_dataset("atomic_numbers", data=parsed["atomic_numbers"])
    gg.create_dataset("nuclear_charges", data=parsed["nuclear_charges"])
    gg.create_dataset("coordinates_bohr", data=parsed["coordinates_bohr"])
    if parsed["nuclear_velocities_au"] is not None:
        gg.create_dataset("nuclear_velocities_au", data=parsed["nuclear_velocities_au"])

    # 2. system
    gs = groups["system"]
    _put_str_scalar(gs, "title", parsed["title"])
    _put_str_scalar(gs, "keywords", parsed["keywords"])
    _put_str_scalar(gs, "model", parsed["model"])
    _put_f64_scalar(gs, "net_charge", parsed["net_charge"])
    _put_f64_scalar(gs, "n_electrons", parsed["n_elec"])
    _put_i32_scalar(gs, "is_four_component", 0)
    _put_i32_scalar(gs, "is_spinor", parsed["is_spinor"])
    _put_i32_scalar(gs, "is_spin_free", parsed["is_spin_free"])
    _put_f64_scalar(gs, "c_au", parsed["c_au"])
    _put_i32_scalar(gs, "pair_density_unavailable", parsed["pair_density_unavailable"])
    _put_i32_scalar(gs, "no_exchange", parsed["no_exchange"])
    _put_i32_scalar(gs, "n_perturbations", parsed["n_pert"])
    if parsed["e_tot"] is not None:
        _put_f64_scalar(gs, "energy_hartree", parsed["e_tot"])
    if parsed["virial"] is not None:
        _put_f64_scalar(gs, "virial_ratio", parsed["virial"])
    if parsed["na"] is not None:
        _put_i32_scalar(gs, "n_alpha_electrons", parsed["na"])
    if parsed["nb"] is not None:
        _put_i32_scalar(gs, "n_beta_electrons", parsed["nb"])
    if parsed["mult"] is not None:
        _put_i32_scalar(gs, "multiplicity", parsed["mult"])
    if parsed["aim_ver"]:
        _put_str_scalar(gs, "aim_extended_wfx_version", parsed["aim_ver"])
    if parsed["pga_ver"]:
        _put_str_scalar(gs, "pga_extended_wfx_version", parsed["pga_ver"])
    if parsed["rel_ham"]:
        _put_str_scalar(gs, "relativistic_hamiltonian", parsed["rel_ham"])
    if parsed["ksm"]:
        _put_str_scalar(gs, "kramers_symmetry_mode", parsed["ksm"])
    # Native energy decomposition (same datasets as the DIRAC export): /system/native_energy_terms
    nt = parsed["native_terms"]
    if nt is not None:
        gnt = gs.create_group("native_energy_terms")
        _put_str_scalar(gnt, "state", nt["state"])
        _put_str_scalar(gnt, "identity", nt["identity"])
        gnt.create_dataset("names", data=np.array([n.encode() for n in nt["names"]], dtype="S32"))
        gnt.create_dataset("values_hartree", data=nt["values"])
    if parsed["native_operator_txt"] is not None:
        _put_str_scalar(gs, "native_one_electron_operator", parsed["native_operator_txt"].strip())
    if parsed["native_environment_txt"] is not None:
        _put_str_scalar(gs, "native_environment", parsed["native_environment_txt"].strip())
    if parsed["correlated_metadata_txt"] is not None:
        _put_str_scalar(gs, "correlated_energy_metadata", parsed["correlated_metadata_txt"].strip())
    if parsed["field_sign_convention"] is not None:
        _put_str_scalar(gs, "external_field_sign_convention", parsed["field_sign_convention"].strip())

    # 3. basis -> /basis/electronic_scalar/unrolled_primitives
    gb = groups["basis"]
    gsec = gb.create_group("electronic_scalar")
    gunr = gsec.create_group("unrolled_primitives")
    _put_i32_scalar(gunr, "n_primitives", parsed["n_prim"])
    gunr.create_dataset("center_index", data=parsed["ctr0"])
    gunr.create_dataset("lx", data=parsed["lx"])
    gunr.create_dataset("ly", data=parsed["ly"])
    gunr.create_dataset("lz", data=parsed["lz"])
    gunr.create_dataset("exponents", data=parsed["exps"])

    # 4. orbitals
    go = groups["orbitals"]
    _put_i32_scalar(go, "mo_count", parsed["n_mo_occ"])
    go.create_dataset("occupations", data=parsed["occ"])
    go.create_dataset("energies_hartree", data=parsed["ene"])
    _put_str_array(go, "spin_types", parsed["spin_types"], width=16)
    go.create_dataset("prim_coeffs_re", data=parsed["mo_coeffs_re"])
    if parsed["ext_mo_count"] > 0 and parsed["ext_coeffs_re"] is not None:
        _put_i32_scalar(go, "extended_mo_count", parsed["ext_mo_count"])
        go.create_dataset("extended_prim_coeffs_re", data=parsed["ext_coeffs_re"])
    if parsed["qkr_wfx"] is not None:
        raw_qkr = np.frombuffer(parsed["qkr_wfx"].encode("utf-8"), dtype=np.uint8)
        go.create_dataset("kramers_spinor_basis_wfx", data=raw_qkr)

    # 5. rdm
    gr = groups["rdm"]
    if parsed["ss1_blocks"]:
        gss = gr.create_group("state_specific_1rdm")
        nblk = len(parsed["ss1_blocks"])
        dim = int(parsed["ss1_blocks"][0][2].shape[0])
        _put_i32_scalar(gss, "block_count", nblk)
        _put_i32_scalar(gss, "dimension", dim)
        gss.create_dataset("state_index", data=np.asarray([b[0] for b in parsed["ss1_blocks"]], dtype=np.int32))
        _put_str_array(gss, "kind", [b[1] for b in parsed["ss1_blocks"]], width=32)
        gss.create_dataset("matrices", data=np.stack([b[2] for b in parsed["ss1_blocks"]], axis=0))

    if parsed["spin_blocks"]:
        gsp = gr.create_group("dalton_spin_density_1rdm")
        _put_i32_scalar(gsp, "block_count", len(parsed["spin_blocks"]))
        _put_i32_scalar(gsp, "dimension", int(parsed["spin_blocks"][0][2].shape[0]))
        gsp.create_dataset("state_index", data=np.asarray([b[0] for b in parsed["spin_blocks"]], dtype=np.int32))
        _put_str_array(gsp, "kind", [b[1] for b in parsed["spin_blocks"]], width=32)
        gsp.create_dataset("matrices", data=np.stack([b[2] for b in parsed["spin_blocks"]], axis=0))

    if parsed["act2_n_act"] > 0 or parsed["act2_blocks"]:
        ga2 = gr.create_group("active_2rdm")
        _put_i32_scalar(ga2, "n_active", parsed["act2_n_act"])
        if parsed["act2_indices0"].size > 0:
            ga2.create_dataset("active_mo_indices", data=parsed["act2_indices0"])
        _put_i32_scalar(ga2, "block_count", len(parsed["act2_blocks"]))
        if parsed["act2_blocks"]:
            ga2.create_dataset("state_index", data=np.asarray([b[0] for b in parsed["act2_blocks"]], dtype=np.int32))
            ga2.create_dataset("tensors", data=np.stack([b[1] for b in parsed["act2_blocks"]], axis=0))

    optional_rdm_wfx = (
        ("kramers_1rdm_wfx", parsed["krdm1_wfx"]),
        ("kramers_active_2rdm_wfx", parsed["krdm2_wfx"]),
        ("gas_subspace_wfx", parsed["gas_wfx"]),
        ("kr_sa_gasscf_convergence_wfx", parsed["krconv_wfx"]),
        ("state_ensemble_wfx", parsed["ens_wfx"]),
        ("transition_1rdm_wfx", parsed["trdm_wfx"]),
        ("spin_transition_we_1rdm_wfx", parsed["strdm_wfx"]),
        ("state_interaction_wfx", parsed["si_wfx"]),
    )
    for ds_name, txt in optional_rdm_wfx:
        if txt:
            gr.create_dataset(ds_name, data=np.frombuffer(txt.encode("utf-8"), dtype=np.uint8))

    # 6. fields
    gf = groups["fields"]
    _put_i32_scalar(gf, "has_ext_field_frame", 1 if parsed["has_ext_field"] else 0)
    gf.create_dataset("ext_efield_au", data=parsed["efield"])
    gf.create_dataset("ext_bfield_au", data=parsed["bfield"])
    if parsed["gauge_origin"] is not None:
        gf.create_dataset("gauge_origin_bohr", data=parsed["gauge_origin"])
    if parsed["vector_potential"] is not None:
        gf.create_dataset("vector_potential_au", data=parsed["vector_potential"])
    if parsed["london_giao"] is not None:
        _put_i32_scalar(gf, "london_giao", parsed["london_giao"])

    # 7. multicomponent (empty canonical group unless populated)
    _put_i32_scalar(groups["multicomponent"], "n_species", 0)

    # 8. integrals
    gi = groups["integrals"]
    if compute_overlap and parsed["n_prim"] <= 2000:
        ovlp = _compute_primitive_overlap(
            parsed["coordinates_bohr"],
            parsed["ctr0"],
            parsed["lx"],
            parsed["ly"],
            parsed["lz"],
            parsed["exps"],
        )
        _put_i32_scalar(gi, "has_integrals", 1)
        gi.create_dataset("overlap", data=ovlp)
    else:
        _put_i32_scalar(gi, "has_integrals", 0)

    # 9. approx_density
    groups["approx_density"].attrs["present"] = np.int32(0)

    # 10. aim
    gaim = groups["aim"]
    _put_str_scalar(gaim, "status", "pending")
    _put_i32_scalar(gaim, "has_topology", 0)
    _put_i32_scalar(gaim, "has_basins", 0)
    _put_i32_scalar(gaim, "has_bie", 0)

    # 11. metadata
    gmeta = groups["metadata"]
    _put_str_scalar(gmeta, "producer", "DALTON")
    _put_str_scalar(gmeta, "format_version", AIMH5_FORMAT_VERSION)
    src_tag = parsed["aim_ver"] or parsed["pga_ver"] or "WFX"
    _put_str_scalar(gmeta, "wfx_source_tag", src_tag)

    # 12. trajectory (canonical group placeholder)
    _put_i32_scalar(groups["trajectory"], "n_frames", 0)

    # 13. response
    gresp = groups["response"]
    if parsed["lr_frequencies"] is not None:
        gresp.create_dataset("frequencies_au", data=parsed["lr_frequencies"])
    if parsed["lr1_wfx"]:
        gresp.create_dataset("linear_response_1rdm_wfx", data=np.frombuffer(parsed["lr1_wfx"].encode("utf-8"), dtype=np.uint8))

    # 14. wfx_passthrough
    gpass = groups["wfx_passthrough"]
    raw_bytes = parsed["raw_text"].encode("utf-8")
    gpass.create_dataset("raw_wfx_text", data=np.frombuffer(raw_bytes, dtype=np.uint8))


def write_aimh5_from_wfx(wfx_path: str, aimh5_path: str, compute_overlap: bool = True) -> str:
    """Convert a DALTON AIM-WFX-3.0 / PGA-WFX-2.0 file to canonical 14-group AIM HDF5 (v110)."""
    with open(wfx_path, "r", encoding="utf-8", errors="replace") as fh:
        raw_text = fh.read()
    mols = _split_multi_molecule_wfx(raw_text)
    out_dir = os.path.dirname(os.path.abspath(aimh5_path)) or "."
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp_path = tempfile.mkstemp(prefix=".dalton_aimh5_", suffix=".h5", dir=out_dir)
    os.close(fd)
    try:
        with h5py.File(tmp_path, "w", libver=(AIMH5_LIBVER, AIMH5_LIBVER)) as hf:
            if len(mols) == 1:
                parsed = _parse_wfx_text(mols[0][1])
                _populate_mol_group(hf, parsed, compute_overlap=compute_overlap)
            else:
                _set_aimh5_attrs(hf, producer="DALTON", source_format="AIM-WFX-3.0")
                gmols = hf.create_group("molecules")
                for slug, sub_txt in mols:
                    parsed = _parse_wfx_text(sub_txt)
                    mgrp = gmols.create_group(slug)
                    _populate_mol_group(mgrp, parsed, compute_overlap=compute_overlap)
        os.replace(tmp_path, aimh5_path)
    finally:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
    return aimh5_path


def _format_reals(arr: np.ndarray, per_line: int = 5) -> str:
    flat = np.asarray(arr, dtype=np.float64).ravel()
    lines: List[str] = []
    for i in range(0, flat.size, per_line):
        chunk = flat[i : i + per_line]
        lines.append(" " + " ".join(f"{val:.16E}" for val in chunk))
    return "\n".join(lines) + ("\n" if lines else "")


def _format_ints(arr: np.ndarray, per_line: int = 10) -> str:
    flat = np.asarray(arr, dtype=np.int64).ravel()
    lines: List[str] = []
    for i in range(0, flat.size, per_line):
        chunk = flat[i : i + per_line]
        lines.append(" " + " ".join(f"{int(val)}" for val in chunk))
    return "\n".join(lines) + ("\n" if lines else "")


def _emit_wfx_from_mol_group(root: h5py.Group) -> str:
    idx_base = int(root.attrs.get("index_base", 0))
    idx_shift = 1 - idx_base

    gg = root["geometry"]
    gs = root["system"]
    gunr = root["basis"]["electronic_scalar"]["unrolled_primitives"]
    go = root["orbitals"]
    gr = root["rdm"]
    gf = root["fields"]

    title = _decode_h5_str(gs["title"][()])
    keywords = _decode_h5_str(gs["keywords"][()])
    model = _decode_h5_str(gs["model"][()])
    n_atoms = int(gg["n_atoms"][()])
    n_prim = int(gunr["n_primitives"][()])
    n_mo_occ = int(go["mo_count"][()])
    n_pert = int(gs["n_perturbations"][()]) if "n_perturbations" in gs else 0
    net_chg = float(gs["net_charge"][()])
    n_elec = float(gs["n_electrons"][()])

    z_chg = np.asarray(gg["nuclear_charges"][:], dtype=np.float64)
    at_num = np.asarray(gg["atomic_numbers"][:], dtype=np.float64) if "atomic_numbers" in gg else np.rint(z_chg)
    coords = np.asarray(gg["coordinates_bohr"][:], dtype=np.float64)
    ctr1 = np.asarray(gunr["center_index"][:], dtype=np.int64) + idx_shift
    lx = np.asarray(gunr["lx"][:], dtype=np.int64)
    ly = np.asarray(gunr["ly"][:], dtype=np.int64)
    lz = np.asarray(gunr["lz"][:], dtype=np.int64)
    exps = np.asarray(gunr["exponents"][:], dtype=np.float64)
    ptyp = np.asarray([lxyz_to_keith_type(int(lx[i]), int(ly[i]), int(lz[i])) for i in range(n_prim)], dtype=np.int64)

    occ = np.asarray(go["occupations"][:], dtype=np.float64)
    ene = np.asarray(go["energies_hartree"][:], dtype=np.float64)
    spin_types = [_decode_h5_str(s) for s in go["spin_types"][:]] if "spin_types" in go else ["Alpha and Beta"] * n_mo_occ
    c_re = np.asarray(go["prim_coeffs_re"][:], dtype=np.float64)

    out: List[str] = []
    out.append(f"<Title>\n {title}\n</Title>\n")
    out.append(f"<Keywords>\n {keywords}\n</Keywords>\n")
    out.append(f"<Number of Nuclei>\n {n_atoms}\n</Number of Nuclei>\n")
    out.append(f"<Number of Primitives>\n {n_prim}\n</Number of Primitives>\n")
    out.append(f"<Number of Occupied Molecular Orbitals>\n {n_mo_occ}\n</Number of Occupied Molecular Orbitals>\n")
    out.append(f"<Number of Perturbations>\n {n_pert}\n</Number of Perturbations>\n")
    out.append(f"<Net Charge>\n {net_chg:.16E}\n</Net Charge>\n")
    if abs(n_elec - round(n_elec)) < 1e-8:
        out.append(f"<Number of Electrons>\n {int(round(n_elec))}\n</Number of Electrons>\n")
    else:
        out.append(f"<Number of Electrons>\n {n_elec:.12f}\n</Number of Electrons>\n")
    if "n_alpha_electrons" in gs:
        out.append(f"<Number of Alpha Electrons>\n {int(gs['n_alpha_electrons'][()])}\n</Number of Alpha Electrons>\n")
    if "n_beta_electrons" in gs:
        out.append(f"<Number of Beta Electrons>\n {int(gs['n_beta_electrons'][()])}\n</Number of Beta Electrons>\n")
    if "multiplicity" in gs:
        out.append(f"<Electronic Spin Multiplicity>\n {int(gs['multiplicity'][()])}\n</Electronic Spin Multiplicity>\n")
    out.append(f"<Model>\n {model}\n</Model>\n")

    z_int = [int(round(v)) for v in at_num]
    if all(1 <= z <= len(ELEMENT_SYMBOLS) for z in z_int):  # critic2 and Multiwfn require the names
        out.append("<Nuclear Names>\n" + "".join(f" {ELEMENT_SYMBOLS[z - 1]}{a + 1}\n" for a, z in enumerate(z_int)) + "</Nuclear Names>\n")
    out.append("<Atomic Numbers>\n" + "\n".join(f" {int(round(v))}" for v in at_num) + "\n</Atomic Numbers>\n")
    out.append("<Nuclear Charges>\n" + _format_reals(z_chg, 1) + "</Nuclear Charges>\n")
    out.append("<Nuclear Cartesian Coordinates>\n")
    for a in range(n_atoms):
        out.append(f" {coords[a, 0]:.16E} {coords[a, 1]:.16E} {coords[a, 2]:.16E}\n")
    out.append("</Nuclear Cartesian Coordinates>\n")

    out.append("<Primitive Centers>\n" + _format_ints(ctr1, 10) + "</Primitive Centers>\n")
    out.append("<Primitive Types>\n" + _format_ints(ptyp, 10) + "</Primitive Types>\n")
    if np.any(ptyp > 56):
        lmat = np.column_stack([lx, ly, lz])
        out.append("<Primitive Exponents Lx Ly Lz>\n" + _format_ints(lmat, 12) + "</Primitive Exponents Lx Ly Lz>\n")
    out.append("<Primitive Exponents>\n" + _format_reals(exps, 5) + "</Primitive Exponents>\n")

    out.append("<Molecular Orbital Occupation Numbers>\n" + _format_reals(occ, 5) + "</Molecular Orbital Occupation Numbers>\n")
    out.append("<Molecular Orbital Energies>\n" + _format_reals(ene, 5) + "</Molecular Orbital Energies>\n")
    out.append("<Molecular Orbital Spin Types>\n" + "\n".join(f" {s}" for s in spin_types) + "\n</Molecular Orbital Spin Types>\n")
    out.append("<Molecular Orbital Primitive Coefficients>\n")
    for im in range(n_mo_occ):
        out.append(f"<MO Number>\n {im + 1}\n</MO Number>\n")
        out.append(_format_reals(c_re[im], 5))
    out.append("</Molecular Orbital Primitive Coefficients>\n")

    if "energy_hartree" in gs:
        out.append(f"<Energy = T + Vne + Vee + Vnn>\n {float(gs['energy_hartree'][()]):.16E}\n</Energy = T + Vne + Vee + Vnn>\n")
    if "virial_ratio" in gs:
        out.append(f"<Virial Ratio (-V/T)>\n {float(gs['virial_ratio'][()]):.16E}\n</Virial Ratio (-V/T)>\n")
    if "aim_extended_wfx_version" in gs:
        out.append(f"<AIM Extended WFX Version>\n {_decode_h5_str(gs['aim_extended_wfx_version'][()])}\n</AIM Extended WFX Version>\n")
    if "pga_extended_wfx_version" in gs:
        out.append(f"<PGA Extended WFX Version>\n {_decode_h5_str(gs['pga_extended_wfx_version'][()])}\n</PGA Extended WFX Version>\n")
    if "relativistic_hamiltonian" in gs:
        out.append(f"<Relativistic Hamiltonian>\n {_decode_h5_str(gs['relativistic_hamiltonian'][()])}\n</Relativistic Hamiltonian>\n")
    if "kramers_symmetry_mode" in gs:
        out.append(f"<Kramers Symmetry Mode>\n {_decode_h5_str(gs['kramers_symmetry_mode'][()])}\n</Kramers Symmetry Mode>\n")
    if "c_au" in gs:
        out.append(f"<Speed of Light au>\n {float(gs['c_au'][()]):.16E}\n</Speed of Light au>\n")

    if "extended_mo_count" in go and "extended_prim_coeffs_re" in go:
        n_ext = int(go["extended_mo_count"][()])
        ec = np.asarray(go["extended_prim_coeffs_re"][:], dtype=np.float64)
        out.append(f"<Extended MO Count>\n {n_ext}\n</Extended MO Count>\n")
        out.append("<Extended MO Primitive Coefficients>\n")
        for im in range(n_ext):
            out.append(f"<MO Number>\n {im + 1}\n</MO Number>\n")
            out.append(_format_reals(ec[im], 5))
        out.append("</Extended MO Primitive Coefficients>\n")

    if "state_specific_1rdm" in gr:
        gss = gr["state_specific_1rdm"]
        nblk = int(gss["block_count"][()])
        st_idx = np.asarray(gss["state_index"][:], dtype=np.int64)
        kinds = [_decode_h5_str(k) for k in gss["kind"][:]]
        mats = np.asarray(gss["matrices"][:], dtype=np.float64)
        out.append("<State Specific 1-RDMs>\n")
        for b in range(nblk):
            out.append(f"<RDM Block>\n {int(st_idx[b] + idx_shift)} {kinds[b]}\n")
            out.append(_format_reals(mats[b], 5))
            out.append("</RDM Block>\n")
        out.append("</State Specific 1-RDMs>\n")

    if "dalton_spin_density_1rdm" in gr:
        gsp = gr["dalton_spin_density_1rdm"]
        nsp = int(gsp["block_count"][()])
        sp_idx = np.asarray(gsp["state_index"][:], dtype=np.int64)
        sp_kinds = [_decode_h5_str(k) for k in gsp["kind"][:]]
        sp_mats = np.asarray(gsp["matrices"][:], dtype=np.float64)
        out.append("<Dalton State Specific Spin Densities>\n")
        for b in range(nsp):
            out.append(f"<RDM Block>\n {int(sp_idx[b] + idx_shift)} {sp_kinds[b]}\n")
            out.append(_format_reals(sp_mats[b], 5))
            out.append("</RDM Block>\n")
        out.append("</Dalton State Specific Spin Densities>\n")

    if "active_2rdm" in gr:
        ga2 = gr["active_2rdm"]
        n_act = int(ga2["n_active"][()])
        out.append(f"<Active 2-RDMs>\n {n_act}\n")
        if n_act > 0 and "active_mo_indices" in ga2:
            aidx = np.asarray(ga2["active_mo_indices"][:], dtype=np.int64) + idx_shift
            out.append(_format_ints(aidx, 10))
        if int(ga2["block_count"][()]) > 0:
            st_idx = np.asarray(ga2["state_index"][:], dtype=np.int64)
            tens = np.asarray(ga2["tensors"][:], dtype=np.float64)
            for b in range(int(ga2["block_count"][()])):
                out.append(f"<2RDM Block>\n {int(st_idx[b] + idx_shift)}\n")
                out.append(_format_reals(tens[b], 5))
                out.append("</2RDM Block>\n")
        out.append("</Active 2-RDMs>\n")

    if int(gf["has_ext_field_frame"][()]) != 0:
        ef = np.asarray(gf["ext_efield_au"][:], dtype=np.float64)
        bf = np.asarray(gf["ext_bfield_au"][:], dtype=np.float64)
        out.append("<External Electromagnetic Fields>\n" + _format_reals(np.concatenate([ef, bf]), 3) + "</External Electromagnetic Fields>\n")
    if "gauge_origin_bohr" in gf:
        out.append("<Field Gauge Origin>\n" + _format_reals(np.asarray(gf["gauge_origin_bohr"][:], dtype=np.float64), 3) + "</Field Gauge Origin>\n")
    if "vector_potential_au" in gf:
        out.append("<External Vector Potential>\n" + _format_reals(np.asarray(gf["vector_potential_au"][:], dtype=np.float64), 3) + "</External Vector Potential>\n")
    if "london_giao" in gf:
        out.append(f"<London GIAO Flag>\n {int(gf['london_giao'][()])}\n</London GIAO Flag>\n")

    if int(gs["pair_density_unavailable"][()]) != 0:
        out.append("<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n")
    if int(gs["no_exchange"][()]) != 0:
        out.append("<AIM No Exchange>\n 1\n</AIM No Exchange>\n")

    return "".join(out)


def export_aimh5_to_wfx(aimh5_path: str, wfx_path: str, molecule: Optional[str] = None) -> str:
    """Export canonical AIM HDF5 (.aimh5 / .h5) back to AIM-WFX-3.0 / PGA-WFX-2.0 text."""
    with h5py.File(aimh5_path, "r") as hf:
        if "molecules" in hf:
            gmols = hf["molecules"]
            if molecule is not None:
                if molecule not in gmols:
                    raise KeyError(f"Molecule '{molecule}' not found in {aimh5_path}")
                text = _emit_wfx_from_mol_group(gmols[molecule])
            else:
                chunks = [f"#mol_id {name}\n{_emit_wfx_from_mol_group(gmols[name])}" for name in gmols.keys()]
                text = "\n".join(chunks)
        else:
            text = _emit_wfx_from_mol_group(hf)
    with open(wfx_path, "w", encoding="utf-8") as fh:
        fh.write(text)
    return wfx_path


def read_aim_results(path: str) -> Dict[str, Any]:
    """Read `<AIM ...>` result blocks from an augmented `.out.wfx` or AIM-H5 file."""
    if path.endswith((".h5", ".aimh5", ".aim.h5")):
        with h5py.File(path, "r") as hf:
            root = hf["molecules"][next(iter(hf["molecules"].keys()))] if "molecules" in hf else hf
            gaim = root["aim"]
            res: Dict[str, Any] = {
                "status": _decode_h5_str(gaim["status"][()]) if "status" in gaim else "unknown",
                "has_topology": int(gaim["has_topology"][()]) if "has_topology" in gaim else 0,
                "has_basins": int(gaim["has_basins"][()]) if "has_basins" in gaim else 0,
                "has_bie": (int(gaim["has_bie"][()]) if "has_bie" in gaim
                            else (int(gaim["has_iqa"][()]) if "has_iqa" in gaim else 0)),
            }
            for k in gaim.keys():
                obj = gaim[k]
                if isinstance(obj, h5py.Dataset):
                    res[k] = obj[()]
            return res

    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        raw = fh.read()
    results: Dict[str, Any] = {}
    for m in re.finditer(r"<(AIM [^>]+)>\s*(.*?)\s*</\1>", raw, re.DOTALL):
        tag, body = m.group(1), m.group(2).strip()
        results[tag] = body
    return results


def verify_aimh5_against_wfx(aimh5_path: str, wfx_path: str, tol: float = 1e-11) -> Dict[str, Any]:
    """Verify canonical AIM HDF5 schema, libver, and numerical parity against source `.wfx`."""
    with open(wfx_path, "r", encoding="utf-8", errors="replace") as fh:
        raw_text = fh.read()
    mols = _split_multi_molecule_wfx(raw_text)

    with h5py.File(aimh5_path, "r") as hf:
        assert _decode_h5_str(hf.attrs.get("format", "")) == AIMH5_FORMAT
        assert _decode_h5_str(hf.attrs.get("format_name", "")) == AIMH5_FORMAT_NAME
        assert _decode_h5_str(hf.attrs.get("format_version", "")) == AIMH5_FORMAT_VERSION
        assert _decode_h5_str(hf.attrs.get("units", "")) == AIMH5_UNITS
        assert int(hf.attrs.get("index_base", -1)) == 0
        assert _decode_h5_str(hf.attrs.get("hdf5_libver", "")).lower() == AIMH5_LIBVER

        targets = [(hf["molecules"][slug], txt) for slug, txt in mols] if len(mols) > 1 else [(hf, mols[0][1])]
        checked = 0
        for root, txt in targets:
            missing = set(AIMH5_CANONICAL_GROUPS) - set(root.keys())
            if missing:
                raise AssertionError(f"{aimh5_path}: missing canonical groups: {sorted(missing)}")
            parsed = _parse_wfx_text(txt)
            gg = root["geometry"]
            gunr = root["basis"]["electronic_scalar"]["unrolled_primitives"]
            go = root["orbitals"]
            assert int(gg["n_atoms"][()]) == parsed["n_atoms"]
            assert int(gunr["n_primitives"][()]) == parsed["n_prim"]
            assert int(go["mo_count"][()]) == parsed["n_mo_occ"]
            assert np.allclose(gg["coordinates_bohr"][:], parsed["coordinates_bohr"], atol=tol, rtol=tol)
            assert np.allclose(gg["nuclear_charges"][:], parsed["nuclear_charges"], atol=tol, rtol=tol)
            assert np.allclose(gunr["exponents"][:], parsed["exps"], atol=tol, rtol=tol)
            assert np.allclose(go["occupations"][:], parsed["occ"], atol=tol, rtol=tol)
            assert np.allclose(go["energies_hartree"][:], parsed["ene"], atol=tol, rtol=tol)
            assert np.allclose(go["prim_coeffs_re"][:], parsed["mo_coeffs_re"], atol=tol, rtol=tol)
            checked += 1

    return {"ok": True, "molecules_verified": checked, "aimh5": aimh5_path, "wfx": wfx_path}


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Convert DALTON AIM-WFX-3.0/PGA-WFX-2.0 <-> canonical 14-group AIM HDF5 (.aimh5)")
    parser.add_argument("inputs", nargs="*", help="Optional positional <in.wfx> <out.aimh5>")
    parser.add_argument("--to-aimh5", metavar="WFX", help="Input .wfx file to convert to .aimh5")
    parser.add_argument("--aimh5", metavar="H5", help="Output/input .aimh5 or legacy .aim.h5 file")
    parser.add_argument("--to-wfx", metavar="H5", help="Input .aimh5 or legacy .aim.h5 file to export to .wfx")
    parser.add_argument("--wfx", metavar="WFX", help="Output/reference .wfx file")
    parser.add_argument("--verify", nargs=2, metavar=("H5", "WFX"), help="Verify AIM-H5 parity against .wfx")
    parser.add_argument("--molecule", default=None, help="Molecule slug when exporting from multi-molecule bundle")
    parser.add_argument("--no-overlap", action="store_true", help="Skip computing raw GTO overlap matrix")
    parser.add_argument("-q", "--quiet", action="store_true", help="Suppress informational output")
    args = parser.parse_args(argv)

    if args.verify:
        info = verify_aimh5_against_wfx(args.verify[0], args.verify[1])
        if not args.quiet:
            print(f"Verified {info['aimh5']} against {info['wfx']} ({info['molecules_verified']} molecule(s))")
        return 0

    if args.to_wfx:
        out_wfx = args.wfx or (os.path.splitext(args.to_wfx)[0] + ".wfx")
        export_aimh5_to_wfx(args.to_wfx, out_wfx, molecule=args.molecule)
        if not args.quiet:
            print(f"Exported {args.to_wfx} -> {out_wfx}")
        return 0

    in_wfx = args.to_aimh5 or (args.inputs[0] if len(args.inputs) >= 1 else None)
    out_h5 = args.aimh5 or (args.inputs[1] if len(args.inputs) >= 2 else None)
    if not in_wfx:
        parser.error("Provide --to-aimh5 <wfx>, --to-wfx <h5>, --verify <h5> <wfx>, or positional <in.wfx> <out.aimh5>")
    if not out_h5:
        base, _ = os.path.splitext(in_wfx)
        out_h5 = base + ".aimh5"

    write_aimh5_from_wfx(in_wfx, out_h5, compute_overlap=not args.no_overlap)
    if not args.quiet:
        print(f"Converted {in_wfx} -> {out_h5}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
