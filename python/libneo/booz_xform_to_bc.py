"""Convert a booz_xform boozmn NetCDF to a Strumberger Boozer .bc file.

Inverse of bc_to_booz_xform, with the same conventions:

  s on surface k:      (jlist - 1.5)/(ns - 1), or libneo_s_half when present
  surface functions:   iota_b, buco_b, bvco_b at full-grid index jlist - 1
  Jpol/nper [A]      = -o bvco_b [T m] * 2 pi/(mu_0 nfp), o as in bc_to_booz_xform
  Itor [A]           = -o buco_b [T m] * 2 pi/mu_0
  vmns, vmnc [ ]     = -pmns_b, -pmnc_b [rad] * nfp/(2 pi): .bc holds
                       (phi_B - phi) nfp/(2 pi), booz_xform p = phi - zeta_B
  n                  = ixn_b/nfp
  flux [T m^2]       = phi_b at the edge

The phase is m theta - n nper phi. NEO-2 with inp_swi = 9 reads the other one,
which BoozerFile.convert_vmec_to_boozer writes.

boozmn holds no pressure, so pprime is written as zero. sqrt g(0,0) is
(dV/ds)/nper = 4 pi^2 |psi' (G + iota I)| <B^-2>/nper with psi' = flux/(2 pi),
the Boozer Jacobian averaged over one field period, written positive.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

MU0 = 4.0e-7 * np.pi  # T*m/A
TWOPI = 2.0 * np.pi


def _read_boozmn(path):
    import netCDF4

    with netCDF4.Dataset(str(path)) as ds:
        get = lambda name: np.array(ds.variables[name][:])
        d = {name: get(name) for name in (
            "ns_b", "nfp_b", "jlist", "ixm_b", "ixn_b", "iota_b", "buco_b",
            "bvco_b", "phi_b", "rmnc_b", "zmns_b", "pmns_b", "bmnc_b")}
        lasym = "lasym__logical__" in ds.variables and int(get("lasym__logical__")) != 0
        for name in ("rmns_b", "zmnc_b", "pmnc_b", "bmns_b"):
            d[name] = get(name) if lasym else np.zeros_like(d["rmnc_b"])
        d["lasym"] = lasym
        d["s_half"] = get("libneo_s_half") if "libneo_s_half" in ds.variables else None
        d["aminor"] = getattr(ds, "libneo_vmec_aminor_m", None)
        d["rmajor"] = getattr(ds, "libneo_vmec_rmajor_m", None)
    return d


def _mean_inverse_b2(m, n_full, bmnc, bmns, nfp, ntheta=64, nphi=64):
    theta = TWOPI * np.arange(ntheta) / ntheta
    phi = TWOPI / nfp * np.arange(nphi) / nphi
    angle = m[:, None, None] * theta[None, :, None] - n_full[:, None, None] * phi[None, None, :]
    b = np.tensordot(bmnc, np.cos(angle), 1) + np.tensordot(bmns, np.sin(angle), 1)
    return np.mean(1.0 / b**2)


def convert_boozmn_to_bc(boozmn, output, *, precision=16):
    """Read a boozmn NetCDF and write a .bc file with the same field."""
    from libneo.boozer import (_append_boozer_block, _append_boozer_block_head,
                               poloidal_orientation, write_boozer_head)

    d = _read_boozmn(boozmn)
    ns = int(d["ns_b"])
    nfp = int(d["nfp_b"])
    jlist = d["jlist"].astype(int)
    idx = jlist - 1
    s = d["s_half"] if d["s_half"] is not None else (jlist - 1.5) / (ns - 1)
    m = d["ixm_b"].astype(int)
    n_full = d["ixn_b"].astype(int)
    if np.any(n_full % nfp):
        raise ValueError("ixn_b is not a multiple of nfp_b")
    n = n_full // nfp
    flux = float(d["phi_b"][-1])
    if flux == 0.0:
        # Python booz_xform writes zero flux unless read_wout(..., flux=True).
        raise ValueError("boozmn holds no toroidal flux (phi_b is zero)")
    iota = d["iota_b"][idx]
    g_cov = d["bvco_b"][idx]
    i_cov = d["buco_b"][idx]

    rmnc, zmns, pmns, bmnc = (d[k] for k in ("rmnc_b", "zmns_b", "pmns_b", "bmnc_b"))
    rmns, zmnc, pmnc, bmns = (d[k] for k in ("rmns_b", "zmnc_b", "pmnc_b", "bmns_b"))
    axis = (m == 0) & (n == 0)
    rmajor = d["rmajor"] if d["rmajor"] is not None else float(rmnc[-1, axis][0])
    if d["aminor"] is not None:
        aminor = d["aminor"]
    else:
        # Radius of the circle with the edge toroidal flux at the edge |B_00|.
        aminor = float(np.sqrt(abs(flux) / (np.pi * abs(bmnc[-1, axis][0]))))

    out = Path(output)
    write_boozer_head(str(out), "booz_xform_to_bc", 0, int(m.max()), int(np.abs(n).max()),
                      len(jlist), nfp, flux, aminor, rmajor, precision=precision, toroidal_sign=-1)
    to_ampere = -poloidal_orientation(m, rmnc[-1], rmns[-1], zmnc[-1], zmns[-1]) * TWOPI / MU0
    for k in range(len(jlist)):
        vprime = (2.0 * np.pi) ** 2 * abs(flux / TWOPI * (g_cov[k] + iota[k] * i_cov[k])) \
            * _mean_inverse_b2(m, n_full, bmnc[k], bmns[k], nfp)
        _append_boozer_block_head(str(out), s[k], iota[k], to_ampere * g_cov[k] / nfp,
                                  to_ampere * i_cov[k], 0.0, vprime / nfp,
                                  precision=precision)
        _append_boozer_block(str(out), m, n, rmnc[k], rmns[k], zmnc[k], zmns[k],
                             -pmnc[k] * nfp / TWOPI, -pmns[k] * nfp / TWOPI,
                             bmnc[k], bmns[k], precision=precision)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Convert a booz_xform boozmn NetCDF to a Strumberger Boozer .bc file")
    parser.add_argument("boozmn", help="Input boozmn NetCDF file")
    parser.add_argument("output", help="Output .bc file")
    args = parser.parse_args(argv)
    convert_boozmn_to_bc(args.boozmn, args.output)


if __name__ == "__main__":
    main()
