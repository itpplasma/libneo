"""Convert a Strumberger Boozer .bc file to a booz_xform-style boozmn NetCDF.

The output variable layout matches what _read_boozmn in
booz_xform_to_boozer_chartmap.py consumes, so the produced NetCDF can be
passed directly to convert_boozmn_to_chartmap.

Radial staggering convention (matches booz_xform output):
  Full grid (ns points):  iota_b, buco_b, bvco_b, phi_b
  Half grid (nsurf points): bmnc_b, rmnc_b, zmns_b, pmns_b
  jlist and ns are chosen so the reader's reconstructed half-grid
  s_half = (jlist - 1.5)/(ns - 1) reproduces the .bc surface labels bc.s
  exactly, with each surface function placed at full-grid index jlist - 1.

Unit conversions:
  .bc curr_pol/nper [A] -> bvco_b [T*m] = -o * curr_pol/nper * nfp * mu_0 / (2*pi)
  .bc curr_tor [A]      -> buco_b [T*m] = -o * curr_tor * mu_0 / (2*pi)
                        by Ampere's law, o = 1 for left-handed (s, theta, phi), else -1
  .bc flux [T*m^2]      -> phi_b = o * sign(bvco_b + iota*buco_b) * |flux|, as in
                        booz_xform. Sources differ in the sign of the flux.
  .bc vmnc/vmns (phase) = -sign*(phib-phi)*nper/(2*pi)
                     -> pmnc_b/pmns_b [rad] = sign * vmnc/vmns * 2*pi/nfp,
                        since booz_xform's p = phi - zeta_B (pmns_b = -nu, zeta_B = phi + nu)
  .bc phase m*theta + sign*n*nper*phib -> n = -sign*n in m*theta - n*nfp*zeta
  sign is that of boozer.toroidal_sign, unless the caller gives it.
  .bc bmnc [T]          -> bmnc_b [T]  (no conversion needed)
  .bc rmnc, zmns [m]    -> rmnc_b, zmns_b [m] (no conversion needed)
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

MU0 = 4.0e-7 * np.pi  # T*m/A
TWOPI = 2.0 * np.pi


def _bc_to_mode_arrays(bc, sign):
    """Return flat (ixm, ixn) and (nsurf, nmn) coefficient arrays from BoozerFile.

    Mode ordering: all modes from the first surface (assumed identical across
    all surfaces). For axisymmetric equilibria (n0b=0) only n=0 modes appear.
    """
    m0 = np.array(bc.m[0], dtype=int)
    n0 = -sign * np.array(bc.n[0], dtype=int)
    nmn = len(m0)
    nsurf = bc.nsurf

    rmnc = np.zeros((nsurf, nmn))
    zmns = np.zeros((nsurf, nmn))
    pmns = np.zeros((nsurf, nmn))
    bmnc = np.zeros((nsurf, nmn))
    pmnc = np.zeros((nsurf, nmn))
    lasym = False
    rmns = np.zeros((nsurf, nmn)) if lasym else None
    zmnc = np.zeros((nsurf, nmn)) if lasym else None
    bmns = np.zeros((nsurf, nmn)) if lasym else None

    for k in range(nsurf):
        rmnc[k] = np.array(bc.rmnc[k], dtype=float)
        zmns[k] = np.array(bc.zmns[k], dtype=float)
        pmns[k] = sign * np.array(bc.vmns[k], dtype=float) * TWOPI / bc.nper
        bmnc[k] = np.array(bc.bmnc[k], dtype=float)

        r_s = np.array(bc.rmns[k], dtype=float)
        z_c = np.array(bc.zmnc[k], dtype=float)
        p_c = sign * np.array(bc.vmnc[k], dtype=float) * TWOPI / bc.nper
        b_s = np.array(bc.bmns[k], dtype=float)
        pmnc[k] = p_c
        if (np.any(r_s != 0.0) or np.any(z_c != 0.0)
                or np.any(p_c != 0.0) or np.any(b_s != 0.0)):
            lasym = True

    if lasym:
        rmns = np.zeros((nsurf, nmn))
        zmnc = np.zeros((nsurf, nmn))
        bmns = np.zeros((nsurf, nmn))
        for k in range(nsurf):
            rmns[k] = np.array(bc.rmns[k], dtype=float)
            zmnc[k] = np.array(bc.zmnc[k], dtype=float)
            bmns[k] = np.array(bc.bmns[k], dtype=float)

    if sign == 1:
        # booz_xform keeps n >= 0 for m = 0, where the new sign gave n <= 0.
        flip = (m0 == 0) & (n0 < 0)
        n0[flip] *= -1
        for sine in (zmns, pmns, rmns, bmns):
            if sine is not None:
                sine[:, flip] *= -1

    return m0, n0, rmnc, zmns, pmns, bmnc, rmns, zmnc, pmnc, bmns, lasym


def write_boozmn(bc, output, source=None, *, explicit_surfaces=False, toroidal_sign=None):
    """Write a boozmn NetCDF from a BoozerFile object.

    ``explicit_surfaces`` permits a libneo-only interchange extension for
    nonuniform grids; third-party booz_xform readers must not consume it.

    Parameters
    ----------
    bc : libneo.boozer.BoozerFile
        Parsed .bc file.
    output : path-like
        Destination NetCDF path.
    source : path-like, optional
        Original .bc path recorded in the bc2boozmn_source provenance attribute.
    toroidal_sign : 1 or -1, optional
        Toroidal convention of ``bc``. [found from its geometry]
    """
    import netCDF4
    from libneo import boozer

    nsurf = bc.nsurf
    nfp = bc.nper

    # The booz_xform reader reconstructs each half-grid surface as
    # s_half = (jlist - 1.5)/(ns - 1) and samples the radial surface functions
    # at full-grid index jlist - 1. Choose ns and jlist so that reconstruction
    # reproduces the .bc surface labels bc.s exactly (no half/full-grid offset),
    # and place the .bc surface-function values at jlist - 1 so the reader reads
    # them back without resampling. This keeps the chartmap radially aligned with
    # the .bc; any residual is plain interpolation error that shrinks with the
    # chartmap grid, not a fixed off-by-one shift.
    # .bc files store s to finite precision, so test uniformity and integer
    # alignment within that rounding rather than to machine epsilon.
    s_bc = np.array(bc.s, dtype=float)
    ds = np.diff(s_bc)
    ns = int(round(1.0 / np.mean(ds))) + 1
    jlist_f = s_bc * (ns - 1) + 1.5
    jlist = np.rint(jlist_f).astype(int)
    aligned = (np.ptp(ds) <= 1e-2 * np.mean(ds)
               and np.max(np.abs(jlist - jlist_f)) <= 0.25
               and jlist[0] >= 2 and jlist[-1] <= ns
               and np.all(np.diff(jlist) == 1))
    if not aligned:
        if not explicit_surfaces:
            raise ValueError(
                "bc_to_booz_xform requires a uniform .bc s-grid that lands on "
                "the booz_xform half-grid; use explicit_surfaces only with "
                "libneo's chartmap reader."
            )
        if (not np.all(np.isfinite(s_bc)) or np.any(ds <= 0)
                or s_bc[0] <= 0 or s_bc[-1] >= 1):
            raise ValueError("explicit surfaces must increase strictly inside (0, 1)")
        # Private interchange extension: index surface functions without
        # changing any Fourier coefficient or source radial coordinate.
        ns = nsurf + 1
        jlist = np.arange(2, nsurf + 2)

    # Build mode arrays from .bc.
    m0, n0, rmnc_h, zmns_h, pmns_h, bmnc_h, rmns_h, zmnc_h, pmnc_h, bmns_h, lasym = (
        _bc_to_mode_arrays(bc, boozer.toroidal_sign(bc) if toroidal_sign is None else toroidal_sign)
    )
    ixm = m0.astype(np.int32)
    ixn = (n0 * nfp).astype(np.int32)  # booz_xform stores n*nfp in ixn_b

    # Surface functions, defined on the .bc surfaces (= s_half).
    iota_h = np.array(bc.iota, dtype=float)
    o = boozer.poloidal_orientation(m0, *(np.array(getattr(bc, name)[-1], dtype=float)
                                          for name in ("rmnc", "rmns", "zmnc", "zmns")))
    bvco_h = -o * np.array(bc.Jpol_divided_by_nper, dtype=float) * nfp * MU0 / TWOPI
    buco_h = -o * np.array(bc.Itor, dtype=float) * MU0 / TWOPI

    # Full-grid arrays: put the true .bc value at jlist - 1 (where the reader
    # samples it); fill the axis side by spline extrapolation (those entries are
    # not read for the half-grid surfaces).
    from scipy.interpolate import CubicSpline

    s_full = np.linspace(0.0, 1.0, ns)
    iota_full = CubicSpline(s_bc, iota_h, extrapolate=True)(s_full)
    bvco_full = CubicSpline(s_bc, bvco_h, extrapolate=True)(s_full)
    buco_full = CubicSpline(s_bc, buco_h, extrapolate=True)(s_full)
    idx = jlist - 1
    iota_full[idx] = iota_h
    bvco_full[idx] = bvco_h
    buco_full[idx] = buco_h
    buco_full[0] = 0.0   # zero poloidal current at axis

    # Toroidal flux at the edge in T*m^2.
    phi_full = s_full * o * np.sign(bvco_h[-1] + iota_h[-1] * buco_h[-1]) * abs(float(bc.flux))

    with netCDF4.Dataset(str(output), "w", format="NETCDF4") as ds:
        # Dimensions
        ds.createDimension("radius", ns)
        ds.createDimension("mn_mode", len(ixm))
        ds.createDimension("comput_surfs", nsurf)

        def _var(name, dtype, dims, data, **kw):
            v = ds.createVariable(name, dtype, dims)
            v[:] = data
            for k, val in kw.items():
                setattr(v, k, val)
            return v

        _var("ns_b", "i4", (), ns)
        _var("nfp_b", "i4", (), nfp)
        _var("mboz_b", "i4", (), int(np.max(m0)))
        _var("nboz_b", "i4", (), int(np.max(np.abs(n0))))
        _var("mnboz_b", "i4", (), len(ixm))
        _var("lasym__logical__", "i4", (), int(lasym))

        _var("jlist", "i4", ("comput_surfs",), jlist)
        if not aligned:
            _var("libneo_s_half", "f8", ("comput_surfs",), s_bc)
            ds.libneo_radial_grid = "explicit source surfaces; not booz_xform half-grid"
        _var("ixm_b", "i4", ("mn_mode",), ixm)
        _var("ixn_b", "i4", ("mn_mode",), ixn)

        _var("iota_b", "f8", ("radius",), iota_full)
        _var("buco_b", "f8", ("radius",), buco_full)
        _var("bvco_b", "f8", ("radius",), bvco_full)
        _var("phi_b", "f8", ("radius",), phi_full)

        _var("bmnc_b", "f8", ("comput_surfs", "mn_mode"), bmnc_h)
        _var("rmnc_b", "f8", ("comput_surfs", "mn_mode"), rmnc_h)
        _var("zmns_b", "f8", ("comput_surfs", "mn_mode"), zmns_h)
        _var("pmns_b", "f8", ("comput_surfs", "mn_mode"), pmns_h)

        if lasym:
            _var("bmns_b", "f8", ("comput_surfs", "mn_mode"), bmns_h)
            _var("rmns_b", "f8", ("comput_surfs", "mn_mode"), rmns_h)
            _var("zmnc_b", "f8", ("comput_surfs", "mn_mode"), zmnc_h)
            _var("pmnc_b", "f8", ("comput_surfs", "mn_mode"), pmnc_h)

        ds.bc2boozmn_source = str(source if source is not None else output)
        if hasattr(bc, "a"):
            ds.libneo_vmec_aminor_m = float(bc.a)
        if hasattr(bc, "R"):
            ds.libneo_vmec_rmajor_m = float(bc.R)


def convert_bc_to_boozmn(bc_file, output):
    """Read a .bc file and write a boozmn NetCDF."""
    from libneo.boozer import BoozerFile

    bc = BoozerFile(str(bc_file))
    write_boozmn(bc, output, source=bc_file)


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Convert a Strumberger Boozer .bc file to a booz_xform boozmn NetCDF"
    )
    parser.add_argument("bc_file", help="Input .bc file")
    parser.add_argument("output", help="Output boozmn NetCDF file")
    args = parser.parse_args(argv)

    convert_bc_to_boozmn(args.bc_file, args.output)
    print(f"Done. Output: {args.output}")


if __name__ == "__main__":
    main()
