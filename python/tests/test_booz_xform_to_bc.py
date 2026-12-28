"""boozmn -> .bc must invert bc_to_booz_xform."""

from pathlib import Path

import numpy as np
import pytest

CIRC_BC = Path(__file__).resolve().parent / "circ.bc"


def test_round_trip_reproduces_the_bc_file(tmp_path):
    pytest.importorskip("netCDF4")
    from libneo.bc_to_booz_xform import convert_bc_to_boozmn
    from libneo.booz_xform_to_bc import convert_boozmn_to_bc
    from libneo.boozer import BoozerFile

    boozmn = tmp_path / "boozmn_circ.nc"
    back = tmp_path / "circ_back.bc"
    convert_bc_to_boozmn(CIRC_BC, boozmn)
    convert_boozmn_to_bc(boozmn, back)

    a, b = BoozerFile(str(CIRC_BC)), BoozerFile(str(back))
    assert (b.nsurf, b.nper) == (a.nsurf, a.nper)
    # The sources differ in the sign of the flux, boozmn has that of B_phi.
    assert abs(b.flux) == pytest.approx(abs(a.flux), rel=1e-6)
    # circ.bc prints s with six digits, boozmn holds the exact half-grid label.
    np.testing.assert_allclose(b.s, a.s, rtol=5e-5)
    for name in ("iota", "Jpol_divided_by_nper", "Itor"):
        np.testing.assert_allclose(getattr(b, name), getattr(a, name), rtol=1e-6, atol=1e-12)
    for name in ("m", "n", "rmnc", "zmns", "vmns", "bmnc"):
        np.testing.assert_allclose(np.array(getattr(b, name), dtype=float),
                                   np.array(getattr(a, name), dtype=float),
                                   rtol=1e-6, atol=1e-12, err_msg=name)
    # dV/ds from the Boozer Jacobian; the file's sign convention is not kept.
    np.testing.assert_allclose(np.abs(b.sqrt_g_00), np.abs(a.sqrt_g_00), rtol=2e-3)


def test_refuses_a_file_without_toroidal_flux(tmp_path):
    netCDF4 = pytest.importorskip("netCDF4")
    from libneo.bc_to_booz_xform import convert_bc_to_boozmn
    from libneo.booz_xform_to_bc import convert_boozmn_to_bc

    boozmn = tmp_path / "boozmn_circ.nc"
    convert_bc_to_boozmn(CIRC_BC, boozmn)
    with netCDF4.Dataset(boozmn, "a") as ds:
        ds["phi_b"][:] = 0.0
    with pytest.raises(ValueError, match="no toroidal flux"):
        convert_boozmn_to_bc(boozmn, tmp_path / "circ.bc")


LSP_WOUT_URL = (
    "https://raw.githubusercontent.com/hiddenSymmetries/simsopt/"
    "912bdcc729d95433518c71df82b8cc45287908b3/tests/test_files/"
    "wout_LandremanSenguptaPlunk_section5p3_reference.nc"
)


def _geometry(bc, j, theta, zeta):
    """R, Z and phi on surface j of a .bc file,
    phi = zeta_B - 2 pi/N sum vmns sin(m theta - n N zeta_B)."""
    m = np.array(bc.m[j], dtype=float)[:, None, None]
    n = np.array(bc.n[j], dtype=float)[:, None, None] * bc.nper
    a = m * theta - n * zeta
    c, s = np.cos(a), np.sin(a)
    coef = lambda name: np.array(getattr(bc, name)[j], dtype=float)[:, None, None]  # noqa: E731
    r, z, v = coef("rmnc"), coef("zmns"), coef("vmns") * 2 * np.pi / bc.nper
    return dict(R=(r * c).sum(0), Z=(z * s).sum(0), phi=zeta - (v * s).sum(0))


def test_bc_points_lie_on_the_vmec_surface(tmp_path):
    """Points of a converted stellarator .bc file lie on the VMEC flux surface.
    The toroidal angle offset matters only in 3D: with its sign reversed the
    points miss the surface by 0.11 a, with the right sign by 0.008 a, the
    error of interpolating VMEC's full-grid coefficients to the half grid."""
    booz_xform = pytest.importorskip("booz_xform")
    netCDF4 = pytest.importorskip("netCDF4")
    from scipy.optimize import minimize_scalar
    import shutil
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "test" / "scripts"))
    from test_data import fetch
    from libneo.booz_xform_to_bc import convert_boozmn_to_bc
    from libneo.boozer import BoozerFile

    wout = tmp_path / "wout_lsp.nc"
    shutil.copyfile(fetch(LSP_WOUT_URL), wout)
    b = booz_xform.Booz_xform()
    b.verbose = 0
    b.read_wout(str(wout), True)
    b.mboz, b.nboz = 32, 24
    b.compute_surfs = list(range(b.ns_in))
    b.run()
    boozmn = tmp_path / "boozmn_lsp.nc"
    b.write_boozmn(str(boozmn))
    convert_boozmn_to_bc(boozmn, tmp_path / "lsp.bc")
    bc = BoozerFile(str(tmp_path / "lsp.bc"))

    k = bc.nsurf // 2
    with netCDF4.Dataset(wout) as w:
        xm, xn = w["xm"][:], w["xn"][:]
        rmnc, zmns = w["rmnc"][:], w["zmns"][:]
    s_full = np.linspace(0.0, 1.0, rmnc.shape[0])
    j = np.searchsorted(s_full, bc.s[k])
    f = (bc.s[k] - s_full[j - 1]) / (s_full[j] - s_full[j - 1])
    r, z = (1 - f) * rmnc[j - 1] + f * rmnc[j], (1 - f) * zmns[j - 1] + f * zmns[j]

    def miss(R, Z, phi):
        def distance(th):
            a = xm * th - xn * phi
            return np.hypot((r * np.cos(a)).sum() - R, (z * np.sin(a)).sum() - Z)
        return min(minimize_scalar(distance, bounds=(c - 0.6, c + 0.6), method="bounded").fun
                   for c in np.linspace(0.0, 2 * np.pi, 12, endpoint=False))

    theta, zeta = np.meshgrid(2 * np.pi * np.arange(8) / 8,
                              2 * np.pi / bc.nper * np.arange(5) / 5 + 0.1, indexing="ij")
    g = _geometry(bc, k, theta, zeta)
    worst = max(miss(R, Z, phi) for R, Z, phi in zip(g["R"].ravel(), g["Z"].ravel(), g["phi"].ravel()))
    assert worst < 0.03 * bc.a
