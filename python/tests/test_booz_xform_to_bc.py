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
    assert b.flux == pytest.approx(a.flux, rel=1e-6)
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
