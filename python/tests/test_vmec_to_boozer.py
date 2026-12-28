"""Boozer files made from VMEC files, compared with the VMEC file itself."""
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

LIBNEO = Path(__file__).resolve().parents[1] / "libneo"


@pytest.fixture(scope="module")
def converted(tmp_path_factory):
    """Wout file and the Boozer files that the script writes from it."""
    pytest.importorskip("booz_xform")
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "test" / "scripts"))
    from test_data import WOUT_LI383_LOWRES_URL, fetch

    wout = tmp_path_factory.mktemp("bc") / "wout.nc"
    wout.write_bytes(Path(fetch(WOUT_LI383_LOWRES_URL)).read_bytes())
    subprocess.run([sys.executable, str(LIBNEO / "boozer.py"), str(wout)], check=True)
    return wout


def _fields(bc, k, theta, phi):
    """R, Z, |B| and the cylindrical angle on surface k of a file with the phase
    m theta + n nper phi, summed over its modes."""
    phase = np.multiply.outer(theta, bc.m[k]) + np.multiply.outer(phi, bc.n[k]) * bc.nper
    c, s = np.cos(phase), np.sin(phase)
    r, z, v, b = (c @ np.array(getattr(bc, q + "c")[k]) + s @ np.array(getattr(bc, q + "s")[k])
                  for q in ("rmn", "zmn", "vmn", "bmn"))
    return r, z, b, phi + 2 * np.pi / bc.nper * v


def test_points_of_the_file_have_the_field_of_vmec(converted):
    from netCDF4 import Dataset
    from scipy.constants import mu_0
    from scipy.optimize import least_squares
    from libneo.boozer import BoozerFile

    bc = BoozerFile(str(converted) + ".bc")
    with Dataset(converted) as d:
        xm, xn, xmn, xnn = (d[q][:].data for q in ("xm", "xn", "xm_nyq", "xn_nyq"))
        rmnc, zmns, bmnc = (d[q][:].data for q in ("rmnc", "zmns", "bmnc"))
        bvco, buco, iota = (d[q][1:].data for q in ("bvco", "buco", "iotas"))
        minor = float(d["Aminor_p"][:])
    theta, phi = (x.ravel() for x in np.meshgrid(
        2 * np.pi * np.arange(8) / 8 + 0.2, 2 * np.pi / bc.nper * np.arange(5) / 5 + 0.1))
    for k in (4, 10):
        r_half, z_half = (0.5 * (x[k] + x[k + 1]) for x in (rmnc, zmns))
        for r, z, b, angle in zip(*_fields(bc, k, theta, phi)):
            def miss(t):
                a = xm * t[0] - xn * angle
                return [r_half @ np.cos(a) - r, z_half @ np.sin(a) - z]
            fits = [least_squares(miss, [t]) for t in np.linspace(0, 2 * np.pi, 12, endpoint=False)]
            best = min(fits, key=lambda f: f.cost)
            # Interpolation to the half grid: 1e-3 a. A wrong sign: at least 0.1 a.
            assert np.sqrt(2 * best.cost) < 5e-3 * minor
            assert b == pytest.approx(bmnc[k + 1] @ np.cos(xmn * best.x[0] - xnn * angle), rel=3e-3)
    np.testing.assert_allclose(bc.iota, iota, rtol=1e-8)
    # The left-handed coordinates have the other sign of both currents.
    np.testing.assert_allclose(bc.Jpol_divided_by_nper, -2 * np.pi / mu_0 * bvco / bc.nper, rtol=1e-8)
    np.testing.assert_allclose(bc.Itor, -2 * np.pi / mu_0 * buco, rtol=1e-8)


def test_files_of_single_toroidal_modes_add_up(converted):
    from libneo.boozer import BoozerFile

    whole = BoozerFile(str(converted) + ".bc")
    parts = [BoozerFile(str(p)) for p in sorted(converted.parent.glob("wout.nc-n*.bc"))]
    assert len(parts) == max(whole.n[0]) + 1
    theta, phi = np.array([0.3, 1.7, 4.0]), np.array([0.2, 0.9, 1.6])
    k = 10
    total = np.sum([_fields(p, k, theta, phi)[2] for p in parts], axis=0)
    np.testing.assert_allclose(total, _fields(whole, k, theta, phi)[2], rtol=1e-7)


def test_boozmn_of_the_file_is_that_of_booz_xform(converted, tmp_path):
    """The .bc file has the phase m theta + n nper phi, boozmn has the other one."""
    import booz_xform
    from netCDF4 import Dataset
    from libneo.bc_to_booz_xform import convert_bc_to_boozmn

    convert_bc_to_boozmn(str(converted) + ".bc", tmp_path / "from_bc.nc")
    with Dataset(converted) as d:
        mpol, ntor = int(d["mpol"][:]), int(d["ntor"][:])
    b = booz_xform.Booz_xform()
    b.verbose = 0
    b.read_wout(str(converted), True)
    b.mboz, b.nboz = 4 * mpol, 4 * ntor
    b.run()
    b.write_boozmn(str(tmp_path / "direct.nc"))

    theta, zeta = np.array([0.3, 1.7, 4.0, 5.1]), np.array([0.2, 0.5, 0.9, 1.6])
    with Dataset(tmp_path / "from_bc.nc") as f, Dataset(tmp_path / "direct.nc") as g:
        j = f["jlist"][:].data - 1
        for name in ("iota_b", "buco_b", "bvco_b"):
            np.testing.assert_allclose(f[name][j], g[name][j], rtol=1e-6, err_msg=name)
        assert f["phi_b"][-1] == pytest.approx(g["phi_b"][-1], rel=1e-5)
        for name, wave in (("bmnc_b", np.cos), ("rmnc_b", np.cos), ("zmns_b", np.sin), ("pmns_b", np.sin)):
            values = [d[name][:].data @ wave(np.multiply.outer(d["ixm_b"][:].data, theta)
                                        - np.multiply.outer(d["ixn_b"][:].data, zeta)) for d in (f, g)]
            np.testing.assert_allclose(*values, atol=1e-7 * np.abs(values[1]).max(), err_msg=name)


def test_toroidal_sign_follows_from_the_geometry(converted, tmp_path):
    import booz_xform
    from libneo.booz_xform_to_bc import convert_boozmn_to_bc
    from libneo.boozer import BoozerFile, toroidal_sign

    b = booz_xform.Booz_xform()
    b.verbose = 0
    b.read_wout(str(converted), True)
    b.mboz, b.nboz = 20, 12
    b.run()
    b.write_boozmn(str(tmp_path / "boozmn.nc"))
    convert_boozmn_to_bc(tmp_path / "boozmn.nc", tmp_path / "minus.bc")

    root = Path(__file__).resolve().parents[2]
    signs = {
        str(converted) + ".bc": 1,
        tmp_path / "minus.bc": -1,
        root / "test/resources/input_boozer_file.dat": 1,  # E. Strumberger
        root / "python/tests/circ.bc": -1,  # J. Geiger
    }
    assert {f: toroidal_sign(BoozerFile(str(f))) for f in signs} == signs


def test_toroidal_sign_without_geometry(converted, tmp_path):
    from libneo.boozer import BoozerFile, toroidal_sign

    text = Path(str(converted) + "-n1.bc").read_text()
    phase = ", phase m theta + n nper phi"
    assert phase in text

    def sign(comment, **kwargs):
        path = tmp_path / "perturbation.bc"
        path.write_text(text.replace(phase, comment))
        return toroidal_sign(BoozerFile(str(path)), **kwargs)

    assert sign(phase) == 1
    assert sign(phase, default=-1) == 1
    assert sign(" of J. Geiger", default=1) == -1
    assert sign("", default=1) == 1
    with pytest.warns(UserWarning, match="J. Geiger"):
        assert sign("") == -1


def test_comments_that_contradict_the_geometry_are_refused(converted, tmp_path):
    from libneo.boozer import BoozerFile, toroidal_sign

    path = tmp_path / "wrong.bc"
    path.write_text(Path(str(converted) + ".bc").read_text().replace(
        "phase m theta + n nper phi", "phase m theta - n nper phi"))
    with pytest.raises(ValueError, match="contradicts"):
        toroidal_sign(BoozerFile(str(path)))


def test_plot_functions_use_the_phase_of_the_file(converted):
    from libneo.boozer import BoozerFile

    bc = BoozerFile(str(converted) + ".bc")
    phi, k, theta = 0.35, 10, 2 * np.pi * np.arange(16) / 16
    r, z, b, _ = _fields(bc, k, theta, np.full(16, phi))
    np.testing.assert_allclose(bc.get_R_Z(16, phi, k), [r, z], rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(bc.get_B(16, phi, k), b, rtol=1e-12)
