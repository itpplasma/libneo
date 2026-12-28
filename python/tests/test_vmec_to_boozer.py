"""VMEC files converted to Boozer coordinates, compared with booz_xform."""
from pathlib import Path
import sys

import numpy as np
import pytest

@pytest.fixture(scope="module")
def li383():
    """Wout file and its spectra from booz_xform on every half-grid surface."""
    booz_xform = pytest.importorskip("booz_xform")
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "test" / "scripts"))
    from test_data import WOUT_LI383_LOWRES_URL, fetch

    wout = str(fetch(WOUT_LI383_LOWRES_URL))
    b = booz_xform.Booz_xform()
    b.verbose = 0
    b.read_wout(wout)
    b.mboz, b.nboz = 24, 16
    b.run()
    return wout, b


def _difference(b, j, bc, k, ours, theirs):
    """Largest difference of the modes that both files contain."""
    reference = {(m, -n // b.nfp): v
                 for m, n, v in zip(b.xm_b, b.xn_b, getattr(b, theirs)[:, j])}
    # booz_xform writes m = 0 with the other sign of n.
    reference |= {(0, -n): v * (-1 if theirs == "zmns_b" else 1)
                  for (m, n), v in list(reference.items()) if m == 0}
    pairs = [(v, reference[m, n])
             for m, n, v in zip(bc.m[k], bc.n[k], getattr(bc, ours)[k])
             if (m, n) in reference]
    assert len(pairs) > 100
    return np.max(np.abs(np.subtract(*np.transpose(pairs))))


@pytest.mark.parametrize("surface", [3, 13])
def test_one_surface_has_the_modulus_of_booz_xform(li383, tmp_path, surface):
    from libneo.boozer import BoozerFile, convert_to_boozer, write_boozer_head

    wout, b = li383
    out = tmp_path / "surface.bc"
    write_boozer_head(str(out), "1", 0, 6, 18, 1, b.nfp, 1.0, 1.0, 1.0)
    convert_to_boozer(wout, surface, str(out))
    bc = BoozerFile(str(out))
    # The file has nine digits.
    assert _difference(b, surface - 1, bc, 0, "bmnc", "bmnc_b") < 1e-8 * b.bmnc_b[0, surface - 1]


def test_all_surfaces_have_the_spectra_of_booz_xform(li383):
    from libneo.boozer import BoozerFile

    wout, b = li383
    bc = BoozerFile(filename="")
    bc.convert_vmec_to_boozer(wout)
    assert bc.nsurf == b.ns_in
    for k in range(bc.nsurf):
        assert _difference(b, k, bc, k, "bmnc", "bmnc_b") < 1e-9 * b.bmnc_b[0, k]
    # booz_xform interpolates R and Z to the half grid by another formula. On the
    # last surface the two differ by 6e-5 of R, and by 5e-3 if R is taken at the
    # border instead of half a cell inside.
    last = bc.nsurf - 1
    assert _difference(b, last, bc, last, "rmnc", "rmnc_b") < 5e-4 * b.rmnc_b[0, last]
    assert _difference(b, last, bc, last, "zmns", "zmns_b") < 5e-4 * b.rmnc_b[0, last]
