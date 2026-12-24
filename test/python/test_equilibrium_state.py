"""Gradients through live solvers and the Boozer transform of libneo.

Each solver is optional.
"""

import os
from pathlib import Path

import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytest.importorskip("fortad")
jax.config.update("jax_enable_x64", True)
from libneo.equilibrium import (  # noqa: E402
    State,
    boozer_modes,
    boozer_transform,
    desc_state,
    milca_state,
    vmec_modes,
    vmecpp_state,
)

DATA = Path(__file__).parents[1] / "equilibrium"
S = [0.3, 0.7]
MBOZ, NBOZ = 13, 6


def differences(f, x, direction, step):
    """Fourth-order central difference."""
    weights = {-2: 1.0, -1: -8.0, 1: 8.0, 2: -1.0}
    return sum(w * f(x + k * step * direction) for k, w in weights.items()) / (12 * step)


def test_desc_boozer_field_and_gradient():
    load = pytest.importorskip("desc.io").load
    eq = load(str(DATA / "desc_boozer.h5"))
    state, transform = desc_state(eq, ns=101), boozer_transform()
    spectrum = transform(state(eq.params_dict), S, MBOZ, NBOZ)

    # |B| from DESC's own Boozer transform
    s, theta, phi, b = np.loadtxt(DATA / "desc_boozer.txt").T
    xm, xn = boozer_modes(MBOZ, NBOZ, eq.NFP)
    for k, surface in enumerate(S):
        rows = np.isclose(s, surface)
        angle = np.outer(theta[rows], xm) - np.outer(phi[rows], xn)
        assert np.sum(rows) == 12
        # truncation at 13 x 6 harmonics leaves 1e-5
        np.testing.assert_allclose(np.cos(angle) @ spectrum.bmnc[k], b[rows], rtol=2e-5)

    # weighted sum of the symmetry-breaking harmonics
    weight = np.where(xn != 0, 1.0 + xm, 0.0)

    def objective(params):
        return 1e3 * jax.numpy.sum(weight * transform(state(params), S, MBOZ, NBOZ).bmnc ** 2)

    gradient = jax.grad(objective)(eq.params_dict)
    rng = np.random.default_rng(3)
    for name in ("R_lmn", "Z_lmn", "L_lmn", "i_l", "Psi"):
        x = np.asarray(eq.params_dict[name], dtype=float)
        direction = rng.uniform(-1, 1, x.shape) * np.abs(x)
        expected = differences(
            lambda value: float(objective({**eq.params_dict, name: value})),
            x, direction, 3e-3,
        )
        actual = float(np.sum(np.asarray(gradient[name]) * direction))
        assert actual == pytest.approx(expected, rel=1e-6), name


def test_vmecpp_state_and_gradient():
    vmecpp = pytest.importorskip("vmecpp")
    from vmecpp.cpp import _vmecpp

    if not _vmecpp.VMECPP_ENABLE_ENZYME:
        pytest.skip("VMEC++ without Enzyme")
    vmec_input = vmecpp.VmecInput().model_copy(update={
        "nfp": 2, "mpol": 5, "ntor": 2, "phiedge": 6.0, "ncurr": 0,
        "ns_array": np.array([17]), "ftol_array": np.array([1e-16]),
        "niter_array": np.array([20000]),
        "pmass_type": "power_series", "am": np.array([1e3, -1e3]),
        "piota_type": "power_series", "ai": np.array([0.45, 0.12]),
        "raxis_c": np.array([5.0, 0.0, 0.0]), "zaxis_s": np.zeros(3),
        "rbc": np.zeros((5, 5)), "zbs": np.zeros((5, 5)),
    })
    vmec_input.rbc[0, 2], vmec_input.rbc[1, 2], vmec_input.rbc[1, 1] = 5.0, 1.0, 0.08
    vmec_input.zbs[1, 2], vmec_input.zbs[1, 1] = 1.0, -0.08
    transform = boozer_transform()
    _, xn = boozer_modes(8, 4, 2)

    def objective(rbc, zbs):
        boundary = vmec_input.model_copy(update={"rbc": rbc, "zbs": zbs})
        state = vmecpp_state(vmecpp.run(boundary, verbose=False).wout)
        return 1e3 * jax.numpy.sum((xn != 0) * transform(state, S, 8, 4).bmnc ** 2)

    # rmnc of the edge is the boundary itself
    wout = vmecpp.run(vmec_input, verbose=False).wout
    state = vmecpp_state(wout)
    assert isinstance(state, State)
    edge = {(m, n): r for m, n, r in zip(state.xm, state.xn, np.asarray(state.rmnc)[-1])}
    assert edge[0, 0] == pytest.approx(5.0) and edge[1, -2] == pytest.approx(0.08)

    rbc, zbs = (np.asarray(vmec_input.rbc), np.asarray(vmec_input.zbs))
    gradient = jax.grad(objective, argnums=(0, 1))(rbc, zbs)
    rng = np.random.default_rng(5)
    direction = [rng.uniform(-1, 1, a.shape) * np.abs(a) for a in (rbc, zbs)]
    expected = differences(
        # The value of the differentiated solve: a plain run leaves the m = 1 gauge free.
        lambda t: float(
            jax.vjp(objective, rbc + t * direction[0], zbs + t * direction[1])[0]
        ),
        0.0, 1.0, 1e-2,
    )
    actual = float(sum(np.sum(np.asarray(g) * d) for g, d in zip(gradient, direction)))
    assert actual == pytest.approx(expected, rel=1e-5)


def test_milca_state_and_gradient():
    """MILCA against VMEC++ in |B|_mn, and its gradient against differences."""
    library = os.environ.get("MILCA_OPERATIONS")
    if not library:
        pytest.skip("MILCA_OPERATIONS does not name libmilca_operations")
    xm, xn = vmec_modes(6, 3, 2)
    rbc, zbs = np.zeros((2, len(xm)))
    for m, n, r, z in ((0, 0, 5.0, 0.0), (1, 0, 1.0, 1.2), (1, -2, 0.1, -0.08)):
        rbc[(xm == m) & (xn == n)], zbs[(xm == m) & (xn == n)] = r, z
    iota, pressure = np.array([0.45, 0.12]), np.array([2e4, -2e4])
    solve = milca_state(library, 2, 6, 3, ns=101)
    transform = boozer_transform()

    def spectrum(*x):
        return transform(solve(*x), S, 10, 6).bmnc

    x = (rbc, zbs, iota, pressure, np.array(6.0))
    b = np.asarray(spectrum(*x))
    weights = np.random.default_rng(2).uniform(-1, 1, b.shape)
    gradient = jax.grad(
        lambda *x: jax.numpy.sum(weights * spectrum(*x)), argnums=range(5))(*x)
    rng = np.random.default_rng(7)
    direction = [rng.uniform(-1, 1, np.shape(a)) * np.abs(a) for a in x]
    expected = differences(
        lambda t: float(np.sum(
            weights * spectrum(*(a + t * d for a, d in zip(x, direction))))),
        0.0, 1.0, 3e-3,
    )
    actual = float(sum(np.sum(np.asarray(g) * d) for g, d in zip(gradient, direction)))
    assert actual == pytest.approx(expected, rel=1e-6)

    vmecpp = pytest.importorskip("vmecpp")
    boundary = np.zeros((2, 7, 7))
    boundary[:, xm, xn // 2 + 3] = rbc, zbs
    wout = vmecpp.run(vmecpp.VmecInput().model_copy(update={
        "nfp": 2, "mpol": 7, "ntor": 3, "phiedge": 6.0, "ncurr": 0,
        "ns_array": np.array([101]), "ftol_array": np.array([1e-14]),
        "niter_array": np.array([40000]),
        "pmass_type": "power_series", "am": pressure,
        "piota_type": "power_series", "ai": iota,
        "raxis_c": np.array([5.0, 0.0, 0.0, 0.0]), "zaxis_s": np.zeros(4),
        "rbc": boundary[0], "zbs": boundary[1],
    }), verbose=False).wout
    reference = np.asarray(transform(vmecpp_state(wout), S, 10, 6).bmnc)
    # 1.8e-5 at 101 and 1.5e-5 at 201 surfaces of VMEC++
    assert np.max(np.abs(b - reference)) < 3e-5 * reference[0, 0]
