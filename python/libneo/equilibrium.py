"""Differentiable equilibrium states from live solvers.

A solver is called through its own API, never through a file, and keeps its own
derivative: DESC through JAX, VMEC++ and MILCA through their implicit adjoints
(VMEC++ in a build with Enzyme) and any other solver through a function that returns a :class:`State`.
libneo adds the Boozer transform with its exact derivative, so ``jax.grad`` runs
from a Boozer quantity to the parameters of the solver::

    spectrum = boozer_transform()
    state = desc_state(eq)
    jax.grad(lambda p: objective(spectrum(state(p), [0.5], 16, 12)))(eq.params_dict)

A derivative a solver does not offer raises an error in that solver. Nothing is
replaced by finite differences.
"""

from __future__ import annotations

import dataclasses
import functools
import os
from pathlib import Path
from typing import NamedTuple

import jax
import jax.numpy as jnp
import numpy as np


@jax.tree_util.register_pytree_node_class
@dataclasses.dataclass(frozen=True)
class State:
    """Stellarator-symmetric harmonics on ``ns`` surfaces, arrays (surface, mode).

    ``R = sum rmnc cos(xm theta - xn phi)``, ``Z = sum zmns sin(xm theta - xn phi)``
    on s_j = j/(ns - 1) in m, ``lambda = sum lmns sin(...)`` and ``iotas`` on
    s_(j-1/2) with an unused row 0, theta counterclockwise, ``xn`` with the field
    periods and ``phiedge`` in Wb: VMEC's ``wout`` conventions.
    """

    rmnc: jax.Array
    zmns: jax.Array
    lmns: jax.Array
    iotas: jax.Array
    phiedge: jax.Array
    xm: tuple[int, ...]
    xn: tuple[int, ...]
    nfp: int

    def tree_flatten(self):
        return (
            (self.rmnc, self.zmns, self.lmns, self.iotas, self.phiedge),
            (self.xm, self.xn, self.nfp),
        )

    @classmethod
    def tree_unflatten(cls, static, children):
        return cls(*children, *static)


class BoozerSpectrum(NamedTuple):
    """Arrays (surface, mode) or (surface,), see :func:`boozer_modes`.

    ``bmnc`` in T, ``numns`` of nu = phi_Boozer - phi in rad, ``gradsmnc`` of
    abs(grad s) in 1/m, ``g`` = B_phi and ``i`` = B_theta in T m.
    """

    bmnc: jax.Array
    numns: jax.Array
    gradsmnc: jax.Array
    iota: jax.Array
    g: jax.Array
    i: jax.Array


def boozer_modes(mboz: int, nboz: int, nfp: int) -> tuple[np.ndarray, np.ndarray]:
    """Mode numbers m and n (with the field periods) of a :class:`BoozerSpectrum`."""
    modes = [
        (m, n * nfp)
        for m in range(mboz)
        for n in range(-nboz if m else 0, nboz + 1)
    ]
    xm, xn = np.array(modes).T
    return xm, xn


def vmec_modes(mpol: int, ntor: int, nfp: int) -> tuple[np.ndarray, np.ndarray]:
    """Mode numbers m = 0..mpol and n (with the field periods) in VMEC's order."""
    modes = [
        (m, n * nfp)
        for m in range(mpol + 1)
        for n in range(-ntor if m else 0, ntor + 1)
    ]
    xm, xn = np.array(modes).T
    return xm, xn


def _library() -> Path:
    if "LIBNEO_OPERATIONS" in os.environ:
        return Path(os.environ["LIBNEO_OPERATIONS"])
    found = sorted(Path(__file__).parent.glob("libneo_operations.*"))
    if not found:
        message = "libneo_operations is not installed; set LIBNEO_OPERATIONS to its path"
        raise FileNotFoundError(message)
    return found[0]


def boozer_transform(library: str | Path | None = None):
    """``f(state, s, mboz, nboz) -> BoozerSpectrum`` on the surfaces ``s``.

    Differentiable in the state with ``jax.grad``, through the operation
    ``libneo_boozer_spectrum`` and the package fortad.
    """
    import fortad  # noqa: PLC0415
    import fortad.jax  # noqa: PLC0415

    operation = fortad.load(library or _library()).op("libneo_boozer_spectrum")
    function = fortad.jax.function(operation)

    def transform(state: State, s, mboz: int, nboz: int) -> BoozerSpectrum:
        return BoozerSpectrum(
            *function(
                np.asarray(state.xm, dtype=float),
                np.asarray(state.xn, dtype=float),
                np.atleast_1d(np.asarray(s, dtype=float)),
                state.rmnc,
                state.zmns,
                state.lmns,
                state.iotas,
                state.phiedge,
                nfp=state.nfp,
                mboz=mboz,
                nboz=nboz,
            )
        )

    return transform


def vmecpp_state(wout) -> State:
    """The state of a VMEC++ result, ``vmecpp.run(input).wout``.

    With a traced input, ``vmecpp.run`` differentiates through its implicit adjoint
    and the state carries that derivative.
    """
    if wout.lasym:
        message = "vmecpp_state needs a stellarator-symmetric equilibrium"
        raise ValueError(message)
    return State(
        rmnc=jnp.asarray(wout.rmnc).T,
        zmns=jnp.asarray(wout.zmns).T,
        lmns=jnp.asarray(wout.lmns).T,
        iotas=jnp.asarray(wout.iotas),
        phiedge=jnp.asarray(wout.phi)[-1],
        xm=tuple(int(m) for m in np.asarray(wout.xm)),
        xn=tuple(int(n) for n in np.asarray(wout.xn)),
        nfp=int(wout.nfp),
    )


def desc_state(eq, ns: int = 201):
    """``f(params) -> State`` for a DESC equilibrium and its ``eq.params_dict``.

    The function is linear in the coefficients of R, Z and lambda and exact at any
    ``ns``. It is differentiable in every entry of ``params``, which makes it usable
    in DESC's objectives. DESC keeps the force balance between ``params`` there.
    """
    from desc.compute.utils import (  # noqa: PLC0415
        _compute,
        get_profiles,
        get_transforms,
    )
    from desc.grid import LinearGrid  # noqa: PLC0415

    if not eq.sym:
        message = "desc_state needs a stellarator-symmetric equilibrium"
        raise ValueError(message)
    full = np.linspace(0.0, 1.0, ns)
    half = full[1:] - 0.5 / (ns - 1)
    # DESC keeps sqrt(g) > 0, a clockwise theta: theta, lambda and iota change sign.
    # The toroidal field follows the sign of sqrt(g).
    m_max = max(b.M for b in (eq.R_basis, eq.Z_basis, eq.L_basis))
    n_max = max(b.N for b in (eq.R_basis, eq.Z_basis, eq.L_basis))
    modes = [
        (m, n) for m in range(m_max + 1) for n in range(-n_max if m else 0, n_max + 1)
    ]
    edge = [
        _helical(basis, np.ones(1), modes, 1.0, sine=sine)(np.asarray(values))[0]
        for basis, values, sine in (
            (eq.R_basis, eq.R_lmn, False),
            (eq.Z_basis, eq.Z_lmn, True),
        )
    ]
    area = float(sum(m * r * z for (m, _), r, z in zip(modes, *edge)))
    sign = -1.0 if area < 0 else 1.0
    series = {
        "R_lmn": _helical(eq.R_basis, full, modes, sign, sine=False),
        "Z_lmn": _helical(eq.Z_basis, full, modes, sign, sine=True),
        "L_lmn": _helical(eq.L_basis, half, modes, sign, sine=True),
    }
    grid = LinearGrid(
        rho=np.sqrt(half), M=2 * eq.M + 2, N=2 * eq.N + 2 if eq.N else 0,
        NFP=eq.NFP, sym=False,
    )
    transforms = get_transforms(["iota"], eq, grid)
    profiles = get_profiles(["iota"], eq, grid)

    def state(params) -> State:
        data = _compute(
            "desc.equilibrium.equilibrium.Equilibrium", ["iota"],
            params=params, transforms=transforms, profiles=profiles,
        )
        iota = sign * grid.compress(data["iota"])
        pad = jnp.zeros((1, len(modes)))
        return State(
            rmnc=series["R_lmn"](params["R_lmn"]),
            zmns=series["Z_lmn"](params["Z_lmn"]),
            lmns=jnp.concatenate([pad, sign * series["L_lmn"](params["L_lmn"])]),
            iotas=jnp.concatenate([jnp.zeros(1), iota]),
            phiedge=-sign * jnp.reshape(params["Psi"], ()),
            xm=tuple(m for m, _ in modes),
            xn=tuple(n * eq.NFP for _, n in modes),
            nfp=int(eq.NFP),
        )

    return state


def milca_state(
    library: str | Path, nfp: int, mpol: int, ntor: int, *,
    elements: int = 8, degree: int = 5, ns: int = 201, prescribe_current: bool = False,
):
    """``f(edge_r, edge_z, drive, pressure, phiedge) -> State`` of MILCA's solver.

    ``library`` is MILCA's ``libmilca_operations``. ``edge_r`` and ``edge_z`` are the
    harmonics of the boundary for the modes of ``vmec_modes(mpol, ntor, nfp)`` in m.
    ``drive`` holds the coefficients in ascending powers of s of iota, or of the
    enclosed toroidal current in A with ``prescribe_current``, ``pressure`` those of
    the pressure in Pa. MILCA differentiates through its implicit adjoint.
    """
    import fortad  # noqa: PLC0415
    import fortad.jax  # noqa: PLC0415

    function = fortad.jax.function(fortad.load(library).op("milca_nested_fixed"))
    xm, xn = vmec_modes(mpol, ntor, nfp)

    def state(edge_r, edge_z, drive, pressure, phiedge) -> State:
        rmnc, zmns, lmns, iotas = function(
            edge_r, edge_z, drive, pressure, jnp.reshape(phiedge, (1,)),
            nfp=nfp, mpol=mpol, ntor=ntor, elements=elements, degree=degree,
            ncurr=int(prescribe_current), ns=ns,
        )
        return State(
            rmnc=rmnc, zmns=zmns, lmns=lmns, iotas=iotas,
            phiedge=jnp.reshape(phiedge, ()),
            xm=tuple(xm.tolist()), xn=tuple(xn.tolist()), nfp=nfp,
        )

    return state


def _helical(basis, s, modes, sign, *, sine):
    """Linear map from a DESC basis to cos or sin(m theta - n N phi) on surfaces."""
    from desc.basis import zernike_radial  # noqa: PLC0415

    index = {mode: k for k, mode in enumerate(modes)}
    l, m, n = np.asarray(basis.modes, dtype=int).T
    radial = np.asarray(zernike_radial(np.sqrt(s)[:, None], l, np.abs(m)))
    columns, weights = np.zeros((2, l.size), dtype=int), np.zeros((2, l.size))
    for k in range(l.size):
        ma, na = abs(m[k]), abs(n[k])
        # cos cos and sin sin, or sin cos and cos sin, as sums over n and -n
        if not sine:
            pair = (0.5, 0.5) if m[k] >= 0 else (0.5, -0.5)
        else:
            pair = (0.5, 0.5) if m[k] < 0 else (-0.5, 0.5)
        for i, (target, weight) in enumerate(zip((na, -na), pair)):
            mode = (ma, target)
            if sign < 0:
                # theta -> -theta
                weight = -weight if sine else weight
                mode = (ma, -target)
            if ma == 0 and mode[1] < 0:
                weight = -weight if sine else weight
                mode = (0, -mode[1])
            columns[i, k], weights[i, k] = index[mode], weight

    def evaluate(coefficients):
        terms = jnp.asarray(radial) * coefficients
        out = jnp.zeros((len(s), len(modes)))
        for column, weight in zip(columns, weights):
            out = out.at[:, column].add(terms * weight)
        return out

    return evaluate
