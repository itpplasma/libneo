"""Write desc_*.h5 and their reference values with DESC's own evaluation.

asymmetric and current are not in force balance. They test the reader, so every
coefficient is nonzero and the resolution is small. boozer is a solved
equilibrium and tests the consumers, its reference is |B| in Boozer angles from
DESC's transform. Rerun only to change the fixtures:
python generate_desc_reference.py (DESC 0.17.3).
"""

import os

os.environ["JAX_PLATFORMS"] = "cpu"
import desc
import numpy as np
from desc.basis import DoubleFourierSeries
from desc.equilibrium import Equilibrium
from desc.geometry import FourierRZToroidalSurface
from desc.grid import Grid, LinearGrid
from desc.profiles import PowerSeriesProfile, SplineProfile

SURFACES = np.array([1e-4, 0.04, 0.3, 0.7, 1.0])


def torus(sym, rng, **profiles):
    eq = Equilibrium(L=4, M=4, N=1, NFP=3, Psi=1.7, sym=sym, **profiles)
    for name, basis in (("R", eq.R_basis), ("Z", eq.Z_basis), ("L", eq.L_basis)):
        c = 0.02 * rng.uniform(-1, 1, basis.num_modes) / (1 + basis.modes[:, 0])
        for i, mode in enumerate(basis.modes.tolist()):
            if name == "R" and mode == [0, 0, 0]:
                c[i] = 6.0
            if (name == "R" and mode == [1, 1, 0]) or (name == "Z" and mode == [1, -1, 0]):
                # DESC keeps sqrt(g) > 0, a clockwise theta
                c[i] = 1.0 if name == "R" else -1.0
        setattr(eq, f"{name}_lmn", c)
    return eq


def write(eq, name):
    eq.save(f"desc_{name}.h5")
    rho = np.repeat(np.sqrt(SURFACES), 4)
    theta = np.tile([0.3, 1.9, 3.7, 5.2], SURFACES.size)
    zeta = np.tile([0.1, 1.1, 0.7, 1.9], SURFACES.size)
    surfaces = LinearGrid(rho=np.sqrt(SURFACES), M=24, N=12, NFP=eq.NFP, sym=False)
    data = eq.compute(["iota", "p"], grid=surfaces)
    iota = np.repeat(surfaces.compress(data["iota"]), 4)
    pressure = np.repeat(surfaces.compress(data["p"]), 4)
    grid = Grid(np.c_[rho, theta, zeta], sort=False, jitable=False)
    data = eq.compute(["R", "Z", "lambda", "|B|", "B^zeta", "sqrt(g)"], grid=grid,
                      data={"iota": iota, "iota_r": 0 * iota})
    sign = -np.sign(np.asarray(data["sqrt(g)"]))
    assert np.all(sign == sign[0])
    table = np.c_[rho**2, sign * theta, zeta, data["R"], data["Z"],
                  sign * data["lambda"], data["|B|"], data["B^zeta"], sign * iota, pressure]
    np.savetxt(f"desc_{name}.txt", table, fmt="%.16e",
               header=f"DESC {desc.__version__}: s theta phi R(m) Z(m) lambda |B|(T) "
                      "B^phi(T/m) iota p(Pa), theta counterclockwise")


def write_boozer(eq, name):
    eq.save(f"desc_{name}.h5")
    theta, zeta = (a.ravel() for a in np.meshgrid(
        np.arange(4) * np.pi / 2 + 0.3, np.arange(3) * np.pi / 3 + 0.1, indexing="ij"))
    rows = []
    for s in (0.05, 0.3, 0.7, 1.0):
        grid = LinearGrid(rho=np.sqrt(s), M=40, N=40, NFP=eq.NFP, sym=False)
        amplitude = eq.compute("|B|_mn_B", grid=grid, M_booz=16, N_booz=16)["|B|_mn_B"]
        basis = DoubleFourierSeries(16, 16, eq.NFP, sym=eq.R_basis.sym)
        b = np.zeros(theta.size)
        for (_, m, n), c in zip(basis.modes, np.asarray(amplitude).ravel()):
            ft = np.cos(m * theta) if m >= 0 else np.sin(-m * theta)
            fz = np.cos(n * eq.NFP * zeta) if n >= 0 else np.sin(-n * eq.NFP * zeta)
            b += c * ft * fz
        rows += [np.c_[np.full(theta.size, s), -theta, zeta, b]]
    np.savetxt(f"desc_{name}.txt", np.concatenate(rows), fmt="%.16e",
               header=f"DESC {desc.__version__}: s theta_Boozer phi_Boozer |B|(T), "
                      "theta counterclockwise")


rng = np.random.default_rng(7)
write(torus(False, rng,
            iota=PowerSeriesProfile([0.8, 0.3, -0.2], modes=[0, 2, 4]),
            pressure=PowerSeriesProfile([2e4, -1e4, -1e4], modes=[0, 2, 4])), "asymmetric")

knots = np.linspace(0, 1, 7)
eq = torus(True, rng,
           current=PowerSeriesProfile([0, 3e5, -1e5], modes=[0, 2, 4]),
           pressure=SplineProfile(3e4 * (1 - knots**2) ** 2, knots=knots))
# sqrt(g) < 0, as in files of older DESC versions
eq.Z_lmn = -eq.Z_lmn
write(eq, "current")

surface = FourierRZToroidalSurface(
    R_lmn=[5.0, 1.0, 0.08], modes_R=[[0, 0], [1, 0], [1, 1]],
    Z_lmn=[-1.0, 0.08], modes_Z=[[-1, 0], [-1, 1]], NFP=2)
eq = Equilibrium(L=8, M=8, N=3, NFP=2, Psi=6.0, sym=True, surface=surface,
                 iota=PowerSeriesProfile([0.45, 0.12], modes=[0, 2]),
                 pressure=PowerSeriesProfile([3e4, -6e4, 3e4], modes=[0, 2, 4]))
eq.solve(ftol=1e-8, maxiter=60, verbose=1)
write_boozer(eq, "boozer")
