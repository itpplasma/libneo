"""Write gvec_state.dat and its reference values with GVEC's own evaluation.

The state is not in force balance. The reader is tested, not the solver, so both
parities are present and the resolution is small. Rerun only to change the
fixture: python generate_gvec_reference.py (pygvec).
"""

import os
import tempfile
from pathlib import Path

import gvec
import numpy as np

HERE = Path(__file__).resolve().parent
NFP, M, N, NELEM, DEG, DEG_LA = 2, 2, 1, 3, 5, 4
BREAKS = np.array([0.0, 0.25, 0.6, 1.0])
PHIEDGE, IOTA, PRESSURE = 1.3, (0.9, -0.25), (3.0e4, -2.5e4)  # c0 + c1 rho**2

PARAMETERS = f"""ProjectName = FIXTURE
whichInitEquilibrium = 0
init_LA = F
flux_label = phi
iota_type = polynomial
iota_coefs = (/{IOTA[0]}, {IOTA[1]}/)
pres_type = polynomial
pres_coefs = (/{PRESSURE[0]}, {PRESSURE[1]}/)
PhiEdge = {PHIEDGE}
X1_a_cos(0;0) = 5.0
X1_b_cos(0;0) = 5.0
X1_b_cos(1;0) = 1.0
X2_b_sin(1;0) = 1.0
sgrid_rho = (/{", ".join(map(str, BREAKS))}/)
sgrid_grid_type = -1
degGP = 7
X1X2_deg = {DEG}
LA_deg = {DEG_LA}
X1_mn_max = (/{M},{N}/)
X2_mn_max = (/{M},{N}/)
LA_mn_max = (/{M},{N}/)
X1_sin_cos = _sincos_
X2_sin_cos = _sincos_
LA_sin_cos = _sincos_
nfp = {NFP}
maxiter = 1
testlevel = -1
"""


def greville(deg):
    knots = np.r_[np.zeros(deg), BREAKS, np.ones(deg)]
    return np.array([knots[i + 1 : i + deg + 1].mean() for i in range(NELEM + deg)])


def modes(with_zero):
    mn = [(m, n * NFP) for m in range(M + 1) for n in range(-N if m else 0, N + 1)]
    nonzero = [k for k in mn if k != (0, 0)]
    # GVEC stores the sines first
    return [(k, "s") for k in nonzero] + [(k, "c") for k in (mn if with_zero else nonzero)]


def field(name, deg, rng, with_zero):
    rho = greville(deg)
    lines = [f"## {name}: m,n,{name}(1:nbase,iMode) ###"]
    for (m, n), parity in modes(with_zero):
        c = 0.03 * rng.uniform(-1, 1) * rho**m * (1 + 0.3 * rng.uniform(-1, 1, rho.size))
        if name == "X1" and (m, n, parity) == (0, 0, "c"):
            c += 5.0
        if (name, m, n, parity) in (("X1", 1, 0, "c"), ("X2", 1, 0, "s")):
            c += rho
        lines.append(",".join([str(m), str(n), *(f"{x:.16E}" for x in c)]))
    return lines


rng = np.random.default_rng(11)
nbase, nbase_la, count = NELEM + DEG, NELEM + DEG_LA, len(modes(True))
s = greville(DEG)
lines = [
    "## MHD3D Solution... outputLevel and fileID:", "0000,00000000",
    "## grid: nElems, gridType ###", f"{NELEM},-1",
    "## grid: sp(0:nElems)", ",".join(f"{x:.16E}" for x in BREAKS),
    "## global: nfp,degGP,mn_nyq(2),hmap ###", f"{NFP},7,{4 * M + 1},{4 * N + 1},1",
    "## X1_base: s%nbase,s%deg,s%continuity,f%modes,f%sin_cos,f%excl_mn_zero ###",
    f"{nbase},{DEG},{DEG - 1},{count},3,0",
    "## X2_base: s%nbase,s%deg,s%continuity,f%modes,f%sin_cos,f%excl_mn_zero ###",
    f"{nbase},{DEG},{DEG - 1},{count},3,0",
    "## LA_base: s%nbase,s%deg,s%continuity,f%modes,f%sin_cos,f%excl_mn_zero ###",
    f"{nbase_la},{DEG_LA},{DEG_LA - 1},{count - 1},3,1",
    *field("X1", DEG, rng, True), *field("X2", DEG, rng, True), *field("LA", DEG_LA, rng, False),
    "## at X1_base IP point positions (size nBase): spos,phi,chi,iota,pressure  ###",
]
for x in s:
    phi = PHIEDGE / (2 * np.pi) * x**2
    chi = PHIEDGE / (2 * np.pi) * (IOTA[0] * x**2 + IOTA[1] * x**4 / 2)
    row = (x, phi, chi, IOTA[0] + IOTA[1] * x**2, PRESSURE[0] + PRESSURE[1] * x**2)
    lines.append(",".join(f"{v:.16E}" for v in row))
lines += ["## a_minor,r_major,volume  ###", "1.0,5.0,98.7"]
state = HERE / "gvec_state.dat"
state.write_text("\n".join(lines) + "\n")

rho = np.sqrt([1e-4, 0.04, 0.3, 0.7, 1.0])
theta, zeta = np.array([0.3, 1.9, 3.7, 5.2]), np.array([-0.1, -1.1, -2.7])
with tempfile.TemporaryDirectory() as work:
    os.chdir(work)
    Path("parameter.ini").write_text(PARAMETERS)
    data = gvec.State("parameter.ini", state).evaluate(
        "X1", "X2", "LA", "mod_B", "iota", "p", "B_contra_z",
        rho=rho, theta=theta, zeta=zeta)
    names = ("X1", "X2", "LA", "mod_B", "B_contra_z", "iota", "p")
    grid = data[list(names)].broadcast_like(data["mod_B"]).transpose("rad", "pol", "tor")
    # phi = -zeta reverses iota and B^phi
    sign = dict(iota=-1.0, B_contra_z=-1.0)
    columns = [sign.get(name, 1.0) * grid[name].values.ravel() for name in names]
    os.chdir(HERE)
points = np.array([(r * r, t, -z) for r in rho for t in theta for z in zeta])
np.savetxt(HERE / "gvec_state.txt", np.c_[points, np.array(columns).T], fmt="%.16e",
           header=f"GVEC {gvec.__version__}: s theta phi R(m) Z(m) lambda |B|(T) B^phi(T/m) "
                  "iota p(Pa), phi = -zeta")
