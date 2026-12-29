"""open_equilibrium measures the radial current of a file and warns if it is large.

usage: check_radial_current.py TEST_X SOLVE_X WOUT...

The reference works on single surfaces of the file: it takes the metric from the Fourier
amplitudes of R and Z, the field from lambda and iota, lowers its indices and
differentiates the components by FFT, without the splines of libneo. A copy of each file
with lambda increased by 10 % has a current that both must see. Another copy with the
origin of theta shifted has sine and cosine amplitudes and the same current.

solve_lambda must remove the current. Its solution does not depend on lambda in the file,
so the damaged copy must give the same remaining current, and a larger field error.

open_equilibrium must solve lambda for the files with a large current so that the radial
splines, which the orbits see, have no more current than this solution has between its own
surfaces. A solution on the 49 surfaces of wout_li383.nc has 15 times as much in the splines.
It must keep the field of the file with remove_radial_current = .false. and for a copy whose
last surface crosses the one before. The grid of the splines must stay that of the modes of R
and Z.
"""
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

LARGE = 0.01


def reference(wout):
    """Root mean square radial drift by the radial current relative to the grad-B drift."""
    with Dataset(wout) as data:
        r, z, lam, iota, m, n = (np.array(data[k][:]) for k in
                                 ("rmnc", "zmns", "lmns", "iotas", "xm", "xn"))
        nfp = int(data["nfp"][...])
    s_full = np.linspace(0, 1, len(r))
    s_half = s_full - 0.5*s_full[1]
    points = 64
    theta, phi = np.meshgrid(2*np.pi*np.arange(points)/points,
                             2*np.pi*np.arange(points)/points/nfp, indexing="ij")
    angle = m[:, None, None]*theta - n[:, None, None]*phi
    cos, sin = np.cos(angle), np.sin(angle)
    k_theta = np.fft.fftfreq(points, 1/points)[:, None]
    k_phi = np.fft.fftfreq(points, 1/points)[None, :]*nfp

    def derivative(f, k):
        return np.fft.ifft2(1j*k*np.fft.fft2(f)).real

    current = gradient = 0.0
    for j in np.unique(np.searchsorted(s_half, (np.arange(20) + 0.5)/20)):
        if j < 2 or j >= len(r):
            continue
        odd = m % 2
        root = np.sqrt(s_half[j])**odd

        def surface(x):
            """Amplitudes and their radial derivatives between two surfaces."""
            outer, inner = (x[i]/np.sqrt(s_full[i])**odd for i in (j, j - 1))
            mean, slope = (outer + inner)/2, (outer - inner)/s_full[1]
            return mean*root, slope*root + mean*root*odd/(2*s_half[j])

        def total(a, b):
            return np.tensordot(a, b, 1)

        (rm, rs), (zm, zs) = surface(r), surface(z)
        radius = total(rm, cos)
        r_t, r_p = -total(rm*m, sin), total(rm*n, sin)
        z_t, z_p = total(zm*m, cos), -total(zm*n, cos)
        jacobian = radius*(r_t*total(zs, sin) - total(rs, cos)*z_t)
        b_t = (iota[j] + total(lam[j]*n, cos))/jacobian
        b_p = (1 + total(lam[j]*m, cos))/jacobian
        low_t = (r_t**2 + z_t**2)*b_t + (r_t*r_p + z_t*z_p)*b_p
        low_p = (r_t*r_p + z_t*z_p)*b_t + (radius**2 + r_p**2 + z_p**2)*b_p
        b = np.sqrt(low_t*b_t + low_p*b_p)
        log_b = np.log(b)
        volume = abs(jacobian)
        current += np.mean(((derivative(low_p, k_theta) - derivative(low_t, k_phi))
                            / (b*jacobian))**2*volume)
        gradient += np.mean(((low_t*derivative(log_b, k_phi)
                              - low_p*derivative(log_b, k_theta))/(b*jacobian))**2*volume)
    return np.sqrt(current/gradient)


def measured(test_x, wout):
    proc = subprocess.run([test_x, str(wout)], capture_output=True, text=True, timeout=300)
    found = re.search(r"radial current +(\S+)", proc.stdout)
    assert proc.returncode == 0 and found, (proc.stdout + proc.stderr)[-3000:]
    return float(found.group(1)), proc.stderr.count("has a radial current") == 1


def solved(solve_x, wout):
    """Remaining radial current and field error, checks of open_equilibrium passed, solved."""
    proc = subprocess.run([solve_x, str(wout)], capture_output=True, text=True, timeout=300)
    found = re.search(r"current +(\S+) +(\S+) +field error +(\S+)", proc.stdout)
    assert proc.returncode == 0 and found, (proc.stdout + proc.stderr)[-3000:]
    before, left, error = map(float, found.groups())
    opened = [(a == "T", b == "T", float(c), int(n)) for a, b, c, n in re.findall(
        r"open: remove +(\w) +solved +(\w) +current +(\S+) +nodes +(\d+)", proc.stdout)]
    axis = [float(x) for x in proc.stdout.split("axis")[1].split()[:2]]
    file, default = opened
    good = file[:2] == (False, False) and default[3] == file[3]
    good &= default[2] <= 2*left + 1e-4 if default[1] else default[2] == file[2]
    good &= default[1] <= (before > LARGE)
    # The first harmonics of |B| follow the field by less than the change of the field.
    change = abs(axis[1] - axis[0])
    good &= change <= 10*error*abs(axis[0]) and (change > 0) == default[1]
    return left, error, good, default[1]


def cross_edge(wout, copy, factor=3.0):
    """Moves the last surface inwards by more than its distance to the one before."""
    shutil.copy(wout, copy)
    with Dataset(copy, "a") as data:
        m, n = data["xm"][:], data["xn"][:]
        k = int(np.flatnonzero((m == 1) & (n == 0))[0])
        for name in ("rmnc", "zmns"):
            data[name][-1, k] -= factor*(data[name][-1, k] - data[name][-2, k])
        data["lmns"][:] = 1.5*data["lmns"][:]


def shift_theta(wout, copy, shift=0.7):
    shutil.copy(wout, copy)
    with Dataset(copy, "a") as data:
        cos, sin = np.cos(data["xm"][:]*shift), np.sin(data["xm"][:]*shift)
        for name, twin, sign in (("rmnc", "rmns", -1), ("zmns", "zmnc", 1),
                                 ("lmns", "lmnc", 1)):
            x = data[name][:]
            data.createVariable(twin, "f8", data[name].dimensions)[:] = sign*sin*x
            data[name][:] = cos*x
        nyquist = data["xm_nyq"][:]*shift
        x = data["bmnc"][:]
        data.createVariable("bmns", "f8", data["bmnc"].dimensions)[:] = -np.sin(nyquist)*x
        data["bmnc"][:] = np.cos(nyquist)*x
        for name, twin in (("raxis_cc", "raxis_cs"), ("zaxis_cs", "zaxis_cc")):
            data.createVariable(twin, "f8", data[name].dimensions)[:] = 0
        data["lasym__logical__"][...] = 1


def main():
    test_x, solve_x = (str(Path(a).resolve()) for a in sys.argv[1:3])
    failed = False
    warnings = set()
    with tempfile.TemporaryDirectory() as work:
        for wout in sys.argv[3:]:
            damaged = Path(work)/("damaged_" + Path(wout).name)
            shutil.copy(wout, damaged)
            with Dataset(damaged, "a") as data:
                data["lmns"][:] = 1.1*data["lmns"][:]
            for path in (wout, damaged):
                expected = reference(path)
                value, warned = measured(test_x, path)
                warnings.add(warned)
                print(f"{Path(path).name}: {value:.3e}, reference {expected:.3e}, "
                      f"warning {warned}")
                # The two samples of the radius and the map of lambda to the full mesh
                # differ by up to 1e-3 on 50 surfaces.
                failed |= abs(value - expected) > 0.01*expected + 1e-3
                failed |= warned != (value > LARGE)
            shifted = Path(work)/("shifted_" + Path(wout).name)
            shift_theta(wout, shifted)
            value, other = measured(test_x, wout)[0], measured(test_x, shifted)[0]
            print(f"{Path(wout).name} with shifted theta: {other:.6e} instead of {value:.6e}")
            failed |= abs(other/value - 1) > 1e-3
            results = [solved(solve_x, path) for path in (wout, damaged, shifted)]
            (left, error, *_), (left_damaged, error_damaged, *_), \
                (left_shifted, error_shifted, *_) = results
            taken = [x[3] for x in results]
            print(f"  open_equilibrium solves lambda: {taken}, checks {[x[2] for x in results]}")
            failed |= not all(x[2] for x in results) or taken != [value > LARGE, True,
                                                                  value > LARGE]
            crossed = Path(work)/("crossed_" + Path(wout).name)
            cross_edge(wout, crossed)
            _, _, good, taken = solved(solve_x, crossed)
            print(f"  crossing surfaces: solved {taken}, checks {good}")
            failed |= taken or not good
            print(f"  solved: current {left:.3e}, {left_damaged:.3e}, {left_shifted:.3e}, "
                  f"field error {error:.3e}, {error_damaged:.3e}, {error_shifted:.3e}")
            # The modes of the solution that the file does not have limit the rest.
            failed |= left > 0.1*value or left > LARGE
            failed |= abs(left_damaged/left - 1) > 1e-4 or error_damaged < 2*error
            failed |= abs(left_shifted/left - 1) > 1e-3
            failed |= abs(error_shifted/error - 1) > 1e-3
    sys.exit(failed or warnings != {True, False})


if __name__ == "__main__":
    main()
