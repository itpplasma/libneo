# Equilibrium sources

`open_equilibrium` recognizes the format from the file content and returns a
`class(equilibrium_t)`. Every reader that takes a VMEC `wout` name also takes a
DESC or GVEC file: `get_boozer_coordinates`, the VMEC splines, the canonical
fields and the chartmap exports.

```fortran
use equilibrium_base, only: equilibrium_t, harmonics_t, allocate_harmonics
use equilibrium_files, only: open_equilibrium
class(equilibrium_t), allocatable :: eq
type(harmonics_t) :: h
real(dp) :: iota, pressure

call open_equilibrium('eq.h5', eq)
call allocate_harmonics(h, size(eq%xm))
call eq%harmonics(0.25_dp, h)            ! R, Z, lambda and d/ds
call eq%profiles(0.25_dp, iota, pressure)
```

With s the normalized toroidal flux, phi the cylindrical angle and theta
counterclockwise in the (R, Z) plane,

    R = sum_k rc_k cos(m_k theta - n_k phi) + rs_k sin(m_k theta - n_k phi)

and likewise Z and lambda, where theta + lambda is the straight-field-line angle.

| Source | Radial basis | Accepted files |
| --- | --- | --- |
| VMEC | finite differences in s | `wout` in NetCDF-3 or NetCDF-4 |
| DESC | Zernike polynomials in rho | HDF5, single equilibrium or last of a family |
| GVEC | B-splines in rho | state file with `hmap = 1` and full continuity |

rho = sqrt(s). DESC and GVEC are evaluated in their own basis, so R, Z and
lambda carry no interpolation error. Consumers read them on
`ns_state = 201` surfaces, and VMEC on its own surfaces.

- DESC spline profiles are supported with the method `cubic2`. Without an iota
  profile, iota follows from the toroidal current.
- A GVEC state file stores iota and pressure only at the interpolation points.
  With 9 radial elements, this changes iota by up to 6e-5 against GVEC's own
  profile on a W7-X case.

A new source extends `equilibrium_t` with `load`, `harmonics` and `profiles`
and is added to `equilibrium_files`.

## Radial current

An equilibrium has no current across its surfaces. A file with too few modes of lambda has
one, R = d_theta B_phi - d_phi B_theta, and it changes the radial drift of a guiding centre by

    v_par**2 R/(Omega B sqrt(g)).

Boozer coordinates exist only for R = 0. Otherwise their two constructions differ: the
Jacobian route (sqrt(g) B**2 a flux function) keeps B dl along field lines, and the covariant
route (B_theta and B_phi flux functions) changes it by r dphi with d_theta r = R, and the
bounce action by the integral of -(v_par/B) r dphi.

`open_equilibrium` measures the drift by R relative to the grad-B drift (root mean square
over the plasma, `equilibrium_files: radial_current`) and warns above 1 %. No setting turns
the warning off.

VMEC solves R = 0 for the modes of lambda in the file. The metric couples them to higher
modes, where R remains. The tables `bsubumnc` and `bsubvmnc` hide it, since VMEC cuts them
off at the same modes. For a VMEC file above 1 % `open_equilibrium` solves the equation
again with half as many modes more plus three and with the iota of the file. The surfaces are
those of the file, with interpolated ones between them up to at least 200 intervals. The
metric of the solution is linear between the surfaces and that of the orbits a spline. On the
49 surfaces of li383 the difference left 1.3 % of the drift, and with the interpolated ones
0.09 %. This lambda minimizes the integral of B**2 sqrt(g), and the file exceeds the minimum
by the integral of |delta B|**2 sqrt(g). A second message gives the root mean
square of delta B relative to B and the drift by the radial current that is left.

- lambda is only replaced if R falls on every surface, measured on another grid than that of
  the solution. Where surfaces cross, no lambda removes R, and the field of the file is kept
  with a message.
- The force error J x B - grad p is no criterion. Its radial part takes differences between
  surfaces and amplifies their noise by 1/ds. R has derivatives within a surface only.
- For a quasi-isodynamic file with 51 surfaces, 354 of 1024 alphas were lost within 10 ms
  without the interpolated surfaces and 337 with them. ASCOT5 loses 336 in the same field.
- `equilibrium_files: keep_file_surfaces = .true.` gives the solved lambda on the surfaces of
  the file. The quality check of Boozer maps judges their number, and `boozer_vmec_ad` takes
  tangents on them.
- R, Z, iota, pressure and toroidal flux stay those of the file. Their errors remain, and an
  equilibrium with more modes is better.
- `equilibrium_files: remove_radial_current = .false.` keeps the field of the file, for
  example to compare with other codes. `lambda_solved` tells what the last opening gave.
- Files below 1 %, DESC and GVEC files and equilibria in memory are never changed. Derivatives
  belong to the state they were given.
- The Python conversion in `libneo/boozer.py` uses booz_xform, which reads the tables of the
  file, so its field keeps the radial current.
- The splines keep the grid of the modes of the file, since the additional amplitudes are
  small. Twice as many nodes change none of the losses below by more than one.

Checked against the field of the coils at the same points, in vacuum equilibria of 272 runs
for [QUASR](https://doi.org/10.5281/zenodo.10050655) devices solved with VMEC++. The error is
that of the radial grad-B drift, root mean square over eight surfaces, as median over the
runs above 1 %:

| Modes m < and abs(n) <= | Runs | Above 1 % | Error, file | Error, solved lambda | Runs with a larger error |
|---|---|---|---|---|---|
| 5 | 144 | 128 | 28.5 % | 4.1 % | 2 |
| 8 | 128 | 98 | 12.7 % | 1.2 % | 0 |

3.5 MeV alphas lost of 2048 within 10 ms, in canonical flux and in Boozer coordinates. All but
the first file were solved with VMEC++. The runs of a row start the same alphas:

| Equilibrium | Modes m < | Radial current | Flux | Boozer | Flux, solved lambda | Boozer, solved lambda |
|---|---|---|---|---|---|---|
| Landreman-Paul QA, published | 5 | 3.4 % | 151 | 152 | 112 | 111 |
| with more modes | 8 | 0.4 % | 113 | 113 | | |
| with more modes | 11 | 0.3 % | 114 | 114 | | |
| QA, beta = 0.5 %, with the published modes | 5 | 2.7 % | 243 | 263 | 193 | 195 |
| with more modes | 8 | 0.5 % | 198 | 198 | | |
| with more modes | 11 | 0.3 % | 205 | 205 | | |

The radial current of the first three rows is the average over the volume. The rows with beta = 0.5 %
and the 1 % limit of the table before use the average over the angles, which gives 3.6 % in the first row.

## Equilibria in memory

`mesh_equilibrium_t%set_state` takes the arrays of a `wout` file from a running
solver. `register_equilibrium(name, eq)` makes any `equilibrium_t` available
under a name that every reader accepts in place of a file, until
`release_equilibrium(name)`.

## Derivatives

`libneo_boozer_spectrum` maps an equilibrium state to its Boozer spectrum on
given surfaces, with value, JVP and VJP behind the C contract `fortad.op.v1` of
[fortad](https://github.com/lazy-fortran/fortad). The state is

    x = (rmnc, zmns on s_j = j/(ns - 1), lmns, iotas on s_(j-1/2), phiedge)

in the conventions of a VMEC `wout` file, and the result (|B|, nu, |grad s|)_mn,
iota, B_phi and B_theta. The shared library `libneo_operations` exports it.

In Python, `libneo.equilibrium` connects it to solvers that run in the same
process:

```python
from libneo.equilibrium import boozer_transform, desc_state, milca_state, vmecpp_state

spectrum = boozer_transform()

# DESC, derivative by JAX
state = desc_state(eq)
jax.grad(lambda p: loss(spectrum(state(p), [0.5], 16, 12)))(eq.params_dict)

# VMEC++ built with Enzyme, derivative by its implicit adjoint
def f(rbc, zbs):
    wout = vmecpp.run(vmec_input.model_copy(update={"rbc": rbc, "zbs": zbs})).wout
    return loss(spectrum(vmecpp_state(wout), [0.5], 16, 12))
jax.grad(f, argnums=(0, 1))(rbc, zbs)

# MILCA, derivative by its implicit adjoint, inputs in the modes of vmec_modes
solve = milca_state("libmilca_operations.so", nfp=2, mpol=6, ntor=3)
jax.grad(lambda *x: loss(spectrum(solve(*x), [0.5], 16, 12)), argnums=range(5))(
    edge_r, edge_z, iota, pressure, phiedge)
```

| Chain | Against differences of fourth order |
| --- | --- |
| state to spectrum, JVP | 7e-10 |
| state to spectrum, VJP against JVP | 9e-14 |
| DESC coefficients to spectrum | 1e-6 |
| VMEC++ boundary to spectrum | 5e-7 |
| MILCA boundary, profiles and flux to spectrum | 1e-10 |

- `desc_state` differentiates at the given coefficients. The force balance
  between them stays with DESC's constraints.
- VMEC++ differentiates with a fixed m = 1 poloidal gauge. A plain run leaves it
  free, which changes the discrete solution, and differences of plain runs deviate
  by 3e-5 from the gradient.
- MILCA and VMEC++ agree in |B|_mn to 2e-5 of the mean field on a two-period
  torus with a beta of about 1 % (101 surfaces in VMEC++, s = 0.3 and 0.7).
- The operation checks its input but not whether the state is in equilibrium.
- A solver without a derivative raises an error. Nothing is replaced by finite
  differences.
- Another solver needs only a function that returns a `State`.
