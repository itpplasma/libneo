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
