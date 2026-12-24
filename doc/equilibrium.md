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
