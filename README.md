# Supersonic flow over a flat plate — Anderson Chapter 10

This repository solves the two-dimensional, laminar, compressible
Navier–Stokes equations for Mach-4 flow over a flat plate. It follows the
explicit MacCormack predictor–corrector formulation presented in Chapter 10
of John D. Anderson, Jr., *Computational Fluid Dynamics: The Basics with
Applications* (McGraw-Hill, 1995).

Two thermal boundary conditions are solved with the same numerical core:

- **Isothermal wall:** `Tw/Tinf = 1`.
- **Adiabatic wall:** `dT/dy = 0`, imposed with a second-order one-sided
  derivative by default.

## Why this version

The original two scripts duplicated nearly the entire solver and used the
same finite-difference directions for several outer flux derivatives and
their internal viscous derivatives. In Anderson's formulation, these
directions must be opposite. This repository:

- builds the `E` and `F` viscous fluxes separately;
- uses backward internal derivatives with the forward predictor;
- uses forward internal derivatives with the backward corrector;
- uses central cross-direction derivatives;
- normalizes every conservation residual with a fixed freestream scale;
- rejects and retries a time step if it produces a nonphysical state;
- avoids silently replacing failed cells with freestream values;
- compares both wall boundary conditions on the same figures;
- includes mass-balance, wall-heat-flux and smoke-test checks;
- uses the unmodified Chapter 10 update by default, without an added
  smoothing term that can create numerical boundary mass flux.

## Quick start

1. Open MATLAB in the repository folder.
2. Run:

```matlab
run_comparison
```

The script solves both cases, prints a comparison table, stores
`results/comparison_results.mat`, and writes the figures to `results/figures/`.

For a short installation and boundary-condition check, run:

```matlab
run(fullfile('tests','run_smoke_test.m'))
```

No MATLAB toolboxes are required.

## Default problem

| Quantity | Value |
|---|---:|
| Freestream Mach number | 4.0 |
| Freestream temperature | 288.16 K |
| Freestream pressure | 101325 Pa |
| Plate length | 1e-5 m |
| Ratio of specific heats | 1.4 |
| Prandtl number | 0.71 |
| Grid | 70 x 70 |
| Courant coefficient | 0.50 |

The vertical domain is placed at five estimated boundary-layer thicknesses,
where `delta = 5*L/sqrt(Re_L)`. All arrays use `(x,y)` indexing.

## Governing formulation

The conservative equations are

```text
dU/dt + dE/dx + dF/dy = 0,
```

with `U = [rho, rho*u, rho*v, Et]`. The fluxes include Newtonian viscous
stresses, Fourier heat conduction, Sutherland viscosity and
`k = mu*cp/Pr`.

The pseudo-time solution is marched to a steady state. The reported
residuals are maximum conservative-state changes normalized with fixed
freestream reference values; they are convergence measures rather than
discretized-equation defect residuals.

## Boundary conditions

| Boundary | Conditions |
|---|---|
| Inlet | Freestream `u`, `v`, `p`, `T` |
| Upper boundary | Freestream `u`, `v`, `p`, `T` |
| Plate | No slip/no penetration; pressure extrapolated from the interior |
| Isothermal plate | `T = Tw` |
| Adiabatic plate | `(-3*T1 + 4*T2 - T3)/(2*dy) = 0` |
| Outlet | Second-order linear extrapolation |
| Leading-edge corner | `u = v = 0`, `p = pinf`, `T = Tinf` |

If a pressure or temperature extrapolation becomes nonphysical, the code
falls back locally to first-order extrapolation and reports the total count.
Interior nonphysical states are never clipped; the time step is reduced and
retried instead.

## Numerical controls

Edit `defaultFlatPlateConfig.m` or override fields in `run_comparison.m`.
Important options are:

```matlab
cfg.grid.nx = 70;
cfg.grid.ny = 70;
cfg.numerics.cfl = 0.50;
cfg.numerics.tolerance = 1e-6;
cfg.numerics.artificialDissipation = 0.0;
cfg.wall.adiabaticOrder = 2;
```

The default `artificialDissipation = 0` gives the unmodified MacCormack
update used for the Chapter 10 comparison. A small positive value can damp
leading-edge odd-even oscillations, but the simple Laplacian filter acts as
an additional numerical flux at the domain boundaries. Consequently, the
reported physical inlet/outlet mass-flow mismatch may increase when the
filter is enabled.

Set `adiabaticOrder = 1` to impose `Twall = T2`, which is the common
first-order Chapter 10 reproduction. The default second-order condition is
more consistent with the wall heat-flux calculation.

## Output interpretation

The comparison includes:

- surface pressure;
- trailing-edge pressure, temperature, velocity and Mach profiles;
- wall temperature and heat flux;
- skin-friction coefficient;
- residual histories;
- Mach and temperature contours.

For the isothermal case, the wall temperature remains fixed while viscous
heating creates a temperature rise within the boundary layer. For the
adiabatic case, wall heat flux should be approximately zero and the wall
temperature rises toward the recovery temperature.

## Verification

The repository performs numerical consistency checks, but it does not include
digitized values from the copyrighted textbook figures. Before using the code
for research, perform grid/CFL refinement and compare the profiles with
Figures 10.10–10.15 in Anderson.

For the default 70 x 70 configuration, an independent numerical mirror of
the MATLAB update produced physical inlet/outlet mass-flow mismatches of
approximately 0.69% for the isothermal wall and 0.73% for the adiabatic wall,
both below the configured 1% validation limit. Small platform-dependent
differences are expected.

## Reference

John D. Anderson, Jr., *Computational Fluid Dynamics: The Basics with
Applications*, McGraw-Hill, 1995, Chapter 10.

## License

Released under the MIT License. Anderson's textbook and its figures are not
distributed with this repository.
