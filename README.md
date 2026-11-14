# Phase drift in long symplectic simulations of an FPUT-β traveling wave

A small numerical experiment on one question. When a traveling wave on the periodic FPUT-β lattice is integrated for a long time, the error against the reference wave keeps growing. Is the wave changing shape, or is it only slipping in phase?

For this setup it is almost all phase. Over 1000 wave periods the wave ends up about 0.28 lattice sites away from where the reference speed puts it (the wavelength is 32 sites). Once that shift is removed, the relative L2 error stays below 5e-3 for the whole run.

![direct and aligned error](figures/direct_vs_aligned_error.png)

The state is saved four times per period and compared with the initial profile without moving it, so the direct error (blue) is of order one at the quarter-period and half-period samples. Its lower edge is the once-per-period error, which grows as the wave slips. The aligned error (orange) is what is left after the best translation is taken out.

![phase shift vs time](figures/phase_shift_vs_time.png)

The shift left over after subtracting the expected translation `c_ref * t`. It is close to a straight line, with slope about -9e-6 sites per unit time.

## Results

All runs use 1000 wave periods (final time about 3.1e4), wavenumber `k = pi/16`, and a speed 0.02 above the linear wave speed.

**Time step sweep** (`experiments/validate_time_step.m`)

| dt | drift rate | std. error | R² of linear fit | max aligned error | max relative energy error |
|---|---|---|---|---|---|
| 5e-3 | -9.479e-6 | 6e-9 | 0.9985 | 4.5e-3 | 1.9e-9 |
| 2.5e-3 | -9.147e-6 | 7e-9 | 0.9981 | 4.8e-3 | 5.3e-10 |
| 1.25e-3 | -9.064e-6 | 7e-9 | 0.9980 | 4.9e-3 | 1.4e-10 |
| 6.25e-4 | -9.044e-6 | 1.2e-8 | 0.9936 | 4.1e-3 | 2.1e-11 |

Each time dt is halved, the change in the drift rate shrinks by about a factor of 4 (3.3e-7, then 8.3e-8, then 2.0e-8), which is what a second-order method should give. The drift does not go to zero, though. It settles near -9.04e-6. So only a small part of the drift comes from the time stepping. The rest is a speed mismatch that is already there at small dt, and this repo does not identify where it comes from.

**Domain size** (`experiments/validate_repeats.m`)

Repeating the base period 1, 3, 5, or 7 times gives the same drift rate (-9.064e-6 at dt = 1.25e-3) and the same aligned error.

**Newton tolerance** (`experiments/validate_newton_tolerance.m`)

| relative tolerance | drift rate | max aligned error |
|---|---|---|
| 1e-6 | -9.357e-6 | 1.9e-1 |
| 1e-8 | -9.064e-6 | 4.9e-3 |
| 1e-10 | -9.064e-6 | 6.6e-3 |
| 1e-12 | -9.064e-6 | 5.5e-3 |

At 1e-8 and tighter the drift rate does not depend on the tolerance. At 1e-6 the drift is similar but the aligned error reaches 0.19, so with a loosely converged initial wave the shape does degrade by the end of the run.

The other figures (`energy_drift.png`, `drift_vs_dt.png`, `drift_vs_repeats.png`, `drift_vs_newton_tol.png`) are in `figures/`.

## Model

Periodic FPUT-β lattice with bond potential

```math
\phi(r) = \tfrac{1}{2} r^2 + \tfrac{1}{4} r^4
```

and equations of motion

```math
\ddot{x}_i = \phi'(x_{i+1} - x_i) - \phi'(x_i - x_{i-1}).
```

## Method

**Traveling wave.** One period of the wave is computed on 32 lattice sites with a Fourier spectral discretization of the traveling-wave equation. The nonlinear system is solved with a Newton-Krylov solver, continuing in the wave speed from the linear speed

```math
c_0 = \frac{\sqrt{2(1 - \cos k)}}{k}
```

up to `c_ref = c0 + 0.02`. The base period is then repeated to fill the lattice.

**Time integration.** Velocity Verlet (Störmer-Verlet), sampled four times per wave period.

**Diagnostics.**

- *Direct error*: relative L2 difference between the current displacements and the initial profile.
- *Aligned error*: the same difference after shifting the initial profile by the translation `s(t)` that minimizes it. Shifts smaller than one lattice site are done with FFT interpolation.
- *Drift rate*: unwrap `s(t)`, subtract the expected translation, and fit a line. The first 10% of samples are left out of the fit. The sign of the slope depends on the shift convention.
- *Energy*: `H = sum(v_i^2 / 2) + sum(phi(x_{i+1} - x_i))`, reported as relative change from the initial value.

## Repository layout

```text
src/           build_traveling_wave_frac.m, run_phase_drift_from_tw_frac.m, nsoli.m
experiments/   the three sweeps above and generate_figures.m
tests/         smoke_test.m
figures/       plots used in this README
archive/       earlier exploratory scripts
```

## Reproducing

From the repository root, in MATLAB:

```matlab
addpath('src')
run('experiments/validate_time_step.m')
run('experiments/validate_repeats.m')
run('experiments/validate_newton_tolerance.m')
run('experiments/generate_figures.m')
```

Each sweep writes a `.mat` and a `.csv` file with the numbers in the tables above. `generate_figures.m` reuses those files if they exist. The sweeps are long runs (the smallest time step is about 5e7 steps).

For a quick check that everything runs:

```matlab
run('tests/smoke_test.m')
```

Developed in MATLAB R2025a. Base MATLAB only, no toolboxes.

## Limitations

- One wave only: a single wavenumber, a single speed, and a single integrator. This is evidence for this setup, not a general statement about nonlinear lattices.
- The aligned error is small but it is not flat. It rises from about 1e-4 to about 4e-3 over the run.
- The drift is not perfectly linear. At dt = 1.25e-3 the fitted rate over the first half of the run (-9.26e-6) and the second half (-8.71e-6) differ by about 6%.

## Third-party code

`src/nsoli.m` is C. T. Kelley's Newton-Krylov solver from *Solving Nonlinear Equations with Newton's Method* (SIAM, 2003). It is included as-is and is not covered by the MIT license in this repository.

## Acknowledgements

Thanks to Patrick Sprenger for guidance on this project.
