# Stage 1: Sod shock tube with the KT-D1V5 model

The first stage tests the discrete Boltzmann method on the Sod shock tube. That problem has an exact
solution with all three kinds of compressible wave in it: a rarefaction, a contact discontinuity
and a shock. This makes it possible to measure the error, not only to judge the plots by eye.

| State | Density ρ | Velocity u | Pressure p |
|---|---|---|---|
| Left of the diaphragm | 1.000 | 0 | 1.0 |
| Right of the diaphragm | 0.125 | 0 | 0.1 |

The tube is 20 units long with the diaphragm at x = 10. The run ends at t = 0.15, before any wave
reaches a boundary.

## The solver

| Part | Choice |
|---|---|
| Kinetic model | Kataoka–Tsutahara D1V5: five velocities, c = −3, −1, 0, 1, 3; η₀ = 1.75 |
| Collision | BGK, relaxation time τ = 5×10⁻⁶ |
| Transport | Cell-centred finite volume with upwind fluxes for each population |
| Face values | MUSCL reconstruction with a generalized minmod limiter, θ = 1.2 |
| Time stepping | SSP-RK3 |
| Boundaries | Transmissive |

D1V5 names the velocity model (one dimension, five velocities). It does not make this a lattice
Boltzmann code. The populations move through cell faces as fluxes, so they do not have to land on
a neighbouring node each step, and the cell size and time step are independent.

## Results

### Grid convergence

Five grids, 3,125 to 50,000 cells, with τ, CFL and θ fixed. The L1 density error falls from
2.5×10⁻⁴ to 2.5×10⁻⁵. The L2 order is about ½, which is what the shock and contact allow: a
captured discontinuity is a few cells wide on every grid, so it limits the L2 rate.

![L2 error against grid spacing](d1v5/results/d1v5_gminmod_L2_convergence_theta1p20_tau5e-06_CFL0p025_plot.png)

### Limiter choice

Five limiters on the same 6,250-cell grid. Minmod is stable but smears the waves. MC is sharper but
overshoots the temperature at the contact. Two hybrids switched between the two. Generalized minmod
blends them with one parameter θ (θ = 1 is minmod, θ = 2 is MC).

| Limiter | L1 error, density | Temperature overshoot |
|---|---|---|
| Minmod | 1.68×10⁻⁴ | 4.5×10⁻⁴ |
| MC | 1.06×10⁻⁴ | 6.7×10⁻³ |
| Population hybrid | 1.34×10⁻⁴ | 2.6×10⁻³ |
| Macroscopic hybrid | 1.64×10⁻⁴ | 6.2×10⁻⁴ |
| **Generalized minmod, θ = 1.2** | **1.30×10⁻⁴** | **1.6×10⁻³** |

θ = 1.2 was kept: 23% less density error than minmod, and an overshoot 4 times smaller than MC's
that shrinks further as the grid is refined.

![Five limiters against the exact solution](d1v5/results/d1v5_limiter_history_Nx6250_tau5e-06_CFL0p025_fig1.png)

### Time schemes

With SSP-RK3 the collision term limits the time step to τ/4, so every grid needs 120,001 steps. The
study in [`d1v5_timescheme/`](d1v5_timescheme) treats the collision implicitly, which removes that
limit, and compares three schemes with the original on all five grids.

- **IMEX-SSP2** keeps the original's error to within about 1% on every grid and variable, at
  CFL 0.5. It is 1,331 times faster on 3,125 cells and 101 times faster on 50,000 cells.
- Reusing the equilibrium from the implicit stages halves the equilibrium evaluations with the
  same result to 10⁻¹³.
- The scheme stays within 1% of the original error up to CFL 0.625, the TVD limit for this limiter.
- IMEX Euler gave lower error at some CFL values, but it is first order in time and the error
  changed by up to 30% with the time step, so it was not adopted. Strang splitting doubled the
  error.

![SSP-RK3 against IMEX-SSP2 on 3,125 cells](d1v5_timescheme/results/compare_Nx3125.png)

## Files

| Path | What it is |
|---|---|
| `d1v5/d1v5_sodshock_muscl_MC_RK3.m` | **The solver.** A script; settings are at the top (default 20,000 cells) |
| `d1v5/run_d1v5_gminmod_L2_convergence.m` | Runs the five-grid convergence study and makes the table and plot |
| `d1v5/d1v5_sodshock_limiter_history_comparison.m` | Runs the five limiters on 6,250 cells and compares them |
| `d1v5/results/` | Convergence and limiter tables (CSV, MAT) and figures |
| `d1v5/results/runs/` | The saved convergence runs, one per grid |
| `d1v5_timescheme/d1v5_sod_timescheme.m` | The same solver as a function with a choice of time scheme |
| `d1v5_timescheme/run_timescheme_study.m` | Runs the schemes on the five grids against the saved runs |
| `d1v5_timescheme/compare_rk3_vs_imex.m` | SSP-RK3 and IMEX-SSP2 side by side on one grid |
| `d1v5_timescheme/plot_cflsweep.m` | Figure of the CFL sweep |
| `d1v5_timescheme/solution_diagnostics.m` | Error norms and overshoot measures shared by every run |
| `d1v5_timescheme/results/` | Tables and figures of the time-scheme study |
| `report/d1v5_solver_simple_guide.pdf` | Plain-language guide to the solver and its results |
| `report/d1v5_solver_mathematics.pdf` | Full report: kinetic model, Chapman–Enskog analysis, exact Sod solution, MUSCL and TVD theory, SSP-RK3, results |

## Running

In MATLAB, from `d1v5/`:

```matlab
d1v5_sodshock_muscl_MC_RK3                 % one run with the default settings
convergenceTable = run_d1v5_gminmod_L2_convergence;   % uses the saved runs in results/runs/
d1v5_sodshock_limiter_history_comparison   % limiter comparison
```

From `d1v5_timescheme/`:

```matlab
compare_rk3_vs_imex                        % original against IMEX-SSP2 on 3,125 cells
T = run_timescheme_study({'imex_ssp2_fast'}, 0.5, [3125 6250], 'test');
```

Single runs on the original scheme take from 4 minutes (3,125 cells) to 54 minutes
(50,000 cells). The convergence driver reuses a saved run whenever its settings match.
