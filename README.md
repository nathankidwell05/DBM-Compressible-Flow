# Discrete Boltzmann Method for Compressible Flow

MATLAB solvers that compute compressible gas flow with a discrete Boltzmann method (DBM), checked
against exact solutions. The work goes in two stages: a one-dimensional shock tube, then
two-dimensional supersonic flow over a wedge. The 2D results are also compared with NASA's WIND code
on the same grids.

Nathan Kidwell, Embry-Riddle Aeronautical University.

<p align="center">
  <img src="2_supersonic_wedge_2d/final_results/grid_D_mach.png" width="900"
       alt="Mach number over the 15 degree wedge on the finest grid, this solver beside NASA WIND">
</p>
<p align="center"><em>Mach 2.5 flow over a 15° wedge on the finest grid: this solver (left) and
NASA's WIND (right), drawn with the wedge face along the bottom edge.</em></p>

## Research path

```mermaid
flowchart TD
    A["<b>Stage 1: 1D Sod shock tube</b><br/>KT-D1V5 model, 5 velocities<br/>MUSCL + generalized minmod, SSP-RK3"]
    B["<b>Grid convergence and limiter study</b><br/>5 grids, 3,125 to 50,000 cells<br/>5 limiters compared"]
    C["<b>Time-scheme study</b><br/>IMEX-SSP2: same accuracy,<br/>100 to 1,300 times faster"]
    D["<b>Stage 2: 2D supersonic wedge</b><br/>KT-D2V9 model, 9 velocities<br/>WENO5-Z, SSP-RK3, exact collision"]
    E["<b>Validation</b><br/>Exact oblique-shock solution<br/>and NASA WIND on grids A to D"]
    A --> B --> C --> D --> E
```

| Stage | Problem | What it established | Folder |
|---|---|---|---|
| 1 | Sod shock tube (1D) | The kinetic model, finite-volume transport and error measurement work against an exact solution | [`1_sod_shock_tube_1d`](1_sod_shock_tube_1d) |
| 1b | Same problem, new time schemes | The collision term does not need to set the time step; the step can be hundreds of times the relaxation time | [`1_sod_shock_tube_1d/d1v5_timescheme`](1_sod_shock_tube_1d/d1v5_timescheme) |
| 2 | Mach 2.5 flow over a 15° wedge (2D) | The method extended to two dimensions and a steady supersonic flow, measured against the exact solution and an established Euler code | [`2_supersonic_wedge_2d`](2_supersonic_wedge_2d) |

What carried from stage 1 to stage 2:

- **The Kataoka–Tsutahara kinetic models.** D1V5 in 1D and D2V9 in 2D, both from the same paper,
  both with equilibria whose moments give the Euler equations.
- **Finite-volume transport.** Each particle population moves through cell faces with an upwind
  flux. The velocity set is a model of the gas, not a lattice, so cell size and time step are
  chosen independently.
- **A relaxation time far below the time step.** The time-scheme study showed the collision
  term can be treated implicitly. The wedge solver applies the exact relaxation instead, with time
  steps of 53 to 339 relaxation times.
- **Error measured against exact solutions,** by region (smooth flow, shock, wall) and over grid
  refinement.

## What a discrete Boltzmann method is

Instead of solving the Euler equations for density, velocity and pressure directly, the solver
tracks a small set of particle populations *f<sub>i</sub>*, each moving at a fixed velocity
**c**<sub>*i*</sub>. Every population obeys the BGK kinetic equation

&nbsp;&nbsp;&nbsp;&nbsp;∂*f<sub>i</sub>*/∂*t* + **c**<sub>*i*</sub>·∇*f<sub>i</sub>* = (*f<sub>i</sub>*<sup>eq</sup> − *f<sub>i</sub>*)/τ

The populations stream along their velocities and relax toward an equilibrium
*f<sub>i</sub>*<sup>eq</sup> over the time τ. Density, momentum and energy are sums over the
populations. Kataoka and Tsutahara chose the velocities and the equilibrium so that, as τ goes to
zero, these sums obey the compressible Euler equations. Every step of both solvers acts on the
populations; the flow variables are only read out of them.

## Final results

### Stage 2: supersonic wedge (grid D, the finest)

Errors are percent of the exact value. The plateau is the uniform flow region behind the shock.

| Measure | This solver | NASA WIND |
|---|---|---|
| Shock angle (exact 36.945°) | 36.945° | — |
| Plateau L2 error, pressure | 0.031 | 0.023 |
| Plateau L2 error, density | 0.023 | 0.047 |
| Plateau L2 error, temperature | 0.012 | 0.044 |
| Plateau L2 error, speed | 0.014 | 0.030 |
| Whole region (shock included), pressure | 3.11 | 2.67 |
| Shock width, 10–90% pressure rise at x = 0.8 ft | 0.0059 ft | 0.0047 ft |

- **Behind the shock** this solver is more accurate than WIND for density, temperature and speed on
  every grid. WIND is more accurate for pressure on grids B to D.
- **With the shock included,** WIND's error is lower because its captured shock is narrower. Both
  codes converge at order ½, the most a captured shock allows in the L2 norm.
- **Every run reaches steady state,** with the residual at round-off (10⁻¹²).

<p align="center">
  <img src="2_supersonic_wedge_2d/final_results/convergence_L2.png" width="820"
       alt="L2 error against cell size for this solver and WIND, in three regions">
</p>

### Stage 1: Sod shock tube

<p align="center">
  <img src="1_sod_shock_tube_1d/report/G06_finest_solution.png" width="760"
       alt="Sod shock tube solution on 50,000 cells against the exact solution">
</p>
<p align="center"><em>Density, velocity, pressure and temperature on 50,000 cells (dashed)
against the exact solution (solid), with the pointwise error on the right.</em></p>

- The L1 density error falls from 2.5×10⁻⁴ to 2.5×10⁻⁵ as the grid goes from 3,125 to 50,000
  cells.
- Generalized minmod with θ = 1.2 sits between minmod and MC: 23% less density error than minmod,
  and a temperature overshoot 4 times smaller than MC's.
- IMEX-SSP2 matches the original scheme's error to within about 1% and takes 853 times larger
  time steps.

## Repository layout

```text
1_sod_shock_tube_1d/
├── d1v5/                  solver, grid-convergence and limiter studies, saved runs
├── d1v5_timescheme/       time-scheme study (SSP-RK3 against IMEX)
└── report/                plain-language guide and full mathematical report (PDF)
2_supersonic_wedge_2d/
├── D2V9_Wedge_Solver.m    the solver
├── make_final_results.m   runs grids A-D and makes every table and figure
├── data/                  NASA WIND solutions on grids A-D
├── final_results/         saved runs, tables and figures
└── report/                methodology report (LaTeX source and PDF) and its checks
```

Each stage folder has its own README with how to run it and what each file does. The code was
written and run in MATLAB R2024b.

## References

1. T. Kataoka and M. Tsutahara, "Lattice Boltzmann method for the compressible Euler equations,"
   *Phys. Rev. E* 69, 056702 (2004).
2. G. A. Sod, "A survey of several finite difference methods for systems of nonlinear hyperbolic
   conservation laws," *J. Comput. Phys.* 27, 1 (1978).
3. C.-W. Shu and S. Osher, *J. Comput. Phys.* 77, 439 (1988). SSP Runge–Kutta.
4. R. Borges, M. Carmona, B. Costa and W. S. Don, *J. Comput. Phys.* 227, 3191 (2008). WENO5-Z.
5. NPARC Alliance Validation Archive, "Supersonic Wedge Flow,"
   https://www.grc.nasa.gov/WWW/wind/valid/wedge/wedge.html
