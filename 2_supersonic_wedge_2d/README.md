# Stage 2: Mach 2.5 flow over a 15° wedge with the KT-D2V9 model

The second stage takes the method to two dimensions and a steady supersonic flow: NASA's NPARC
supersonic wedge benchmark. Air at Mach 2.5 meets a 15° wedge and turns through a straight oblique
shock at 36.945°, behind which the flow is uniform at Mach 1.874. The exact solution comes from
oblique-shock theory. NASA's archive also holds solutions from its WIND code, a conventional
finite-volume Euler solver, on four grids (A to D). This solver is run on cells matched to each of
those grids, so the two codes are compared at the same resolution.

![Pressure, density, temperature and speed along x = 0.8 ft, all grids](final_results/all_grids_cut_x0.80.png)

## The solver

| Part | Choice |
|---|---|
| Kinetic model | Kataoka–Tsutahara D2V9 with their published constants, v₁ = 1, v₂ = 3, η₀ = 2: one rest particle, four axis particles at speed v₁, four diagonal particles at speed v₂ |
| Flux splitting | Lax–Friedrichs, one shared speed α = 2.12 (the largest particle velocity component) |
| Face values | WENO5-Z for each population; the nine populations share one set of nonlinear weights at each face, frozen after 2 flow-throughs so the steady state converges |
| Positivity | A limiter that falls back toward first order only where density or pressure would go negative |
| Time stepping | SSP-RK3 |
| Collision | Exact BGK relaxation in every stage |
| Run length | 10 flow-throughs from a uniform freestream |

**Euler limit.** The relaxation time τ = 5×10⁻⁶ is far below the time step (Δt ≈ 53τ on grid D and
339τ on grid A). The exact relaxation therefore returns the populations to the KT equilibrium every
stage, and the populations' sums obey the inviscid Euler equations, as WIND's variables do. The
shock's width comes from the scheme's numerical dissipation.

**Rotated frame.** The grid is turned 15° so the wedge face lies along its bottom edge and every cell
is a plain rectangle. The freestream enters 15° downward. Units are ρ₁ = p₁ = T₁ = 1.

| Grid | Cells (along × normal to the wall) | Cell size dx × dy (ft) | Run time |
|---|---|---|---|
| A | 63 × 35 | 0.0192 × 0.0169 | 0.5 min |
| B | 125 × 71 | 0.0096 × 0.0085 | 4 min |
| C | 249 × 141 | 0.0048 × 0.0042 | 19 min |
| D | 402 × 228 | 0.0030 × 0.0026 | 53 min |

## Results

All four grids against the exact solution. Every run reaches steady state, with the residual
|dρ/dt| between 1×10⁻¹² and 8×10⁻¹². The tables are in `final_results/summary.txt` and
`final_results/convergence_L2.txt`.

**Shock angle** (exact 36.945°): 36.947°, 36.948°, 36.944° and 36.945° on grids A to D.

**L2 error, % of exact.** "Ours" is this solver, "WIND" is NASA's code on the same grid. The order is
measured between grids C and D.

| Region and quantity | | A | B | C | D | Order C–D |
|---|---|---|---|---|---|---|
| Plateau behind the shock, pressure | ours | 0.251 | 0.128 | 0.0624 | 0.0309 | 1.47 |
| | WIND | 1.39 | 0.104 | 0.0379 | 0.0226 | 1.08 |
| Plateau behind the shock, density | ours | 0.236 | 0.105 | 0.0454 | 0.0233 | 1.40 |
| | WIND | 1.07 | 0.218 | 0.111 | 0.0469 | 1.81 |
| Plateau behind the shock, temperature | ours | 0.168 | 0.0633 | 0.0198 | 0.0115 | 1.15 |
| | WIND | 0.580 | 0.226 | 0.116 | 0.0441 | 2.03 |
| Whole region (shock included), pressure | ours | 7.51 | 5.49 | 3.94 | 3.11 | 0.49 |
| | WIND | 6.28 | 4.71 | 3.33 | 2.67 | 0.47 |
| Everything but the shock (wall included), density | ours | 0.276 | 0.172 | 0.117 | 0.0903 | 0.54 |
| | WIND | 1.15 | 0.254 | 0.168 | 0.135 | 0.46 |

- **Behind the shock:** the plateau error is lower than WIND's for density, temperature and speed on
  every grid; on grid D by 2.0, 3.8 and 2.2 times. For pressure it is lower on grid A only.
- **With the shock included:** WIND's error is lower, by 14% in pressure on grid D, because its
  shock is narrower: the 10–90% pressure rise along x = 0.8 ft spans 0.0059 ft here and 0.0047 ft
  in WIND. Both codes converge at order ½, the most a captured shock allows in L2.
- **At the wall:** both codes have a thin layer of error next to the wall. In the first 0.005 ft on
  grid D the mean density error is −0.71% here and −0.60% in WIND, at the correct pressure.

![Error along x = 0.8 ft, all grids](final_results/all_grids_error_x0.80.png)

The [methodology report](report/methodology.pdf) explains the model, the rotated frame, each step
of the scheme, how the error regions are defined and what the results mean.

## Files

| Path | What it is |
|---|---|
| `D2V9_Wedge_Solver.m` | **The solver**, one grid per call. Prints its errors and saves a `.mat` |
| `make_final_results.m` | Runs grids A–D on WIND-matched cells, then makes every table and figure in `final_results/` |
| `wedge_summary.m` | Per-grid results table → `summary.txt` |
| `convergence_L2.m` | L2 grid convergence → `convergence_L2.txt` and `convergence_L2.png` |
| `plot_wedge.m` | The figures |
| `cell_height.m`, `show_on_screen.m` | Small helpers used by the scripts above |
| `data/wind_benchmark.mat` | NASA WIND's solutions on grids A–D and the exact solution |
| `data/wall_{A,B,C,D}.csv` | WIND's values along the wall |
| `data/wedge_benchmark_plots.m` | Builds the two data files above from NASA's archive files |
| `final_results/` | The four runs `wedge_{A,B,C,D}.mat`, the two tables and the figures |
| `report/methodology.tex`, `.pdf` | The methodology report |
| `report/results_checks.m`, `shock_thickness.m`, `grid_comparison_figure.m` | Extra checks quoted in the report, with their output |

The figures in `final_results/` show this solver solid and WIND dashed, with each grid in its own
colour:

| Figure | Shows |
|---|---|
| `*_mach.png` | Mach number, this solver beside WIND; dashed line = exact shock |
| `*_cut_x0.80.png` | Pressure, density, temperature and speed along NASA's cut at x = 0.8 ft, against exact |
| `*_error_x0.80.png` | The same cut as % from exact; grey = within 4 cells of the exact shock |
| `convergence_L2.png` | L2 error against cell size in three regions, this solver and WIND |

The `all_grids_*` figures overlay every grid; the `grid_<G>_*` figures show one grid.

## Running

In MATLAB, from this folder:

```matlab
make_final_results               % tables and figures from the saved runs
make_final_results('B', true)    % run grid B alone (delete final_results/wedge_B.mat first)
D2V9_Wedge_Solver('B', struct('gridSet', 'wind'), 'test.mat')   % one run, any setting changed
```

`make_final_results` runs a grid only when its `.mat` is missing from `final_results/`. Section 1 of
the solver lists every setting.

**The benchmark data.** `data/` holds the values read from NASA's archive; the archive files
themselves are not included. To rebuild
`data/wind_benchmark.mat` and `data/wall_*.csv`, download the wedge01 and wedge02 archives from the
[NPARC wedge page](https://www.grc.nasa.gov/WWW/wind/valid/wedge/wedge.html) into
`data/nasa_source/`, run `data/wedge_benchmark_plots.m`, and copy the files it writes to
`data/benchmark_results/` up into `data/`.

## References

1. T. Kataoka and M. Tsutahara, *Phys. Rev. E* 69, 056702 (2004). KT-D2V9 model.
2. R. Borges, M. Carmona, B. Costa and W. S. Don, *J. Comput. Phys.* 227, 3191 (2008). WENO5-Z.
3. G.-S. Jiang and C.-W. Shu, *J. Comput. Phys.* 126, 202 (1996). WENO5-JS.
4. X. Y. Hu, N. A. Adams and C.-W. Shu, *J. Comput. Phys.* 242, 169 (2013). Positivity limiter.
5. C.-W. Shu and S. Osher, *J. Comput. Phys.* 77, 439 (1988). SSP-RK3.
6. V. Venkatakrishnan, *J. Comput. Phys.* 118, 120 (1995). Freezing limiters for steady state.
7. NPARC Alliance Validation Archive, "Supersonic Wedge Flow,"
   https://www.grc.nasa.gov/WWW/wind/valid/wedge/wedge.html
8. J. D. Anderson, *Modern Compressible Flow*, Ch. 4. Oblique shocks.
