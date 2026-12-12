# Data dictionary and manuscript crosswalk

All values are dimensionless unless stated otherwise. The CSVs in `results/` are unchanged copies of the archived V2 numerical results. Empty replay fields indicate that replay was not performed for that grid; they do not mean zero error.

| File | Contents | V2 use |
|---|---|---|
| `AMO07_grid_results.csv` | 24 joint space/time refinement cases; independent BDF replay on the finest primary grid of each family | Table 2, Fig. 2(a) |
| `AMO07_sqp_results.csv` | 18 reduced-space SLSQP optimization runs, six starts per configuration | Table 1 |
| `AMO07_counter_trace.csv` | Discrete two-mode R=1 trajectory on the finest primary grid | Supporting data |
| `AMO08_margin_results.csv` | 12 positive-margin calculations with sampled BDF replay | Table 3, Fig. 2(b) |
| `AMO09_certificate_R1.0_eps0.02.csv`, `AMO09_certificate_R3.0_eps0.02.csv` | Aggregate interval residual and error bounds | Table 4 |
| `AMO09_schedule_R1.0_eps0.02.csv`, `AMO09_schedule_R3.0_eps0.02.csv` | Exact rational knot times and normalized coefficient reductions | Fig. 3 and certification |

Figure 1 is generated analytically by `code/generate_figures.py`. Figures 2 and 3 use archived CSVs. Figure order above follows V2. No fabricated time-cell certificate traces are supplied; the original certifier exports aggregate bounds, not per-cell decay envelopes.

## Column definitions

- `kind`: analytical two-mode (`counter`), thermal preparation (`prepared`), principal eigenfunction (`eigen`), or polynomial initial-rate profile (`flat`).
- `n`: number of spatial intervals; `dt`: time step; `B1`, `B2`: starting and target Robin coefficients; `R`: rate bound; `T`: first discrete completion time; `area`: trapezoidal integral of coefficient surplus above B2; `sec`: recorded computation time (hardware-dependent).
- `max_surface_inc`, `max_state_inc`: maximum discrete increases in the deficit at the surface or any spatial node (initialized at zero); `max_final_rate`: maximum semidiscrete time derivative at completion. `replay_rise`: cumulative sampled increase from a running minimum; `replay_max_inc`: maximum consecutive sampled increment; `replay_success`: integrator success, not proof of feasibility.
- SQP `start`: initialization index; `objective`, `greedy_objective`: discrete coefficient-surplus objective; `min_constraint`: minimum inequality slack; `max_path_diff`: largest absolute coefficient difference from greedy; `iterations`: SQP iterations; `success`: optimizer status.
- `epsilon`: imposed relative decay margin; `wait`: initial constant-coefficient interval; `min_q_active`, `min_q_after`: sampled minimum relative decay during reduction and afterwards; `max_drawup`: sampled cumulative reversal; `max_abs_rate`: maximum discrete reduction rate. A negative `min_q_active` indicates a failed derivative check, even if sampled drawup is zero.
- Schedule knots: time = `time_numerator/time_denominator`; normalized reduction d = `fraction_numerator/fraction_denominator`. Interpolate d linearly, use B(t)=B1-(B1-B2)d(t), and keep B2 constant after the last knot. For these schedules B1=17/(9(mu)^2), mu=pi/2, B2=1/2.
- Certificate `modes`: spectral cutoff; `substeps`: interval subdivisions per schedule cell; `max_rate`: upper bound on actual reduction rate; `flux_residual_u`, `flux_residual_p`: upper bounds on Robin flux residuals; `error_u`, `error_p`: maximum-principle error allowances; `min_approx_p`: lower bound on approximate boundary decay during reduction; `certified_lower_p`: lower bound for exact decay; `certified`: implementation's verdict, conditional on its interval-arithmetic assumptions.

The source archive records numerical failures and negative replay values rather than filtering them out. The certificates concern two schedules for one initial-state family, not the whole set of replay cases.
