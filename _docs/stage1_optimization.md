# Stage1 periodic gait optimization

Run `run_stage1_optimization()` from the project root. The horizontal and vertical ground reaction forces use open uniform cubic B-splines with zero endpoint forces and 11 controls per axis by default. The stance time is an independent variable. Horizontal net impulse is zero, and vertical impulse balances gravity over the full period.

New runs save to `_logs/stage1_point_mass/<timestamp>`. The selected controls are written to `grf_x_controls.csv` and `grf_z_controls.csv`.

Use `run_stage1_optimization(struct('resumeFolder',folder))` to resume a compatible checkpoint. Add `'finishBroadEarly',true` to start the narrow search using completed broad trials. Older B-spline logs can keep their original folder names and saved settings. Restore compatible code from Git history for retired formulations. Logs retain settings and results but no longer store source copies.
