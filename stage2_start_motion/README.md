# B-spline start motion

`jumpCount` selects the number of jumps (positive integer, default 2).
Each jump finishes its broad and narrow searches before the next jump starts.
All jumps share the configured timing bounds, control count, solver settings,
and start counts. Jump i targets horizontal speed i/jumpCount times the final
target speed. Every jump targets the same landing vertical velocity. Jump i
starts at leg angle `(i-1)/N * finalAngle` and leg length 0.27 m. Each
intermediate jump lands at the prescribed pose for the following jump; the
last jump lands at the saved gait pose, including its saved leg length.
Landing velocities are passed to the next jump and coordinates are translated
to its new contact point. Only the first jump starts from rest with
Fz=mg. Subsequent jumps start with zero force, followed by free force controls.
Both retain two equal initial controls (zero initial force derivative).

Each `jump_001`, `jump_002`, ... folder contains settings, checkpoints, results,
and plots/video. Resume with the parent run folder: completed jumps are reused,
and the interrupted jump resumes from its completed chunks. An infeasible jump
stops the sequence. The parent result.mat contains a `jumps` cell array and total
time/work. Per-jump results store sequenceTimeOffset and sequenceFootOffset for
reconstructing one world-coordinate motion. Old saved single-jump runs retain
their original settings and behavior.

Run `run_stage2_start_motion()` from the project root. A new target is selected
with `run_stage2_start_motion(struct('targetFolder','<stage1 B-spline log>'))`.
The target must have a feasible layout-4 result.mat. Its physical parameters
and initial COM height and velocity are used; horizontal world position is free.
The next contact is placed to reproduce the target COM-to-toe displacement.
Swing-leg trajectories and impact dynamics are not modeled.

The first jump's initial COM position is (0,0.27) m, initial leg angle is zero, and COM velocity
is zero. The existing exact EFLM equilibrium solver determines spring compression
and joint torque, including the unilateral preload stop. Compression is not fixed.
The first two controls are Fx=0 and Fz=mg. This also gives zero force derivative
and zero initial joint velocity. The last control is zero in both axes.

Use `overrides.controlCount=N` to choose the total controls per axis (integer
N>=4, default 11). Both axes use the same count. The first two and last controls
are fixed; the remaining N-3 controls per axis are optimization variables.
Variables are stance time, duty, N-3 horizontal force controls and N-3
nonnegative vertical shape controls. Vertical normalization removes one
independent degree of freedom. Resume retains the count in the saved settings.
For normalized time u and basis integral weights w, the vertical controls are
`[Fz0,Fz0,Az*z,0]`, with sum(z)=1. Fz0 is mg on the first jump and zero thereafter.
Az is solved from `T_st * sum(w_i*Fz_i) = m*(g*T + targetVz - initialVz)`, where T=T_st/D.
Horizontal impulse and landing height are nonlinear equalities. Vertical
landing velocity follows analytically from the vertical impulse. All terminal
residuals are reported; height is scaled by lengthScale and speed by 1 m/s.
The existing normalized constraintTolerance controls equality acceptance.

The objective is integral(|tauHip*qdotHip|+|tauKnee*qdotKnee|) over stance [J].
Joint, motor, spring, ground-clearance, minimum-period and friction constraints
are inherited from stage1. B-spline control cones enforce continuous GRF bounds;
mechanical checks use 121 broad and 1201 narrow/final stance nodes.

Timing and search defaults are edited in run_stage2_start_motion.m. Partial
overrides are merged with those defaults for new runs. Each jump checks the
necessary friction bound T >= (abs(targetVx-initialVx)/mu-targetVz+initialVz)/g.
The same lower bound is imposed explicitly during optimization. It follows from
the existing friction and impulse constraints, so it does not change the physical
feasible set. This inequality alone does not guarantee feasibility. Modify stanceTime/duty
triplets [lower upper initial] in a NEW run when changing the search bounds.

Start counts and save_interval apply separately to every jump.
Use `run_stage2_start_motion(struct('resumeFolder','<stage2 log>'))` to resume
with saved settings. Unfinished chunks use their saved starts; completed chunks
are reused. Narrow starts use the fixed box around the broad winner. Changing
settings on resume is rejected. Source and target-state snapshots are saved.
Results include trajectory/flight/summary CSV, plots, initial equilibrium,
terminal residuals, and the one-cycle dashboard video when video=true.
