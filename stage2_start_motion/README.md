# B-spline start motion

New runs derive the initial height for each candidate:

Before optimization, every jump prints its prescribed initial and target
velocities, shared duty range, necessary period, ballistic flight upper bound,
and the resulting stance-time interval. The intermediate landing height is
unknown until the following jump has been solved, so the advance display uses
a conservative geometric height ceiling and says so. The exact interval is
printed and applied just before that jump starts. Within each
jump the admissible stance time is coupled to duty by
`D*minPeriod <= T_st <= D/(1-D)*maxFlight`. There is no user-specified
stance-time envelope in new runs. Start points are sampled inside
this wedge and the two inequalities are imposed during optimization. Saved
legacy runs retain their stored time bounds.

    h0 = targetZ - initialVz*T - integral((T-t)*Fz(t), 0, T_st)/m + g*T^2/2
    r0 = h0/cos(initialAngle)
    x0 = -r0*sin(initialAngle)

The time-weighted force integral is evaluated exactly from the spline operators:
`T_st*((T-T_st)*I + T_st*J)*cz`, where `I=integral(B(u))` and
`J=integral((1-u)*B(u))` on [0,1]. A plain force impulse cannot replace this
position term. Initial height must be positive. Existing geometry, joint,
spring and torque constraints also apply to the derived initial posture.
The first jump's static equilibrium is solved as part of each trajectory
evaluation; it is not fixed at the reference leg length.

Each jump minimizes `CoT + ((r0-r_ref)/r_ref)^2`, with equal weights.
`CoT=integral(sum(abs(tau.*qdot)))/(m*g*distance)`, using positive horizontal
COM displacement over the whole jump and stance joint work. Set
`overrides.r_ref=0.27` to change the reference length in meters. This is a soft
preference, not a hard length bound. Each jump is optimized separately; this
does not minimize the total sequence CoT jointly or guarantee that the
already selected later jump is reachable from an earlier one.

The preceding jump lands at the derived initial x/z of the following jump.
Results are stored in chronological order despite reverse optimization.
Legacy checkpoints without `deriveInitialHeight` keep the old forward order,
fixed initial length and absolute-work objective. Start a new run to use the
new formulation.

`jumpCount` selects the number of jumps (positive integer, default 2).
New runs optimize in reverse order: jump N (broad then narrow), N-1, ..., 1.
All jumps share the configured timing bounds, control count, solver settings,
and start counts. Jump i targets horizontal speed i/jumpCount times the final
target speed. Every jump targets the same landing vertical velocity. Jump i
starts at leg angle `(i-1)/N * finalAngle` and an analytically derived leg length. Each
intermediate jump lands at the prescribed pose for the following jump; the
last jump lands at the saved gait pose, including its saved leg length.
Velocity targets follow the prescribed schedule and coordinates are translated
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

The first jump's initial COM position is (0,h0), initial leg angle is zero, and COM velocity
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
Horizontal impulse is a nonlinear equality. Landing height is satisfied analytically. Vertical
landing velocity follows analytically from the vertical impulse. All terminal
residuals are reported; height is scaled by lengthScale and speed by 1 m/s.
The existing normalized constraintTolerance controls equality acceptance.

Stance absolute joint work is integral(|tauHip*qdotHip|+|tauKnee*qdotKnee|) [J];
the new objective uses this work in CoT and adds the normalized length penalty above.
Joint, motor, spring, ground-clearance, minimum-period and friction constraints
are inherited from stage1. B-spline control cones enforce continuous GRF bounds;
mechanical checks use the configured broad and narrow stance nodes (both
1201 by default).

Duty and search defaults are edited in run_stage2_start_motion.m. Partial
overrides are merged with those defaults for new runs. Each jump checks the
necessary friction bound T >= (abs(targetVx-initialVx)/mu-targetVz+initialVz)/g.
The same lower bound is imposed explicitly during optimization. It follows from
the existing friction and impulse constraints, so it does not change the physical
feasible set. This inequality alone does not guarantee feasibility. Change the
duty triplet [lower upper initial] in a NEW run to alter the time search domain;
stance time is derived automatically.

Start counts and save_interval apply separately to every jump.
Use `run_stage2_start_motion(struct('resumeFolder','<stage2 log>'))` to resume
with saved settings. Unfinished chunks use their saved starts; completed chunks
are reused. Narrow starts use the fixed box around the broad winner. Changing
settings on resume is rejected. Source and target-state snapshots are saved.
Results include trajectory/flight/summary CSV, plots, initial equilibrium,
terminal residuals, and the one-cycle dashboard video when video=true.
