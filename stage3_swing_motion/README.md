# Stage3 swing initial guesses

Run from the repository root:

```matlab
[result,folder] = run_stage3_swing_motion(struct( ...
    'sourceFolder','FULL_PATH_TO_COMPLETED_STAGE2_FOLDER'));
```

The source must contain a complete, valid `result.mat`. Its saved targetFolder
selects the periodic gait. Each stage2 flight is generated, followed by one
periodic flight. Outputs are separate MAT/CSV files and a combined result.mat.
Inspect `result.valid` and each swing's maxViolation before using the guesses.

Defaults: 12 cubic open-uniform B-spline controls per coordinate, 121 broad
nodes, 1201 narrow and verification nodes, minimum foot height 0 m, footMass
1 kg, and weights [0 0 1]. These settings are available in the overrides structure. All three
weights are dimensionless. No multibody dynamics or impact solve is performed.

Coordinates are actual hip-to-contact distance l and angle theta measured from
downward vertical towards positive x. They are not the virtual spring-reference
leg coordinates used in some stage1 output fields. The point foot is at
[l*sin(theta), -l*cos(theta)] relative to the hip.

Endpoint l/theta values and first two derivatives come from the adjacent fixed
contact stance states. Six linear boundary equations per coordinate are eliminated
with a nullspace basis. Consequently the first/last three controls are determined
by the clamped knot sequence; the remaining controls are optimized. This selection
matches the next stance derivatives and currently produces zero absolute foot
velocity at touchdown. No impact velocity constraint or impact cost is added;
pre/post touchdown velocities are exported separately.

The hip follows the saved ballistic trajectory. Links are massless and a point
mass is placed at the foot. Spring displacement is a smooth prescribed transition
between the adjacent stance endpoint values, not a dynamic spring solution.
The exact EFLM geometry maps l/theta/s to joint angles. Joint velocities and
accelerations use numerical derivatives; foot acceleration uses analytic spline
derivatives. Endpoint derivatives are exact for l/theta, not for these numerical
joint derivative arrays.

With relative foot acceleration a_rel and foot Jacobian J, tau=J'*m*a_rel.
Gravity cancels the prescribed ballistic hip acceleration. These torques omit
link inertias, passive spring generalized forces, and body recoil; they are a
surrogate for generating the later multibody initial guess.

Let L=parameters.lengthScale, t_ref=sqrt(L/g), tau_ref=m*g*L, and
H_ref=m*L^2/t_ref. The objective is the integral over dt/t_ref of:

    w1 * sum((qdd*t_ref^2).^2)
  + w2 * sum((tau/tau_ref).^2)
  + w3 * (m*l^2*theta_dot/H_ref)^2

The default objective minimizes only the foot's angular momentum about the hip
in this point-mass model. Shortening the leg lowers this term at a given angular
speed. Set weights to [1 1 1] to also penalize joint acceleration and torque.
It does not enforce whole-robot angular momentum conservation. Normalization
makes the reference foot mass cancel from the objective, while exported torques
remain proportional to it. Joint angle/speed limits, geometry closure, positive
leg length, bounded angle, and foot nonpenetration are checked at sample nodes.
Between-node feasibility is not guaranteed.
