# Sagittal running

Run `python train_run.py --max_iteration 2000 --save_interval 50` here. Logs and PPO zip files go to runs_cpg/<timestamp>. One update collects 500 actions at 100 Hz. A fall resets immediately. Episode timeout is 6 ? target speed in seconds. The first 2 ? target speed seconds allow acceleration and carry no speed reward. The average-speed window starts after that interval. At 0.5 m/s, the trial lasts 3 s and the first 1 s is acceleration. Only post-acceleration steps at the cap count toward promotion. Require 3 s of tracking or the entire remaining interval if shorter, with at least 3 s total survival.

RunEnv uses biped.xml with two slides and one pitch hinge through CAD (0,-0.01255,0.1145) m. World X is forward, Z up. Reset uses 0.27 m leg reach, 0.12 rad forward pitch, zero speed and phases 0 and pi. Only the four hip/knee motors are driven. Joint bounds, TN envelope, speed cutoff and gas spring forces follow jump_env. Floor contacts use cylinders at joint sites.

CPG-RL equations 3?4 with no yaw. Action order is left/right amplitude setpoints [1,2], then left/right frequency [0,4.5] Hz. At 1 kHz, a=150, x=-0.09(r-1)cos(theta), z=-0.27+g sin(theta), g=0.045 m in swing and 0.012 m in stance. Nominal spring four-bar IK and PD (55,1.2) generate requests. TN clipping occurs every 0.125 ms. The 26 observations include command, slide and pitch rates, pitch, height, motor states, contacts and oscillator states.

Reward per action uses 2 exp(-(speed error/0.35)^2) + 0.45 cos(pitch) + 0.15 for single support minus 0.04 pitch rate squared and 0.0005 sum of squared torques. Failure costs 12. Non-foot ground contact, height below 0.15 m, absolute pitch above 0.85 rad, motor overspeed or limit excess over 0.5 degree terminate. Speed uses up to 0.25 s of pivot displacement.

Promotion requires completing the entire maximum-command trial without failure and maintaining at least 80% of the command at every post-acceleration step. The cap increases by 0.5 m/s. Half of commands use the cap and the rest are uniform from zero to the cap.

Continue the newest saved run with `python train_run.py --continue --max_iteration 2000 --save_interval 50`. The iteration count adds 500 control steps per iteration. The checkpoint restores PPO weights, optimizer and total step count. A sidecar JSON restores the curriculum speed cap. Legacy checkpoints recover the cap from monitor.csv. Each continuation creates a new run folder and stores later checkpoints there.

Use --continue --start_speed 1.0 to override the saved curriculum cap with 1 m/s.

## Observations and original rewards
Actor has 24 features, excluding the forward and vertical slide velocities. Critic receives these two velocities as extra features through AsymmetricPolicy. Pitch rate remains in the actor. Legacy checkpoints can be replayed but require fresh training for the new observations.

Rewards have been restored to the original per-action scale. Tracking is 2 exp(-(error/0.35)^2) after acceleration, upright is 0.45 cos(pitch), single support is 0.15, pitch-rate squared costs 0.04, and torque squared sum costs 0.0005. Any failure (fall, joint limit, overspeed) costs 12 once. Each control action adds its reward directly. The acceleration interval remains excluded from speed tracking evaluation. Reward components and episode totals remain available for logging. Gamma remains 1.0 in the PPO configuration.

Promotion requires completing the maximum-command trial and staying at or above 80% of command at every post-acceleration step. Planned duration remains 6 times target speed in seconds, including 2 times target speed seconds of acceleration.
