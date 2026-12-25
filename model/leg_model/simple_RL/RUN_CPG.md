# Sagittal running

Run `python train_run.py --max_iteration 2000 --save_interval 50` here. Logs and PPO zip files go to runs_cpg/<timestamp>. One update collects 500 actions at 100 Hz. A fall resets immediately. Episode timeout is 6 ? target speed in seconds. The first 2 ? target speed seconds allow acceleration and carry no speed reward. The average-speed window starts after that interval. At 0.5 m/s, the trial lasts 3 s and the first 1 s is acceleration. Only post-acceleration steps at the cap count toward promotion. Require 3 s of tracking or the entire remaining interval if shorter, with at least 3 s total survival.

RunEnv uses biped.xml with two slides and one pitch hinge through CAD (0,-0.01255,0.1145) m. World X is forward, Z up. Reset uses 0.27 m leg reach, 0.12 rad forward pitch, zero speed and phases 0 and pi. Only the four hip/knee motors are driven. Joint bounds, TN envelope, speed cutoff and gas spring forces follow jump_env. Floor contacts use cylinders at joint sites.

CPG-RL equations 3?4 with no yaw. Action order is left/right amplitude setpoints [1,2], then left/right frequency [0,4.5] Hz. At 1 kHz, a=150, x=-0.09(r-1)cos(theta), z=-0.27+g sin(theta), g=0.045 m in swing and 0.012 m in stance. Nominal spring four-bar IK and PD (55,1.2) generate requests. TN clipping occurs every 0.125 ms. The 26 observations include command, slide and pitch rates, pitch, height, motor states, contacts and oscillator states.

Reward per action uses 2 exp(-(speed error/0.35)^2) + 0.45 cos(pitch) + 0.15 for single support minus 0.04 pitch rate squared and 0.0005 sum of squared torques. Failure costs 12. Non-foot ground contact, height below 0.15 m, absolute pitch above 0.85 rad, motor overspeed or limit excess over 0.5 degree terminate. Speed uses up to 0.25 s of pivot displacement.

Promotion requires completing the entire maximum-command trial without failure and maintaining at least 80% of the command at every post-acceleration step. The cap increases by 0.5 m/s. Half of commands use the cap and the rest are uniform from zero to the cap.

Continue the newest saved run with `python train_run.py --continue --max_iteration 2000 --save_interval 50`. The iteration count adds 500 control steps per iteration. The checkpoint restores PPO weights, optimizer and total step count. A sidecar JSON restores the curriculum speed cap. Legacy checkpoints recover the cap from monitor.csv. Each continuation creates a new run folder and stores later checkpoints there.

Use --continue --start_speed 1.0 to override the saved curriculum cap with 1 m/s.

## Revised rewards and observations
Actor has 24 features, excluding the forward and vertical slide velocities. Critic receives these two velocities as extra features through AsymmetricPolicy. Pitch rate remains in the actor. Legacy checkpoints can be replayed but require fresh training for the new observations.

All running terms integrate dt / planned_episode_duration. Tracking weight is 6 after acceleration, forward-speed ratio squared weight is 2 at all times, upright 0.45, single support 0.15, pitch-rate squared cost 0.02, torque squared sum cost 0.00025. Forward speed uses max(v,0)/max(target,0.2), clipped to 1.5. Terminal distance reward is exp(-((distance-duration*target)/max(0.5*duration*target,0.05))^2). At a fall, evaluate both returns before the fall cost on the same trajectory. The cost is 12 times the absolute new return (including distance) divided by the absolute old return. For old return magnitude <= 1e-8 use 12 divided by planned steps. Gamma is 1.0 to preserve terminal reward weight across variable durations. Episode timeout still bootstraps as a truncation.

Reference old policy at 1 m/s over 6 s produced tracking 3.061, progress 1.237, distance 0.797, upright 0.448, support 0.1225, pitch-rate cost -0.02315 and torque cost -0.00382. These are whole-episode sums. Reward contributions are logged under reward/.
