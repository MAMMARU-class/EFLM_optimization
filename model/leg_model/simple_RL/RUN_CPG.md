# Sagittal running

Run `python train_run.py --max_iteration 2000 --save_interval 50` here. Logs and PPO zip files go to runs_cpg/<timestamp>. One update collects 500 actions at 100 Hz. A fall resets immediately. Episode timeout is 6 ? target speed in seconds. The first 2 ? target speed seconds allow acceleration and carry no speed reward. The average-speed window starts after that interval. At 0.5 m/s, the trial lasts 3 s and the first 1 s is acceleration. The 3 s promotion survival counter includes acceleration, while speed accuracy is enforced after acceleration.

RunEnv uses biped.xml with two slides and one pitch hinge through CAD (0,-0.01255,0.1145) m. World X is forward, Z up. Reset uses 0.27 m leg reach, 0.12 rad forward pitch, zero speed and phases 0 and pi. Only the four hip/knee motors are driven. Joint bounds, TN envelope, speed cutoff and gas spring forces follow jump_env. Floor contacts use cylinders at joint sites.

CPG-RL equations 3?4 with no yaw. Action order is left/right amplitude setpoints [1,2], then left/right frequency [0,4.5] Hz. At 1 kHz, a=150, x=-0.09(r-1)cos(theta), z=-0.27+g sin(theta), g=0.045 m in swing and 0.012 m in stance. Nominal spring four-bar IK and PD (55,1.2) generate requests. TN clipping occurs every 0.125 ms. The 26 observations include command, slide and pitch rates, pitch, height, motor states, contacts and oscillator states.

Reward per action uses 2 exp(-(speed error/0.35)^2) + 0.45 cos(pitch) + 0.15 for single support minus 0.04 pitch rate squared and 0.0005 sum of squared torques. Failure costs 12. Non-foot ground contact, height below 0.15 m, absolute pitch above 0.85 rad, motor overspeed or limit excess over 0.5 degree terminate. Speed uses up to 0.25 s of pivot displacement.

At the current maximum command, stay within max(0.2 m/s,20%) for 3 consecutive seconds and switch single support at least three times to raise the next cap by 0.5 m/s. Start at 0.5 m/s. Sample the cap 20% of the time and otherwise uniformly from 0 to cap. No flight phase is required. PPO uses separate actor and critic ELU layers 512/256/128. Checkpoints save policy and optimizer, not environment curriculum.
