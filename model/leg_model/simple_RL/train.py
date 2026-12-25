"""Run a physics smoke check or train PPO on the vertical jump."""
import argparse
from datetime import datetime
import json
from pathlib import Path

import numpy as np
import mujoco as mj

from jump_env import RailJump, gym_environment, motor_bounds, spring_force

ROOT = Path(__file__).resolve().parent
RUNS = ROOT / "runs"


def latest_checkpoint():
    candidates = [*RUNS.glob("*/final.zip"), *RUNS.glob("*/checkpoints/*.zip")]
    return max(candidates, key=lambda path: (path.stat().st_mtime_ns, str(path)), default=None)


def smoke_check():
    sim = RailJump()
    assert sim.contact()
    active = np.flatnonzero(sim.model.geom_contype | sim.model.geom_conaffinity)
    assert set(active) == {sim.floor, sim.pad, *sim.link_contacts}
    assert all(sim.model.geom_type[i] == mj.mjtGeom.mjGEOM_CYLINDER
               for i in {sim.pad, *sim.link_contacts})
    np.testing.assert_allclose(
        (sim.data.site("Y").xpos - sim.data.site("body_origin").xpos)[[0, 2]],
        [0, -.27], atol=1e-9,
    )
    np.testing.assert_allclose(sim.data.site("D").xpos, sim.data.site("spring_D").xpos, atol=1e-9)
    assert spring_force(-0.0001, sim.p) > spring_force(0, sim.p)
    np.testing.assert_allclose(spring_force(-.001, sim.p), 5e4 * .001**1.2)
    np.testing.assert_allclose(spring_force(.012, sim.p), -sim.p["preload"])
    np.testing.assert_allclose(spring_force(.013, sim.p), -sim.p["preload"] - 5e4 * .001**1.2)
    rpm = np.array([-415, -285, 0, 285, 415])
    lo, hi = motor_bounds(rpm * np.pi / 30, sim.p)
    np.testing.assert_allclose(lo, [9, 0, -9, -9, -9], atol=1e-10)
    np.testing.assert_allclose(hi, [9, 9, 9, 0, -9], atol=1e-10)
    for action in ([0, 0], [1, 1], [-1, -1], [1, -1], [-1, 1]):
        sim.reset()
        for step in range(sim.horizon):
            obs, reward, terminated, truncated, info = sim.step(action)
            assert np.isfinite(obs).all() and np.isfinite(reward)
            assert not sim.data.warning.number.any()
            if terminated or truncated:
                break
        assert info["tn_violation"] == 0
        if info["termination_reason"] == "landed":
            assert info["takeoff_time_s"] is not None
        assert info["termination_reason"] in (
            "ground_penetration", "no_takeoff", "landed", "time_guard", "motor_overspeed", "joint_limit"
        )
        assert np.isfinite(info["mean_running_cost"])
        print(f"action={action} end={info['termination_reason']} "
              f"t={info['elapsed_s']:.3f} s peak={info['jump_height_m']:.6f} m reward={reward:.3f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true")
    budget = parser.add_mutually_exclusive_group()
    budget.add_argument("--steps", type=int)
    budget.add_argument("--max_iteration", "--max-iteration", type=int,
                        help="Number of PPO rollout/update iterations for this invocation.")
    parser.add_argument("--save_interval", "--save-interval", type=int,
                        help="Save a checkpoint every N PPO iterations.")
    resume = parser.add_mutually_exclusive_group()
    resume.add_argument("--continue", dest="continue_latest", action="store_true",
                        help="Resume the latest saved model under runs/.")
    resume.add_argument("--checkpoint", type=Path, help="Resume from this SB3 model ZIP.")
    parser.add_argument("--seed", type=int)
    parser.add_argument("--config", type=Path, default=ROOT / "ppo_config.json")
    parser.add_argument("--output", type=Path, help="New run directory (default: timestamped under runs/).")
    args = parser.parse_args()
    if args.smoke:
        smoke_check()
        return

    if any(value is not None and value < 1 for value in (args.max_iteration, args.save_interval)):
        parser.error("--max_iteration and --save_interval must be positive.")
    checkpoint = latest_checkpoint() if args.continue_latest else args.checkpoint
    if args.continue_latest and checkpoint is None:
        parser.error(f"No saved model found under {RUNS}.")
    if checkpoint is not None:
        if not checkpoint.is_file() or checkpoint.suffix.lower() != ".zip":
            parser.error(f"Checkpoint must be an existing .zip file: {checkpoint}")
        checkpoint = checkpoint.resolve()
        print(f"Resuming from {checkpoint}", flush=True)
    output = args.output or RUNS / datetime.now().strftime("ppo_jump_%Y%m%d_%H%M%S_%f")

    config = json.loads(args.config.read_text())
    if args.steps is not None:
        config["total_timesteps"] = args.steps
    if args.seed is not None:
        config["seed"] = args.seed
    count = config["parallel_envs"]
    ppo = config["ppo"]
    if count < 1 or config["total_timesteps"] < 1:
        parser.error("parallel_envs and total_timesteps must be positive.")
    if (count * ppo["n_steps"]) % ppo["batch_size"]:
        parser.error("batch_size must divide the rollout size.")
    rollout_size = count * ppo["n_steps"]
    if args.max_iteration is not None:
        config["total_timesteps"] = args.max_iteration * rollout_size
    save_interval = args.save_interval or max(
        1, -(-config["checkpoint_every_timesteps"] // rollout_size)
    )
    config["save_interval_iterations"] = save_interval
    config["resume_checkpoint"] = str(checkpoint) if checkpoint else None

    from stable_baselines3 import PPO
    from stable_baselines3.common.callbacks import BaseCallback, EvalCallback
    from stable_baselines3.common.env_checker import check_env
    from stable_baselines3.common.env_util import make_vec_env
    from stable_baselines3.common.logger import configure
    from asymmetric_policy import AsymmetricPolicy

    class SaveAfterUpdate(BaseCallback):
        def _on_training_start(self):
            self.start_step = self.num_timesteps
            self.last_saved = self.start_step

        def save_if_due(self):
            steps = self.num_timesteps - self.start_step
            if steps > 0 and steps % (rollout_size * save_interval) == 0:
                if self.num_timesteps != self.last_saved:
                    folder = output / "checkpoints"
                    folder.mkdir(exist_ok=True)
                    self.model.save(folder / f"ppo_{self.num_timesteps}_steps")
                    self.last_saved = self.num_timesteps

        def _on_rollout_start(self):
            self.save_if_due()

        def _on_training_end(self):
            self.save_if_due()

        def _on_step(self):
            return True

    check = gym_environment()
    try:
        check_env(check)
    finally:
        check.close()

    output.mkdir(parents=True, exist_ok=False)
    print(f"Run output: {output.resolve()}", flush=True)
    (output / "config.json").write_text(json.dumps(config, indent=2) + "\n")
    seed = config["seed"]
    monitor_fields = ("jump_height_m", "mean_running_cost", "termination_reason",
                      "mean_joint_acceleration_cost", "mean_joint_velocity_cost",
                      "mean_tilt_cost", "max_toe_penetration_m", "takeoff_time_s",
                      "max_motor_speed_rpm", "mean_joint_limit_cost", "early_takeoff_cost",
                      "landing_toe_error_m", "landing_leg_length_m", "takeoff_velocity_m_s",
                      "takeoff_velocity_bonus", "joint_limit_violation", "joint_limit_excess_deg")
    env = make_vec_env(gym_environment, n_envs=count, seed=seed,
                       monitor_dir=str(output / "train"),
                       monitor_kwargs={"info_keywords": monitor_fields})
    evaluation = make_vec_env(gym_environment, n_envs=1, seed=seed + 10_000,
                              monitor_dir=str(output / "eval"),
                              monitor_kwargs={"info_keywords": monitor_fields})
    try:
        callbacks = [
            EvalCallback(evaluation, n_eval_episodes=1, deterministic=True,
                         eval_freq=max(1, config["eval_every_timesteps"] // count),
                         best_model_save_path=str(output / "best"),
                         log_path=str(output / "eval")),
            SaveAfterUpdate(),
        ]
        if checkpoint is None:
            agent = PPO(AsymmetricPolicy, env, seed=seed, verbose=1, device=config["device"], **ppo)
        else:
            # Keep the architecture and optimizer state stored in the checkpoint.
            overrides = {key: value for key, value in ppo.items() if key != "policy_kwargs"}
            agent = PPO.load(checkpoint, env=env, device=config["device"], seed=seed, **overrides)
            config["ppo"]["policy_kwargs"] = agent.policy_kwargs
            (output / "config.json").write_text(json.dumps(config, indent=2) + "\n")
        agent.set_logger(configure(str(output), ["stdout", "csv"]))
        agent.learn(total_timesteps=config["total_timesteps"], callback=callbacks,
                    reset_num_timesteps=checkpoint is None)
        agent.save(output / "final")
    finally:
        evaluation.close()
        env.close()


if __name__ == "__main__":
    main()
