"""Loop the latest saved CPG running policy in MuJoCo."""
import argparse
import csv
from pathlib import Path
import time

import numpy as np
import torch
from stable_baselines3 import PPO

from run_env import RunEnv

ROOT = Path(__file__).resolve().parent


def latest_checkpoint():
    runs = ROOT / "runs_cpg"
    if not runs.exists():
        raise FileNotFoundError(f"No training folder found: {runs}")
    # Timestamp-named runs sort by training start time.
    for run in sorted((p for p in runs.iterdir() if p.is_dir()), reverse=True):
        checkpoints = [
            p for p in run.glob("ppo_*.zip")
            if p.stem.removeprefix("ppo_").isdigit()
        ]
        final = run / "final.zip"
        candidates = checkpoints + ([final] if final.is_file() else [])
        if candidates:
            return max(candidates, key=lambda p: p.stat().st_mtime_ns)
    raise FileNotFoundError(f"No saved PPO checkpoint found under {runs}")


def recorded_target(checkpoint):
    monitor = checkpoint.parent / "monitor.csv"
    target = 0.5
    if monitor.exists():
        with monitor.open(encoding="utf-8") as stream:
            rows = csv.DictReader(line for line in stream if not line.startswith("#"))
            for row in rows:
                try:
                    target = max(0.5, float(row["target"]))
                except (KeyError, TypeError, ValueError):
                    continue
    return target


def replay(env, agent, target, episodes=None, viewer=None):
    episode = 0
    while episodes is None or episode < episodes:
        observation, _ = env.reset(seed=42, options={"target": target})
        env.cap = target
        episode += 1
        if not hasattr(agent.observation_space, "spaces"):
            observation = np.r_[observation["actor"][0], observation["critic_extra"], observation["actor"][1:]]
        total_reward = 0.0
        if viewer is not None:
            viewer.sync()
        while viewer is None or viewer.is_running():
            started = time.perf_counter()
            previous_time = env.data.time
            action, _ = agent.predict(observation, deterministic=True)
            observation, reward, terminated, truncated, info = env.step(action)
            if not hasattr(agent.observation_space, "spaces"):
                observation = np.r_[observation["actor"][0], observation["critic_extra"], observation["actor"][1:]]
            total_reward += reward
            if viewer is not None:
                viewer.cam.lookat[:] = env.data.body("body").xpos
                viewer.sync()
                delay = env.data.time - previous_time - (time.perf_counter() - started)
                time.sleep(max(0.0, delay))
            if terminated or truncated:
                print(f"episode={episode} time={env.data.time:.2f}s "
                      f"target={target:.2f} speed={info['speed']:.2f}m/s "
                      f"end={info['reason'] or 'timeout'} reward={total_reward:.2f}",
                      flush=True)
                break
        if viewer is not None and not viewer.is_running():
            return


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=float, help="Target speed in m/s.")
    parser.add_argument("--episodes", type=int, help="Default: replay indefinitely.")
    parser.add_argument("--headless", action="store_true", help="Replay without a window.")
    args = parser.parse_args()
    if args.episodes is not None and args.episodes < 1:
        parser.error("--episodes must be positive")
    if args.target is not None and (not 0 < args.target < float("inf")):
        parser.error("--target must be finite and positive")
    try:
        checkpoint = latest_checkpoint()
    except FileNotFoundError as error:
        parser.error(str(error))
    torch.set_num_threads(1)
    agent = PPO.load(checkpoint, device="cpu")
    target = args.target if args.target is not None else recorded_target(checkpoint)
    print(f"Checkpoint: {checkpoint}\nTarget: {target:.2f} m/s", flush=True)
    env = RunEnv()
    try:
        if args.headless:
            replay(env, agent, target, args.episodes)
        else:
            import mujoco.viewer
            env.reset(options={"target": target})
            with mujoco.viewer.launch_passive(env.model, env.data) as viewer:
                viewer.cam.distance = 0.9
                viewer.cam.azimuth = 90
                viewer.cam.elevation = -10
                replay(env, agent, target, args.episodes, viewer)
    except KeyboardInterrupt:
        pass
    finally:
        env.close()


if __name__ == "__main__":
    main()
