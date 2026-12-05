"""Replay a trained PPO policy in the vertical jump environment."""
import argparse
from itertools import count
from pathlib import Path
import time
import numpy as np

from jump_env import RailJump
from train import latest_checkpoint


def replay(sim, agent, viewer=None):
    observation, _ = sim.reset()
    if viewer is not None:
        viewer.sync()
    while viewer is None or viewer.is_running():
        started = time.perf_counter()
        previous_time = sim.data.time
        inputs = observation
        if hasattr(getattr(agent, "observation_space", None), "spaces"):
            # SB3's Dict interface requires both keys. The actor ignores this placeholder.
            inputs = {"actor": observation, "critic_extra": np.zeros(3, dtype=np.float32)}
        action, _ = agent.predict(inputs, deterministic=True)
        observation, reward, terminated, truncated, info = sim.step(action)
        if viewer is not None:
            viewer.sync()
            delay = sim.data.time - previous_time - (time.perf_counter() - started)
            time.sleep(max(0, delay))
        if terminated or truncated:
            print(f"end={info['termination_reason']} t={info['elapsed_s']:.3f} s "
                  f"jump={info['jump_height_m']:.3f} m reward={reward:.3f}")
            break


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, help="Replay this PPO model ZIP.")
    parser.add_argument("--episodes", type=int, help="Limit the number of replays. Default: loop.")
    parser.add_argument("--headless", action="store_true")
    args = parser.parse_args()
    checkpoint = args.checkpoint or latest_checkpoint()
    if checkpoint is None:
        parser.error("No saved model under runs/. Train a model or specify --checkpoint.")
    if not checkpoint.is_file() or checkpoint.suffix.lower() != ".zip":
        parser.error(f"Checkpoint must be an existing .zip file: {checkpoint}")
    if args.episodes is not None and args.episodes < 1:
        parser.error("--episodes must be positive.")

    from stable_baselines3 import PPO

    sim = RailJump()
    agent = PPO.load(checkpoint, device="cpu")
    print(f"Playing {checkpoint.resolve()}")
    episodes = count() if args.episodes is None else range(args.episodes)
    if args.headless:
        try:
            for _ in episodes:
                replay(sim, agent)
        except KeyboardInterrupt:
            pass
        return

    from mujoco.viewer import launch_passive

    with launch_passive(sim.model, sim.data) as viewer:
        with viewer.lock():
            viewer.cam.lookat[:] = [0, -0.02, 0.16]
            viewer.cam.distance = 0.72
            viewer.cam.azimuth = 90
            viewer.cam.elevation = -10
        for _ in episodes:
            if not viewer.is_running():
                break
            replay(sim, agent, viewer)
            if viewer.is_running():
                time.sleep(0.5)
        while viewer.is_running():
            viewer.sync()
            time.sleep(0.03)


if __name__ == "__main__":
    main()
