"""Compare pin separation under a torque reversal and a 2 ms axial pulse."""
import mujoco as mj
import numpy as np
from jump_env import RailJump, spring_force


def peak_error(env, force):
    env.reset()
    m, d = env.model, env.data
    peak = 0.0
    steps = round(0.3 / m.opt.timestep)
    for i in range(steps):
        t = i * m.opt.timestep
        d.ctrl[:] = [8, -8] if t < 0.1 else [-8, 8]
        ds = d.qpos[env.slide] - env.extension_ref
        pulse = force if 0.05 <= t < 0.052 else 0
        d.qfrc_applied[env.slide] = spring_force(ds, env.p) + pulse
        mj.mj_step(m, d)
        mj.mj_fwdPosition(m, d)
        gap = np.linalg.norm(d.site("spring_D").xpos - d.site("D").xpos)
        if not np.isfinite(gap) or d.warning.number.any():
            raise RuntimeError(f"Unstable at {d.time} s")
        peak = max(peak, gap)
    assert np.isclose(d.time, 0.3)
    return 1000 * peak


if __name__ == "__main__":
    for legacy in (True, False):
        env = RailJump()
        if legacy:
            env.model.opt.timestep = 0.0005
            env.model.eq_solref[0] = [0.005, 1]
            env.model.eq_solimp[0] = [0.9, 0.95, 0.001, 0.5, 2]
        for force in (0, 500, 1500, -1500):
            error = peak_error(env, force)
            print("old" if legacy else "current", force, "N", round(error, 5), "mm")
            if not legacy and error > 0.5:
                raise AssertionError("Pin separation exceeds 0.5 mm")
