"""MuJoCo vertical rail jump and a Gymnasium adapter."""
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import mujoco as mj
import numpy as np

ROOT = Path(__file__).resolve().parent
BASE_XML = ROOT.parent / "mujoco" / "leg.xml"
SOURCE = ROOT.parents[2] / "common/parameters/robot_parameters.m"


def parameters():
    source = SOURCE.read_text(encoding="utf-8")
    active = re.sub(r"%[^\n]*", "", source)
    keys = ("L3", "ks", "preload", "smax", "frictionCoefficient", "tauMax",
            "rpmConstant", "rpmZero", "rpmLimit", "tnSlope")
    values = {key: float(re.search(rf"p\.{key}\s*=\s*([\d.]+)", active)[1]) for key in keys}
    for key in ("jointLower", "jointUpper"):
        match = re.search(rf"(?m)^\s*%\s*p\.{key}\s*=\s*deg2rad\(\[([^\]]+)\]", source)
        values[key] = np.deg2rad(np.fromstring(match[1], sep=" "))
    values["jointLower"][0], values["jointUpper"][0] = np.deg2rad([10, 110])
    return values


def motor_bounds(speed, p):
    rpm = np.asarray(speed) * 30 / np.pi
    positive = np.where(rpm <= p["rpmConstant"], p["tauMax"],
                        p["tnSlope"] * (p["rpmZero"] - rpm))
    hi = np.clip(positive, -p["tauMax"], p["tauMax"])
    hi = np.where(rpm >= p["rpmLimit"], -p["tauMax"], hi)
    negative = np.where(-rpm <= p["rpmConstant"], p["tauMax"],
                        p["tnSlope"] * (p["rpmZero"] + rpm))
    lo = -np.clip(negative, -p["tauMax"], p["tauMax"])
    lo = np.where(rpm <= -p["rpmLimit"], p["tauMax"], lo)
    return lo, hi


def spring_force(ds, p):
    """Explicit preload and compliant stop force along positive extension."""
    width = 0.00005
    u = np.clip(ds / width, 0, 1)
    # The formula's 75 mm lower bound corresponds to ds=0 (A–D=135 mm).
    length = 0.075 + ds
    stop = 5e4 * (max(length - 0.087, 0.0)**1.2 - max(0.075 - length, 0.0)**1.2)
    return -stop - p["preload"] * u**2 * (3 - 2*u)


class RailJump:
    control_period = 0.01
    horizon = 500
    takeoff_clearance = 0.001
    takeoff_duration = 0.005
    toe_penetration_limit = 0.002
    height_reward_weight = 75.0
    joint_limit_weight = 0.30
    joint_velocity_weight = 0.65
    joint_acceleration_weight = 0.05
    early_takeoff_threshold = 0.2
    early_takeoff_max_cost = 0.15
    tilt_weight = 0.25
    initial_leg_length = 0.27

    def __init__(self):
        self.p = parameters()
        root = ET.parse(BASE_XML).getroot()
        root.find("compiler").set("meshdir", (BASE_XML.parent / "visual_meshes").as_posix())
        dt = float(root.find("option").get("timestep"))
        self.substeps = round(self.control_period / dt)
        if not np.isclose(self.substeps * dt, self.control_period):
            raise ValueError("Physics timestep must divide the control period")
        world = root.find("worldbody")
        body = world.find("body[@name='body']")
        inertial = body.find("body[@name='body_cad']/inertial")
        # Give the rail body its actual CAD inertia, keeping the CAD visual rotation.
        cad = body.find("body[@name='body_cad']")
        cad.remove(inertial)
        rot = np.diag([-1, -1, 1])
        assert np.allclose(np.fromstring(cad.get("euler"), sep=" "), [0, 0, np.pi])
        inertial.set("pos", " ".join(map(str, rot @ np.fromstring(inertial.get("pos"), sep=" "))))
        tensor = np.fromstring(inertial.get("fullinertia"), sep=" ")
        tensor[4:] *= -1
        inertial.set("fullinertia", " ".join(map(str, tensor)))
        body.insert(0, inertial)
        body.insert(1, ET.Element("joint", name="rail", type="slide", axis="0 0 1", damping="0"))
        ET.SubElement(world, "geom", name="floor", type="plane", size="1 1 .05",
                      contype="1", conaffinity="2", rgba=".38 .40 .43 1",
                      solref=".003 1", solimp=".95 .99 .001",
                      friction=f"{self.p['frictionCoefficient']} .005 .0001")
        for geom in body.iter("geom"):
            geom.set("contype", "0")
            geom.set("conaffinity", "0")
        pad = json.loads((BASE_XML.parent / "parameters.json").read_text())["toe_pad"]
        self.contact_radius = pad["diameter_m"] / 2
        joint_sites = ("O", "A", "B", "C", "D", "Y")
        for link in body.iter("body"):
            for site in link.findall("site"):
                name = site.get("name")
                if name in joint_sites:
                    ET.SubElement(
                        link, "geom", name=f"contact_{name}", type="cylinder",
                        pos=site.get("pos", "0 0 0"), quat="0.707106781187 0.707106781187 0 0",
                        size=f"{self.contact_radius} {pad['width_m']/2}", rgba="0 0 0 0",
                        contype="2", conaffinity="1",
                        solref=".003 1", solimp=".95 .99 .001",
                        friction=f"{self.p['frictionCoefficient']} .005 .0001",
                    )
        thigh = body.find("body[@name='thigh']")
        shank = thigh.find("body[@name='shank']")
        self.angle_offset = np.array([float(link.get("euler").split()[1]) for link in (thigh, shank)])
        for i, name in enumerate(("hip", "knee")):
            joint = body.find(f".//joint[@name='{name}']")
            lo = self.p["jointLower"][i] - self.angle_offset[i]
            hi = self.p["jointUpper"][i] - self.angle_offset[i]
            joint.set("range", f"{lo} {hi}")
        actuator = root.find("actuator")
        actuator.remove(actuator.find("motor[@joint='ankle']"))
        spring = body.find(".//joint[@name='spring_extension']")
        length = float(body.find(".//body[@name='spring_lower']").get("pos").split()[0])
        self.extension_ref = self.p["L3"] - length
        spring.set("stiffness", str(self.p["ks"]))
        spring.set("springref", str(self.extension_ref))
        # Both ends are compliant and evaluated in spring_force().
        spring.set("limited", "false")
        self.model = mj.MjModel.from_xml_string(ET.tostring(root, encoding="unicode"))
        self.data = mj.MjData(self.model)
        self.motor_dofs = np.array([self.model.joint(n).dofadr[0] for n in ("hip", "knee")])
        self.acceleration_dofs = [*self.motor_dofs, int(self.model.joint("ankle").dofadr[0])]
        self.slide = int(self.model.joint("spring_extension").dofadr[0])
        self.rail = int(self.model.joint("rail").dofadr[0])
        self.observed_dofs = [self.rail, *self.motor_dofs,
                              int(self.model.joint("ankle").dofadr[0]), self.slide]
        self.floor = self.model.geom("floor").id
        self.pad = self.model.geom("contact_Y").id
        self.link_contacts = {self.model.geom(f"contact_{name}").id for name in joint_sites if name != "Y"}
        self.initial_pose = self.solve_initial_pose()
        self.reset()

    def solve_initial_pose(self):
        """Solve the reference spring length and vertical O-to-Y reach."""
        def direction(angle):
            return np.array([np.cos(angle), -np.sin(angle)])

        m = self.model
        thigh = m.body("shank").pos[0]
        shank = m.body("toe").pos[0]
        a = m.site("A").pos[0]
        toe = m.site("Y").pos[0]
        lever = -m.site("D").pos[0]

        def geometry(knee):
            c = np.array([thigh, 0.0]) + shank * direction(knee)
            v = c - [a, 0]
            d = np.linalg.norm(v)
            cosine = (d*d + lever*lever - self.p["L3"]**2) / (2*d*lever)
            toe_angle = np.arctan2(-v[1], v[0]) - np.arccos(cosine)
            return c + toe * direction(toe_angle), toe_angle

        lo, hi = self.p["jointLower"][1], self.p["jointUpper"][1]
        if not np.linalg.norm(geometry(hi)[0]) <= self.initial_leg_length <= np.linalg.norm(geometry(lo)[0]):
            raise ValueError("Initial leg length is outside the knee reach.")
        for _ in range(50):
            knee = (lo + hi) / 2
            if np.linalg.norm(geometry(knee)[0]) > self.initial_leg_length:
                lo = knee
            else:
                hi = knee
        y, toe_angle = geometry(knee)
        hip = np.pi/2 - np.arctan2(-y[1], y[0])
        if not self.p["jointLower"][0] <= hip <= self.p["jointUpper"][0]:
            raise ValueError("Vertical initial pose is outside the hip range.")
        pose = self.model.qpos0.copy()
        pose[self.motor_dofs] = np.array([hip, knee]) - self.angle_offset
        ankle_ref = np.fromstring(
            ET.parse(BASE_XML).find(".//body[@name='toe']").get("euler"), sep=" "
        )[1]
        pose[m.joint("ankle").qposadr[0]] = toe_angle - knee - ankle_ref
        d_vector = (thigh - a) * direction(hip) + shank * direction(hip + knee)
        d_vector -= lever * direction(hip + toe_angle)
        mjspring = m.body("spring_upper").quat
        spring_ref = hip + 2*np.arctan2(mjspring[2], mjspring[0])
        pivot_angle = np.arctan2(-d_vector[1], d_vector[0]) - spring_ref
        pose[m.joint("spring_pivot").qposadr[0]] = (pivot_angle + np.pi) % (2*np.pi) - np.pi
        pose[self.slide] = self.extension_ref
        return pose

    def contact(self):
        for c in self.data.contact:
            a, b = c.geom
            if (a == self.floor and b == self.pad) or (b == self.floor and a == self.pad):
                return True
        return False

    def toe_clearance(self):
        return self.data.geom_xpos[self.pad, 2] - self.contact_radius

    def observation(self):
        q = self.data.qpos.copy()
        q[self.motor_dofs] += self.angle_offset
        q[self.slide] -= self.extension_ref
        return np.r_[q[self.observed_dofs], self.data.qvel[self.observed_dofs],
                     float(self.contact())].astype(np.float32)

    def reset(self):
        mj.mj_resetData(self.model, self.data)
        self.data.qpos[:] = self.initial_pose
        mj.mj_forward(self.model, self.data)
        # All contact cylinders have a horizontal Y axis in this planar model.
        lowest = self.toe_clearance()
        self.data.qpos[self.rail] = -lowest - 0.00005
        mj.mj_forward(self.model, self.data)
        self.start_height = float(self.data.qpos[self.rail])
        self.initial_toe_xy = self.data.site("Y").xpos[:2].copy()
        self.steps = 0
        self.best_height = 0.0
        self.cost_integral = 0.0
        self.acceleration_cost_integral = 0.0
        self.velocity_cost_integral = 0.0
        self.tilt_cost_integral = 0.0
        self.joint_limit_cost_integral = 0.0
        self.airborne = False
        self.clearance_time = 0.0
        self.takeoff_time = None
        self.takeoff_velocity = None
        self.max_toe_penetration = max(0.0, -self.toe_clearance())
        self.peak_motor_speed = 0.0
        self.done = False
        return self.observation(), {}

    def step(self, action):
        if self.done:
            raise RuntimeError("Reset the environment after the episode ends.")
        action = np.asarray(action, dtype=float)
        if action.shape != (2,) or not np.isfinite(action).all():
            raise ValueError("Expected two finite normalized torque commands.")
        fraction = (np.clip(action, -1, 1) + 1) / 2
        speed_limit = self.p["rpmLimit"] * np.pi / 30
        terminated = False
        reason = None
        joint_limit_violation = None
        joint_limit_excess_deg = None
        dt = self.model.opt.timestep
        center = (self.p["jointLower"] + self.p["jointUpper"]) / 2
        half = (self.p["jointUpper"] - self.p["jointLower"]) / 2
        for _ in range(self.substeps):
            lo, hi = motor_bounds(self.data.qvel[self.motor_dofs], self.p)
            applied = np.clip(lo + fraction * (hi - lo), lo, hi)
            self.data.ctrl[:] = applied
            ds = self.data.qpos[self.slide] - self.extension_ref
            self.data.qfrc_applied[self.slide] = spring_force(ds, self.p)
            mj.mj_step(self.model, self.data)
            mj.mj_forward(self.model, self.data)
            motor_speed = np.max(np.abs(self.data.qvel[self.motor_dofs]))
            self.peak_motor_speed = max(self.peak_motor_speed, motor_speed)
            touching = self.contact()
            clearance = self.toe_clearance()
            self.max_toe_penetration = max(self.max_toe_penetration, -clearance)
            was_airborne = self.airborne
            angles = self.data.qpos[self.motor_dofs] + self.angle_offset
            range_excess = np.maximum(self.p["jointLower"] - angles, angles - self.p["jointUpper"])
            worst_joint = int(np.argmax(range_excess))
            if range_excess[worst_joint] > np.deg2rad(0.5):
                reason = "joint_limit"
                joint_limit_violation = ("hip", "knee")[worst_joint]
                joint_limit_excess_deg = float(np.rad2deg(range_excess[worst_joint]))
            elif motor_speed > speed_limit:
                reason = "motor_overspeed"
            elif clearance < -self.toe_penetration_limit:
                reason = "ground_penetration"
            elif not was_airborne:
                for contact in self.data.contact:
                    a, b = contact.geom
                    if contact.dist < -0.001 and (
                        (a == self.floor and b in self.link_contacts)
                        or (b == self.floor and a in self.link_contacts)
                    ):
                        reason = "ground_penetration"
                        break
            if not was_airborne and reason is None:
                if not touching and clearance >= self.takeoff_clearance:
                    self.clearance_time += dt
                    if self.clearance_time >= self.takeoff_duration - 1e-10 and self.data.qvel[self.rail] > 0:
                        self.airborne = True
                        self.takeoff_time = self.data.time
                        self.takeoff_velocity = float(self.data.qvel[self.rail])
                else:
                    self.clearance_time = 0.0
            normalized_angle = np.abs((angles - center) / half)
            limit_excess = np.clip((normalized_angle - 0.95) / 0.05, 0, 1)
            outside_range = np.clip((normalized_angle - 1) / 0.05, 0, 1)
            joint_limit_cost = self.joint_limit_weight * np.sum(
                limit_excess**2 + 0.5 * outside_range
            )
            tilt_cost = 0.0
            if self.airborne:
                self.best_height = max(self.best_height, self.data.qpos[self.rail] - self.start_height)
                delta = self.data.site("Y").xpos - self.data.site("body_origin").xpos
                if not touching:
                    tilt_cost = self.tilt_weight * (np.arctan2(abs(delta[0]), -delta[2]) / (np.pi/6))**2
                if reason is None and was_airborne and touching:
                    reason = "landed"
            elif reason is None and self.data.time >= 1.0 - 1e-10:
                reason = "no_takeoff"
            # Bound brief impact spikes so they cannot dominate the reward.
            scaled_acceleration = np.clip(self.data.qacc[self.acceleration_dofs] / 1000, -2, 2)
            acceleration_cost = self.joint_acceleration_weight * np.sum(scaled_acceleration**2)
            joint_velocity = self.data.qvel[self.acceleration_dofs] / 25
            velocity_cost = self.joint_velocity_weight * np.sum(joint_velocity**2)
            self.acceleration_cost_integral += dt * acceleration_cost
            self.velocity_cost_integral += dt * velocity_cost
            self.tilt_cost_integral += dt * tilt_cost
            self.joint_limit_cost_integral += dt * joint_limit_cost
            self.cost_integral += dt * (
                joint_limit_cost
                + tilt_cost + acceleration_cost + velocity_cost
            )
            if self.data.warning.number.any():
                reason = "simulation_warning"
            if reason is not None:
                terminated = True
                break
        self.steps += 1
        truncated = self.steps >= self.horizon and not terminated
        self.done = terminated or truncated
        mean_cost = self.cost_integral / max(self.data.time, dt)
        early_takeoff_cost = 0.0
        if self.takeoff_time is not None:
            early_takeoff_cost = self.early_takeoff_max_cost * max(
                0.0, 1.0 - self.takeoff_time / self.early_takeoff_threshold
            )
        reward = 0.0
        landing_toe_error = None
        landing_leg_length = None
        takeoff_velocity_bonus = 0.0
        if reason == "landed":
            takeoff_velocity_bonus = min(1.25, 0.5 * self.takeoff_velocity)
            toe_position = self.data.site("Y").xpos
            body_position = self.data.site("body_origin").xpos
            landing_toe_error = float(np.linalg.norm(toe_position[:2] - self.initial_toe_xy))
            landing_leg_length = float(np.linalg.norm((toe_position - body_position)[[0, 2]]))
        if self.done:
            failure_cost = 0.0 if reason == "landed" else 2.0
            height_reward = 0.0 if reason == "joint_limit" else self.height_reward_weight * self.best_height
            reward = height_reward - mean_cost - failure_cost - early_takeoff_cost + takeoff_velocity_bonus
        info = {"jump_height_m": self.best_height, "tn_violation": 0.0,
                "applied_torque_nm": applied,
                "max_motor_speed_rpm": self.peak_motor_speed * 30 / np.pi,
                "spring_extension_m": self.data.qpos[self.slide] - self.extension_ref,
                "elapsed_s": self.data.time, "mean_running_cost": mean_cost,
                "mean_joint_acceleration_cost": self.acceleration_cost_integral / max(self.data.time, dt),
                "mean_joint_velocity_cost": self.velocity_cost_integral / max(self.data.time, dt),
                "mean_tilt_cost": self.tilt_cost_integral / max(self.data.time, dt),
                "mean_joint_limit_cost": self.joint_limit_cost_integral / max(self.data.time, dt),
                "max_toe_penetration_m": self.max_toe_penetration,
                "takeoff_time_s": self.takeoff_time,
                "takeoff_velocity_m_s": self.takeoff_velocity,
                "takeoff_velocity_bonus": takeoff_velocity_bonus,
                "joint_limit_violation": joint_limit_violation,
                "joint_limit_excess_deg": joint_limit_excess_deg,
                "early_takeoff_cost": early_takeoff_cost,
                "landing_toe_error_m": landing_toe_error,
                "landing_leg_length_m": landing_leg_length,
                "termination_reason": reason or ("time_guard" if truncated else None)}
        return self.observation(), float(reward), terminated, truncated, info


def gym_environment():
    import gymnasium as gym

    class JumpEnv(gym.Env):
        def __init__(self):
            self.sim = RailJump()
            self.action_space = gym.spaces.Box(-1, 1, shape=(2,), dtype=np.float32)
            shape = self.sim.observation().shape
            self.observation_space = gym.spaces.Dict({
                "actor": gym.spaces.Box(-np.inf, np.inf, shape=shape, dtype=np.float32),
                "critic_extra": gym.spaces.Box(0, np.inf, shape=(3,), dtype=np.float32),
            })

        def _training_observation(self, observation):
            return {
                "actor": observation,
                "critic_extra": np.array(
                    [self.sim.best_height, self.sim.cost_integral, self.sim.data.time],
                    dtype=np.float32,
                ),
            }

        def reset(self, *, seed=None, options=None):
            super().reset(seed=seed)
            observation, info = self.sim.reset()
            return self._training_observation(observation), info

        def step(self, action):
            observation, reward, terminated, truncated, info = self.sim.step(action)
            return self._training_observation(observation), reward, terminated, truncated, info

    return JumpEnv()
