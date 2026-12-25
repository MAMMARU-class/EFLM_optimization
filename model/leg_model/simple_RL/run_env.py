"""Sagittal biped, world X forward and Z up."""
from collections import deque
import xml.etree.ElementTree as ET
import math
import numpy as np
import gymnasium as gym
import mujoco as mj
from jump_env import BASE_XML, RailJump, motor_bounds, spring_force

SIDES = ('left_', 'right_')


class RunEnv(gym.Env):
    def __init__(self):
        ref = RailJump()
        self.p, self.offset, self.rest = ref.p, ref.angle_offset, ref.extension_ref
        self.pose = ref.solve_initial_pose()[1:]
        root = ET.parse(BASE_XML.with_name('biped.xml')).getroot()
        root.find('compiler').set('meshdir', (BASE_XML.parent/'visual_meshes').as_posix())
        world = root.find('worldbody')
        body = world.find('body')
        # Body CAD axes Z,Y,X map to world X,Z,Y respectively.
        for name, axis in [('forward','0 0 1'), ('vertical','0 1 0')]:
            ET.SubElement(body,'joint',name=name,type='slide',axis=axis,damping='0')
        ET.SubElement(body,'joint',name='pitch',type='hinge',axis='1 0 0',
                      pos='0 -.01255 .1145',damping='0')
        for g in body.iter('geom'):
            g.set('contype','0')
            g.set('conaffinity','0')
        props = dict(solref='.003 1',solimp='.95 .99 .001',
                     friction=f"{self.p['frictionCoefficient']} .005 .0001")
        ET.SubElement(world,'geom',name='floor',type='plane',size='0 0 .05',
                      contype='1',conaffinity='2',**props)
        act = root.find('actuator')
        for side in SIDES:
            act.remove(act.find(f"motor[@joint='{side}ankle']"))
            for i, j in enumerate(('hip','knee')):
                joint = body.find(f".//joint[@name='{side+j}']")
                lo, hi = [self.p[k][i]-self.offset[i] for k in ('jointLower','jointUpper')]
                joint.set('range',f'{lo} {hi}')
            slide = body.find(f".//joint[@name='{side}spring_extension']")
            slide.set('stiffness',str(self.p['ks']))
            slide.set('springref',str(self.rest))
            for link in body.iter('body'):
                for site in link.findall('site'):
                    n = site.get('name')
                    if n in [side+k for k in 'OABCDY']:
                        ET.SubElement(link,'geom',name='hit_'+n,type='cylinder',
                            size='.0125 .0075',pos=site.get('pos','0 0 0'),
                            quat='.70710678 .70710678 0 0',rgba='0 0 0 0',
                            contype='2',conaffinity='1',**props)
        m = self.model = mj.MjModel.from_xml_string(ET.tostring(root,encoding='unicode'))
        self.data = mj.MjData(m)
        self.ids = m.jnt_dofadr[m.actuator_trnid[:,0]]
        self.slides = [m.joint(s+'spring_extension').id for s in SIDES]
        self.feet = [m.geom('hit_'+s+'Y').id for s in SIDES]
        self.repeat = round(.001/m.opt.timestep)
        assert np.isclose(self.repeat*m.opt.timestep,.001)
        # Four-bar IK lookup at nominal spring length, same branch as RailJump.
        self.k = np.linspace(self.p['jointLower'][1],self.p['jointUpper'][1],2048)[::-1]
        c = .13 + .14*np.exp(1j*self.k)
        v = c-.107
        a = np.angle(v)-np.arccos((abs(v)**2+.03**2-self.p['L3']**2)/(.06*abs(v)))
        end = c+.08*np.exp(1j*a)
        self.radius, self.beta = abs(end), np.angle(end)
        assert np.all(np.diff(self.radius)>0)
        self.action_space = gym.spaces.Box(-1.,1.,(4,),np.float32)
        self.observation_space = gym.spaces.Dict(dict(
            actor=gym.spaces.Box(-np.inf,np.inf,(24,),np.float32),
            critic_extra=gym.spaces.Box(-np.inf,np.inf,(2,),np.float32)))
        self.cap = .5

    def reset(self, *, seed=None, options=None):
        super().reset(seed=seed)
        d = self.data
        mj.mj_resetData(self.model,d)
        d.qpos[1] = .28245
        d.qpos[3:] = np.tile(self.pose,2)
        mj.mj_forward(self.model,d)
        d.qpos[2] = .12
        mj.mj_forward(self.model,d)
        d.qpos[1] += .01245-d.site("left_Y").xpos[2]
        mj.mj_forward(self.model,d)
        self.start_x = float(d.body("body").xpos[0])
        self.history = deque([0.], maxlen=26)
        self.reward_totals = {}
        self.legacy_return = 0.0
        if options and 'target' in options:
            self.target = float(options['target'])
        elif self.np_random.random() < .5:
            self.target = self.cap
        else:
            self.target = self.np_random.uniform(0.0, self.cap)
        self.acceleration_steps = math.ceil(2 * self.target / .01)
        self.episode_steps = max(1, math.ceil(6 * self.target / .01))
        self.theta = np.array([0.,np.pi])
        self.r = np.ones(2)
        self.dr = np.zeros(2)
        self.freq = np.full(2,2.25)
        self.steps = self.streak = self.switches = self.last = 0
        self.promoted = False
        self.contacts()
        return self.obs(), {}

    def contacts(self):
        self.touch = np.zeros(2)
        bad = False
        for c in self.data.contact:
            if c.dist > 0:
                continue
            g = max(c.geom)
            if g in self.feet:
                self.touch[self.feet.index(g)] = 1
            else:
                bad = True
        return bad

    def obs(self):
        d = self.data
        actor = np.r_[self.target,d.qvel[2],d.qpos[2],d.body('body').xpos[2],
                     d.qpos[self.ids],d.qvel[self.ids]/20,self.touch,
                     self.r,np.sin(self.theta),np.cos(self.theta),self.dr/75,
                     self.freq/4.5].astype(np.float32)
        return dict(actor=actor, critic_extra=d.qvel[:2].astype(np.float32))

    def step(self, action):
        u = np.clip(action,-1,1)
        mu = 1.5+.5*u[:2]
        self.freq = 2.25*(1+u[2:])
        d, m = self.data, self.model
        reason = ''
        start_time = d.time
        for _ in range(10):
            self.dr += .001*150*(37.5*(mu-self.r)-self.dr)
            self.r += .001*self.dr
            self.theta = (self.theta+.002*np.pi*self.freq)%(2*np.pi)
            sn = np.sin(self.theta)
            x = -.09*(self.r-1)*np.cos(self.theta)
            z = -.27+np.where(sn>0,.045,.012)*sn
            dist = np.hypot(x,z)
            hip = np.arctan2(-z,x)-np.interp(dist,self.radius,self.beta)
            knee = np.interp(dist,self.radius,self.k)
            q = np.clip(np.column_stack((hip,knee)),self.p['jointLower'],self.p['jointUpper'])
            desired = (q-self.offset).ravel()
            request = 55*(desired-d.qpos[self.ids])-1.2*d.qvel[self.ids]
            for _ in range(self.repeat):
                speed = d.qvel[self.ids]
                lo, hi = motor_bounds(speed,self.p)
                d.ctrl[:] = np.clip(request,lo,hi)
                for j in self.slides:
                    d.qfrc_applied[j] = spring_force(d.qpos[j]-self.rest,self.p)
                mj.mj_step(m,d)
                if np.max(abs(d.qvel[self.ids])) > self.p['rpmLimit']*np.pi/30:
                    reason = 'overspeed'
                    break
                angles = d.qpos[self.ids].reshape(2,2)+self.offset
                if np.any(angles<self.p['jointLower']-.00872665) or np.any(angles>self.p['jointUpper']+.00872665):
                    reason = 'joint_limit'
                    break
            if reason:
                break
        mj.mj_forward(m,d)
        self.steps += 1
        if self.contacts() or abs(d.qpos[2])>.85 or d.body('body').xpos[2]<.15:
            reason = 'fall'
        if d.warning.number.any() or not np.isfinite(d.qpos).all():
            raise FloatingPointError('MuJoCo instability')
        if self.steps == self.acceleration_steps:
            self.history.clear()
        self.history.append(float(d.qpos[0]))
        velocity = ((self.history[-1]-self.history[0])/(.01*(len(self.history)-1))
                    if len(self.history)>1 else 0.0)
        evaluating_speed = self.steps > self.acceleration_steps
        error = abs(velocity-self.target)
        foot = int(self.touch[0]-self.touch[1])
        elapsed = d.time - start_time
        duration = self.episode_steps * .01
        speed_scale = max(self.target, .2)
        components = {
            'tracking': 6 * np.exp(-(error/.35)**2) if evaluating_speed else 0.,
            'progress': 2 * np.clip(max(float(d.qvel[0]), 0.)/speed_scale, 0, 1.5)**2,
            'upright': .45 * np.cos(d.qpos[2]),
            'support': .15 * abs(foot),
            'angular_velocity': -.02 * d.qvel[2]**2,
            'torque': -.00025 * np.sum(d.ctrl**2),
        }
        components = {key: value * elapsed / duration for key, value in components.items()}
        if reason or self.steps >= self.episode_steps:
            distance = float(d.body('body').xpos[0]) - self.start_x
            desired_distance = duration * self.target
            components['distance'] = 1.0 * np.exp(
                -((distance-desired_distance)/max(.5*desired_distance, .05))**2)
        # Accumulate the old, unnormalized reward on the same trajectory.
        legacy_tracking = 2 * np.exp(-(error/.35)**2) if evaluating_speed else 0.
        self.legacy_return += (legacy_tracking + .45*np.cos(d.qpos[2])
                               + .15*abs(foot) - .04*d.qvel[2]**2
                               - .0005*np.sum(d.ctrl**2))
        reward = sum(components.values())
        if reason == 'fall':
            # Match penalty / absolute pre-fall return, including terminal distance.
            current_return = sum(self.reward_totals.values()) + reward
            if abs(self.legacy_return) > 1e-8:
                components['fall'] = -12.0 * abs(current_return / self.legacy_return)
            else:
                components['fall'] = -12.0 / self.episode_steps
            reward += components['fall']
        for key, value in components.items():
            self.reward_totals[key] = self.reward_totals.get(key, 0.) + value
        self.update_curriculum(velocity, foot, reason)
        info = dict(target=self.target, speed=velocity, cap=self.cap,
                    reason=reason, streak=self.streak, switches=self.switches,
                    reward_components=components, reward_totals=self.reward_totals.copy())
        return self.obs(), float(reward), bool(reason), self.steps>=self.episode_steps and not reason, info

    def update_curriculum(self, velocity, foot, reason):
        if reason or self.promoted or self.target != self.cap:
            return
        if self.steps <= self.acceleration_steps:
            return
        if velocity < .8 * self.target:
            self.streak = self.switches = self.last = 0
            return
        self.streak += 1
        if foot:
            self.switches += int(self.last == -foot)
            self.last = foot
        required = self.episode_steps - self.acceleration_steps
        if self.steps == self.episode_steps and required > 0 and self.streak == required:
            self.cap += .5
            self.promoted = True
