import argparse
import json
import csv
from pathlib import Path
from datetime import datetime
import torch
from stable_baselines3 import PPO
from stable_baselines3.common.callbacks import BaseCallback
from stable_baselines3.common.monitor import Monitor
from run_env import RunEnv
from asymmetric_policy import AsymmetricPolicy
from play_run import latest_checkpoint


class Progress(BaseCallback):
    def _on_step(self):
        info = self.locals['infos'][0]
        for key in ('target','speed','cap','streak','switches'):
            self.logger.record_mean('run/'+key,info[key])
        for key, value in info['reward_components'].items():
            self.logger.record_mean('reward/'+key, value)
        if self.locals['dones'][0]:
            self.logger.record_mean('run/survived',float(not info['reason']))
        return True

    def _on_rollout_end(self):
        if self.num_timesteps % (500*args.save_interval)==0:
            checkpoint = out/f'ppo_{self.num_timesteps}'
            self.model.save(checkpoint)
            save_state(checkpoint, env.unwrapped.cap)


def save_state(checkpoint, cap):
    checkpoint.with_suffix('.json').write_text(json.dumps({'cap': cap}), encoding='utf-8')


def restored_cap(checkpoint):
    state = checkpoint.with_suffix('.json')
    if state.is_file():
        return float(json.loads(state.read_text(encoding='utf-8'))['cap'])
    monitor = checkpoint.parent/'monitor.csv'
    cap = 0.5
    if monitor.is_file():
        with monitor.open(encoding='utf-8') as stream:
            for row in csv.DictReader(line for line in stream if not line.startswith('#')):
                try:
                    cap = max(cap, float(row['cap']))
                except (KeyError, ValueError, TypeError):
                    continue
    return cap


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--max_iteration',type=int,default=2000)
    parser.add_argument('--save_interval',type=int,default=50)
    parser.add_argument('--seed',type=int,default=42)
    parser.add_argument('--continue',dest='resume',action='store_true',help='Resume latest run checkpoint')
    parser.add_argument('--start_speed', type=float, help='Initial curriculum cap in m/s')
    args = parser.parse_args()
    if args.start_speed is not None and not .5 <= args.start_speed < float('inf'):
        parser.error('--start_speed must be finite and at least 0.5 m/s')
    if min(args.max_iteration,args.save_interval)<1:
        parser.error('positive iteration counts required')
    torch.set_num_threads(1)
    out = Path(__file__).parent/'runs_cpg'/datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    out.mkdir(parents=True)
    print(out,flush=True)
    env = Monitor(RunEnv(),str(out),info_keywords=('target','speed','cap','reason','streak','switches'))
    if args.start_speed is not None:
        env.unwrapped.cap = args.start_speed
    if args.resume:
        try:
            checkpoint = latest_checkpoint()
        except FileNotFoundError as error:
            parser.error(str(error))
        if args.start_speed is None:
            env.unwrapped.cap = restored_cap(checkpoint)
        model = PPO.load(checkpoint,device='cpu',verbose=1)
        if model.observation_space != env.observation_space:
            parser.error('Checkpoint uses old observations. Start a new run without --continue.')
        model.set_env(env)
        print(f'Resuming {checkpoint} at {model.num_timesteps} steps, cap={env.unwrapped.cap} m/s',flush=True)
    else:
        model = PPO(AsymmetricPolicy,env,n_steps=500,batch_size=100,n_epochs=5,
                    learning_rate=3e-4, gamma=1.0,gae_lambda=.95,clip_range=.2,
                    ent_coef=.005,policy_kwargs=dict(net_arch=dict(pi=[512,256,128],
                    vf=[512,256,128]),activation_fn=torch.nn.ELU,log_std_init=-.7),
                    device='cpu',seed=args.seed,verbose=1)
    model.learn(500*args.max_iteration,callback=Progress(),reset_num_timesteps=not args.resume)
    model.save(out/'final')
    save_state(out/'final.zip', env.unwrapped.cap)
    env.close()
