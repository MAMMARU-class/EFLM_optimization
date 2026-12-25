import argparse
from pathlib import Path
from datetime import datetime
import torch
from stable_baselines3 import PPO
from stable_baselines3.common.callbacks import BaseCallback
from stable_baselines3.common.monitor import Monitor
from run_env import RunEnv


class Progress(BaseCallback):
    def _on_step(self):
        info = self.locals['infos'][0]
        for key in ('target','speed','cap','streak','switches'):
            self.logger.record_mean('run/'+key,info[key])
        if self.locals['dones'][0]:
            self.logger.record_mean('run/survived',float(not info['reason']))
        return True

    def _on_rollout_end(self):
        if self.num_timesteps % (500*args.save_interval)==0:
            self.model.save(out/f'ppo_{self.num_timesteps}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--max_iteration',type=int,default=2000)
    parser.add_argument('--save_interval',type=int,default=50)
    parser.add_argument('--seed',type=int,default=42)
    args = parser.parse_args()
    if min(args.max_iteration,args.save_interval)<1:
        parser.error('positive iteration counts required')
    torch.set_num_threads(1)
    out = Path(__file__).parent/'runs_cpg'/datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    out.mkdir(parents=True)
    print(out,flush=True)
    env = Monitor(RunEnv(),str(out),info_keywords=('target','speed','cap','reason','streak','switches'))
    model = PPO('MlpPolicy',env,n_steps=500,batch_size=100,n_epochs=5,
                learning_rate=3e-4, gamma=.99,gae_lambda=.95,clip_range=.2,
                ent_coef=.005,policy_kwargs=dict(net_arch=dict(pi=[512,256,128],
                vf=[512,256,128]),activation_fn=torch.nn.ELU,log_std_init=-.7),
                device='cpu',seed=args.seed,verbose=1)
    model.learn(500*args.max_iteration,callback=Progress())
    model.save(out/'final')
    env.close()
