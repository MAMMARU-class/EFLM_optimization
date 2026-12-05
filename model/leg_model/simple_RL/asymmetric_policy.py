"""SB3 policy with physical observations for the actor and extra critic state."""
from torch import nn
from stable_baselines3.common.policies import MultiInputActorCriticPolicy
from stable_baselines3.common.torch_layers import create_mlp


class ActorCriticNetworks(nn.Module):
    def __init__(self, actor_size, critic_size, net_arch, activation_fn):
        super().__init__()
        self.actor_size = actor_size
        actor_layers = net_arch["pi"] if isinstance(net_arch, dict) else net_arch
        critic_layers = net_arch["vf"] if isinstance(net_arch, dict) else net_arch
        self.latent_dim_pi = actor_layers[-1] if actor_layers else actor_size
        self.latent_dim_vf = critic_layers[-1] if critic_layers else critic_size
        self.policy_net = nn.Sequential(*create_mlp(actor_size, 0, actor_layers, activation_fn))
        self.value_net = nn.Sequential(*create_mlp(critic_size, 0, critic_layers, activation_fn))

    def forward_actor(self, features):
        return self.policy_net(features[..., :self.actor_size])

    def forward_critic(self, features):
        return self.value_net(features)

    def forward(self, features):
        return self.forward_actor(features), self.forward_critic(features)


class AsymmetricPolicy(MultiInputActorCriticPolicy):
    def _build_mlp_extractor(self):
        # CombinedExtractor concatenates Dict entries in observation-space order.
        if list(self.observation_space.spaces) != ["actor", "critic_extra"]:
            raise ValueError("Expected actor features followed by critic-only features.")
        self.mlp_extractor = ActorCriticNetworks(
            self.observation_space["actor"].shape[0], self.features_dim,
            self.net_arch, self.activation_fn,
        )
