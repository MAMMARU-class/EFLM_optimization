function [result,folder]=run_stage6_swing_optimization(stage5Folder,maxIterations,warmFile,matchFootAcceleration)
% Optimize multibody swing with the Stage 5 foot trajectory as the seed.
if nargin<1 || isempty(stage5Folder)
 root=fileparts(mfilename('fullpath'));
 stage5Folder=fullfile(root,'_logs','stage5_swing','20261215_182954_142');
end
if nargin<2, maxIterations=100; end
if nargin<4, matchFootAcceleration=true; end
seed=load(fullfile(stage5Folder,'result.mat'),'result');
assert(seed.result.simplified.valid,'Stage 6 requires a geometrically valid Stage 5 swing.');
assert(seed.result.controlCount==size(seed.result.simplified.controls,1),...
 'Stage 5 control count does not match the saved spline.');
warm=seed.result;
if nargin>=3 && ~isempty(warmFile)
 prior=load(warmFile,'result');
 warm=prior.result;
 assert(~warm.jointOptimization && warm.controlCount==seed.result.controlCount && ...
  isequal(warm.simplified.controls,seed.result.simplified.controls),...
  'Resume from a Stage 6 result produced from the same Stage 5 spline.');
end
[result,folder]=run_stage4_swing_optimization(seed.result.stanceFolder,maxIterations,false,warm,[],matchFootAcceleration);
result.stage=6;
result.stage5Folder=stage5Folder;
result.endpointCompatibility=checkEndpointCompatibility(seed.result.stanceFolder);
save(fullfile(folder,'result.mat'),'result');
end

function compatibility=checkEndpointCompatibility(stanceFolder)
% At a fixed toe acceleration, spring acceleration is the one free direction.
saved=load(fullfile(stanceFolder,'result.mat'),'result');
stance=saved.result.final;
p=saved.result.parameters;
indices=[1;size(stance.state,1)];
force=zeros(2,2); passiveCompatibleJump=zeros(2,2); minimumResidual=zeros(2,1);
accelerationJump=zeros(2,2);
for i=1:2
 j=indices(i);
 [~,reaction,~,terms]=torque_dynamics_stage4(stance.state(j,1:12)',stance.tau(j,:),p);
 force(i,:)=reaction(1:2);
 toeJacobian=terms.toeJacobian(:,4:6);
 map=[toeJacobian;terms.springJacobian(4:6)];
 direction=terms.mass(4:6,4:6)*(map\[0;0;1]);
 generalizedForce=toeJacobian'*force(i,:)';
 accelerationJump(i,:)=(-toeJacobian*(terms.mass(4:6,4:6)\generalizedForce))';
 minimumResidual(i)=norm(generalizedForce-direction*(direction\generalizedForce));
 if abs(direction(3))>eps(norm(direction))
  corrected=generalizedForce-direction*(generalizedForce(3)/direction(3));
  passiveCompatibleJump(i,:)=corrected(1:2)';
 else
  passiveCompatibleJump(i,:)=NaN;
 end
end
compatibility=struct('phase',{{'touchdown','liftoff'}},'stanceForce',force,...
 'passiveCompatibleMotorTorqueJump',passiveCompatibleJump,'minimumGeneralizedTorqueResidual',minimumResidual,...
 'footAccelerationJumpForMatchingTorque',accelerationJump);
end
