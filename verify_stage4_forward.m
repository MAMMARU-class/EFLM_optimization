function result=verify_stage4_forward(resultFile)
% Replay collocation actuator torques, solving for the contact reactions.
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'));
saved=load(resultFile,'result'); p=saved.result.parameters; reference=saved.result.dense;
[time,keep]=unique(reference.time,'stable');
reference.state=reference.state(keep,:);
reference.torque=reference.torque(keep,:);
actuation=griddedInterpolant(time,reference.torque(:,1:2),'pchip','nearest');
sol=ode15s(@derivative,[time(1),time(end)],reference.state(1,:)',...
 odeset('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',time(end)/100));
assert(sol.x(end)==time(end),'Stage4:ForwardReplay','Forward integration stopped before stance end.');
state=deval(sol,time)';
reaction=zeros(numel(time),3); toe=zeros(numel(time),2);
for i=1:numel(time)
 [~,reaction(i,:),toe(i,:)]=derivative(time(i),state(i,:)');
end
refForce=reference.body.grf;
op=spline_operators(saved.result.settings.controlCount,time/time(end));
required=[op.B*refForce.cx,refForce.Az*op.B*refForce.cz];
result=struct('time',time,'state',state,'reaction',reaction,'toe',toe,...
 'maxHipError',max(vecnorm(state(:,1:2)-reference.state(:,1:2),2,2)),...
 'maxJointError',max(abs(state(:,4:6)-reference.state(:,4:6)),[],'all'),...
 'maxForceError',max(vecnorm(reaction(:,1:2)-required,2,2)),...
 'maxToeError',max(vecnorm(toe,2,2)),...
 'minimumNormalForce',min(reaction(:,2)),...
 'maximumFrictionExcess',max(abs(reaction(:,1))-p.frictionCoefficient*reaction(:,2)));
 function [dy,loads,toePosition]=derivative(t,y)
  [dy,loads,toePosition]=torque_dynamics_stage4(y,actuation(t),p);
 end
end
