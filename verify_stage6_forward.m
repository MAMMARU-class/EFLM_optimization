function report=verify_stage6_forward(folder)
% Replay a saved Stage 6 swing with prescribed hip motion and motor torques.
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'));
saved=load(fullfile(folder,'result.mat'),'result'); r=saved.result;
assert(r.swingConstraintsSatisfied,'Forward replay requires a feasible Stage 6 result.');
p=robot_parameters(r.massModel);
p.linkMass([1,6])=0; p.linkInertia([1,6])=0;
trajectory=r.trajectory;
[time,rows]=unique(trajectory.time,'stable');
state=trajectory.state(rows,:); acceleration=trajectory.acceleration(rows,:);
torque=trajectory.torque(rows,:);
breaks=[time(1),r.flightTime,r.flightTime+r.stanceTime,time(end)];
initial=[state(1,4:5),state(1,10:11)]';
replay=zeros(numel(time),4);
options=odeset('RelTol',1e-9,'AbsTol',1e-10,'MaxStep',r.swingTime/2000);
for phase=1:3
 interval=[breaks(phase),breaks(phase+1)];
 solution=ode15s(@dynamics,interval,initial,options);
 selected=find(time>=interval(1)-1e-12 & time<=interval(2)+1e-12);
 replay(selected,:)=deval(solution,time(selected))';
 initial=deval(solution,interval(2));
end
target=[state(:,4:5),state(:,10:11)];
jointError=replay-target;
foot=zeros(numel(time),2);
for i=1:numel(time)
 foot(i,:)=eflm_geometry(replay(i,1),replay(i,2),0,p);
end
footError=foot-trajectory.foot(rows,:);
report=struct('sourceFolder',folder,'time',time,'replayedJointState',replay,...
 'jointError',jointError,'footError',footError,...
 'maxJointAngleErrorRad',max(abs(jointError(:,1:2)),[],'all'),...
 'maxJointSpeedErrorRadPerSec',max(abs(jointError(:,3:4)),[],'all'),...
 'maxFootErrorM',max(vecnorm(footError,2,2)),...
 'maxFootErrorByPhaseM',zeros(1,3));
for phase=1:3
 selected=time>=breaks(phase)-1e-12 & time<=breaks(phase+1)+1e-12;
 report.maxFootErrorByPhaseM(phase)=max(vecnorm(footError(selected,:),2,2));
end
save(fullfile(folder,'forward_replay.mat'),'report');
fprintf('Forward replay | joint angle %.9g rad | joint speed %.9g rad/s | foot %.9g m\n',...
 report.maxJointAngleErrorRad,report.maxJointSpeedErrorRadPerSec,report.maxFootErrorM);

 function dz=dynamics(t,z)
  h=z(1); k=z(2); rates=z(3:4);
  [~,ankle]=eflm_geometry(h,k,0,p);
  hip=interp1(time,state(:,1:2),t,'pchip')';
  hipRate=interp1(time,state(:,7:8),t,'pchip')';
  hipAcceleration=interp1(time,acceleration(:,1:2),t,'pchip')';
  input=interp1(time,torque,t,'pchip')';
  q=[hip;0;h;k;ankle]; v=[hipRate;0;rates;0];
  [~,~,~,terms]=torque_dynamics_stage4([q;v],[0;0],p);
  springJacobian=terms.springJacobian(4:6);
  v(6)=-springJacobian(1:2)*rates/springJacobian(3);
  [~,~,~,terms]=torque_dynamics_stage4([q;v],[0;0],p);
  tangent=[eye(2);-springJacobian(1:2)/springJacobian(3)];
  springBias=[0;0;-terms.springBias/springJacobian(3)];
  jointRows=4:6;
  mass=terms.mass(jointRows,jointRows);
  known=terms.mass(jointRows,1:3)*[hipAcceleration;0]+mass*springBias+...
   terms.bias(jointRows)-terms.passive(jointRows);
  jointAcceleration=(tangent'*mass*tangent)\(input-tangent'*known);
  dz=[rates;jointAcceleration];
 end
end
