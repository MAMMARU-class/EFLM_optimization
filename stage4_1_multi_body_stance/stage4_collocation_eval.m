function r=stage4_collocation_eval(a,controls,p,cfg,seedAngles,mesh)
% Prescribed COM and foot plus a spline for the passive internal coordinate.
% Its trajectory is constrained by zero actuator torque on the ankle.
n=numel(mesh.u);
b=prescribed_grf_motion(a,p,3,cfg);
op=spline_operators(cfg.controlCount,mesh.u);
t=mesh.u*b.Ts;
cx=b.grf.cx; cz=b.grf.Az*b.grf.cz;
position=[b.x(1)+b.vx(1)*t+b.Ts^2*op.J*cx/p.m,...
 b.z(1)+b.vz(1)*t+b.Ts^2*op.J*cz/p.m-p.g*t.^2/2];
velocity=[b.vx(1)+b.Ts*op.I*cx/p.m,b.vz(1)+b.Ts*op.I*cz/p.m-p.g*t];
force=[op.B*cx,op.B*cz];
spring=p.smax*[0;0;controls(:);0;0];
s=mesh.B*spring; sd=mesh.D*spring/b.Ts; sdd=mesh.A*spring/b.Ts^2;
% Offset follows the seed assembly at the proposed hip position.
angles=seedAngles(:);
for it=1:15
 [g,J]=kinematics_stage4([position(1,:)';0;angles],p);
 err=[g(13:14);g(15)-p.L3];
 if norm(err,inf)<1e-11, break; end
 step=J(13:15,4:6)\err;
 angles=angles-step/max(1,norm(step)/.35);
end
offset=reshape(g([1:12,17:2*numel(p.linkMass)+4]),2,[])*p.linkMass/p.m-position(1,:)';
position=position+offset';
q=[-g(13:14)+b.x(1)*[1;0]+b.z(1)*[0;1];0;angles];
state=zeros(n,12); acceleration=zeros(n,6); toe=zeros(n,2); torque=zeros(n,4); closure=zeros(n,1); reciprocal=zeros(n,1);
mass=repelem(p.linkMass,2);
for i=1:n
 for it=1:15
  [g,J]=kinematics_stage4(q,p);
  [positionError,C]=positionSystem(g,J,position(i,:)',s(i),p);
  if norm(positionError,inf)<1e-10, break; end
  step=C\positionError;
  q=q-step/max(1,norm(step)/.3);
 end
 closure(i)=norm(positionError,inf)/p.lengthScale;
 reciprocal(i)=rcond(C);
 v=C\[0;0;0;velocity(i,:)';sd(i)];
 dt=1e-4/max(1,norm(v));
 [~,Jplus]=kinematics_stage4(q+dt*v,p);
 [~,Jminus]=kinematics_stage4(q-dt*v,p);
 bias=(Jplus-Jminus)*v/(2*dt);
 biasCom=[p.linkMass'*bias([1:2:12,17:2:2*numel(p.linkMass)+4]);p.linkMass'*bias([2:2:12,18:2:2*numel(p.linkMass)+4])]/p.m;
 acc=C\([0;0;0;force(i,:)'/p.m-[0;p.g];sdd(i)]-[bias(13:14);0;biasCom;bias(15)]);
 W=[0 0 1 0 0 0;0 0 1 1 0 0;0 0 1 1 1 0;0 0 1 1 1 -1;J(16,:);0 0 1 0 0 0;repmat(J(16,:),numel(p.linkMass)-6,1)];
 Jc=J([1:12,17:end],:);
 inverse=Jc'*(mass.*(Jc*acc+bias([1:12,17:end])+repmat([0;p.g],numel(p.linkMass),1)))...
  +W'*(p.linkInertia.*(W*acc+[0;0;0;0;bias(16);0;repmat(bias(16),numel(p.linkMass)-6,1)]))-J(13:14,:)'*force(i,:)';
 stopOnset=(p.preload/p.springStopCoefficient)^(1/p.stopExponent);
 springForce=spring_response(max(s(i),0),p)-p.springStopCoefficient*max(stopOnset-s(i),0)^p.stopExponent;
 inverse=inverse+J(15,:)'*springForce;
 inverse(4:5)=inverse(4:5)-p.jointStopCoefficient*(max(p.jointLower'-q(4:5),0).^p.stopExponent-max(q(4:5)-p.jointUpper',0).^p.stopExponent);
 torque(i,:)=inverse([4 5 6 3])';
 state(i,:)=[q;v]';
 acceleration(i,:)=acc';
 toe(i,:)=g(13:14)';
end
[lower,upper,rpm]=motor_envelope(state(:,10:11),p);
joints=state(:,4:5);
c=[reshape(p.jointLower-joints,[],1);reshape(joints-p.jointUpper,[],1);...
 reshape((torque(:,1:2)-upper)/p.tauMax,[],1);reshape((lower-torque(:,1:2))/p.tauMax,[],1);...
 reshape(abs(rpm)/p.rpmLimit-1,[],1);closure-1e-7;1e-8-reciprocal;...
 b.horizontalGRF.shapeConstraints(:);cfg.minGaitDuration/b.T-1];
ceq=torque(:,3)/p.tauMax;
cot=trapz(t,sum(abs(torque(:,1:2).*state(:,10:11)),2))/(p.m*p.g*b.distance);
r=struct('c',c,'ceq',ceq,'maxViolation',max([0;c;abs(ceq)]),'body',b,'time',t,...
 'state',state,'acceleration',acceleration,'toe',toe,'force',force,...
 's',s,'sd',sd,'springControls',spring,'torque',torque,'com',position,'cot',cot,'objective',stage1_target_cost(b.speed,cot,cfg));
end
function [err,C]=positionSystem(g,J,position,s,p)
Jcom=[p.linkMass'*J([1:2:12,17:2:2*numel(p.linkMass)+4],:);p.linkMass'*J([2:2:12,18:2:2*numel(p.linkMass)+4],:)]/p.m;
C=[J(13:14,:);0 0 1 0 0 0;Jcom;J(15,:)];
err=[g(13:14);0;reshape(g([1:12,17:2*numel(p.linkMass)+4]),2,[])*p.linkMass/p.m-position;g(15)-p.L3-s];
end
