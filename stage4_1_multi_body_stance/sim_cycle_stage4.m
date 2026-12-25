function r=sim_cycle_stage4(a,p,cfg,seedAngles,n)
if nargin<5, n=61; end
names={'jointAngle','motorTorque','springUpper','motorSpeed','springLower',...
 'conditioning','footPosition','comPosition','integration','initialization'};
r=struct('completed',false,'objective',NaN,'c',ones(numel(names),1),...
 'ceq',ones(2,1),'maxViolation',1,'error','','constraintNames',{names});
try
 b=prescribed_grf_motion(a,p,n,cfg);
 options=optimoptions('fsolve','Display','off','FunctionTolerance',1e-14,...
  'StepTolerance',1e-14,'OptimalityTolerance',1e-14);
 [angles,err]=fsolve(@initialResidual,seedAngles(:),options);
 r.c(end)=norm(err,inf);
 if norm(err)>1e-6
  error('Stage4:Initialization','Initial hip and spring closure residual %g',norm(err));
 end
 hip0=[b.x(1);b.z(1)];
 q=[hip0;0;angles];
 [g,J]=kinematics_stage4(q,p);
 offset=reshape(g([1:12,17:2*numel(p.linkMass)+4]),2,[])*p.linkMass/p.m-hip0;
 b.x=b.x+offset(1); b.z=b.z+offset(2);
 b.flightX=b.flightX+offset(1); b.flightZ=b.flightZ+offset(2);
 r.initialHip=hip0; r.comOffset=offset; r.body=b;
 Jcom=[p.linkMass'*J([1:2:12,17:2:2*numel(p.linkMass)+4],:);p.linkMass'*J([2:2:12,18:2:2*numel(p.linkMass)+4],:)]/p.m;
 C=[J(13:14,:);0 0 1 0 0 0;Jcom;J(15,:)];
 qd=C\[0;0;0;b.vx(1);b.vz(1);0];
 t=0; state=[q;qd]';
 try
  sol=ode15s(@rhs,[0,b.Ts],[q;qd],odeset('RelTol',2e-6,'AbsTol',1e-8,'MaxStep',b.Ts/30,'Events',@speedGuard));
  t=unique([b.t(b.t<=sol.x(end));sol.x(end)]);
  state=deval(sol,t)';
  if ~isempty(sol.xe), r.error='Numerical speed guard reached before stance end.'; end
 catch integrationError
  r.error=integrationError.message;
 end
 r.completed=t(end)==b.Ts;
 if ~r.completed && isempty(r.error), r.error='Integration stopped before stance end.'; end
 r.time=t; r.state=state;
 if ~r.completed, r.partialTime=t; r.partialState=state; end
 count=numel(t);
 tau=zeros(count,3); s=zeros(count,1); sd=s; rc=s; residual=s;
 foot=zeros(count,2); com=foot; comVelocity=foot;
 [force,referenceCOM]=prescribedAt(t);
 for i=1:count
  qi=state(i,1:6)'; vi=state(i,7:12)';
  [~,tau(i,:),rc(i),residual(i)]=motion_equation_stage4(qi,vi,force(i,:)',p);
  [g,J]=kinematics_stage4(qi,p);
  s(i)=g(15)-p.L3; sd(i)=J(15,:)*vi; foot(i,:)=g(13:14)';
  com(i,:)=(reshape(g([1:12,17:2*numel(p.linkMass)+4]),2,[])*p.linkMass/p.m)';
  comVelocity(i,:)=[p.linkMass'*J([1:2:12,17:2:2*numel(p.linkMass)+4],:)*vi,p.linkMass'*J([2:2:12,18:2:2*numel(p.linkMass)+4],:)*vi]/p.m;
 end
 [lower,upper,rpm]=motor_envelope(state(:,10:11),p);
 joint=state(:,4:5);
 r.c=[max([p.jointLower-joint,joint-p.jointUpper],[],'all');...
  max([tau(:,1:2)-upper,lower-tau(:,1:2)],[],'all')/p.tauMax;...
  max(s)/p.smax-1;max(abs(rpm),[],'all')/p.rpmLimit-1;-min(s)/p.smax;...
  1-min(rc)/1e-10;max(abs(foot),[],'all')/p.lengthScale-1e-5;...
  max(abs(com-referenceCOM),[],'all')/p.lengthScale-1e-4;...
  (b.Ts-t(end))/b.Ts;norm(err,inf)];
 r.tau=tau(:,1:2); r.externalMoment=tau(:,3); r.s=s; r.sd=sd;
 r.rcond=rc; r.linearResidual=residual; r.footResidual=foot;
 r.com=com; r.comVelocity=comVelocity;
 if r.completed
  r.ceq=[s(end)/p.smax;sd(end)/sqrt(p.g*p.lengthScale)];
  r.energy=trapz(t,sum(abs(r.tau.*state(:,10:11)),2));
  r.cot=r.energy/(p.m*p.g*b.distance);
  r.objective=stage1_target_cost(b.speed,r.cot,cfg);
 else
  % Terminal states are unavailable. The separate integration residual covers them.
  r.ceq=zeros(2,1);
 end
catch exception
 r.completed=false;
 r.error=getReport(exception,'basic','hyperlinks','off');
end
r.maxViolation=max([0;r.c;abs(r.ceq)]);
 function e=initialResidual(angles)
  g=kinematics_stage4([b.x(1);b.z(1);0;angles],p);
  e=[g(13:14);g(15)-p.L3]/p.lengthScale;
 end
 function [force,position]=prescribedAt(time)
  op=spline_operators(cfg.controlCount,time/b.Ts);
  force=[op.B*b.grf.cx,b.grf.Az*op.B*b.grf.cz];
  if nargout>1
   position=[b.x(1)+b.vx(1)*time+b.Ts^2*op.J*b.grf.cx/p.m,...
    b.z(1)+b.vz(1)*time+b.Ts^2*b.grf.Az*op.J*b.grf.cz/p.m-p.g*time.^2/2];
  end
 end
 function [value,terminal,direction]=speedGuard(~,y)
  % Keep failed candidates away from the velocity blow-up near singularity.
  value=4*p.rpmLimit*(2*pi/60)-max(abs(y(10:12)));
  terminal=1; direction=-1;
 end
 function derivative=rhs(time,y)
  acc=motion_equation_stage4(y(1:6),y(7:12),prescribedAt(time)',p);
  derivative=[y(7:12);acc];
 end
end
