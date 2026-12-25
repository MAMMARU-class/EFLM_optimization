function [result,folder]=optimize_forward_gait(seed,stage,maxIterations,outputFolder,recoveryRounds)
% Torque-driven swing (6) or coupled alternating gait (7), with passive springs.
root=fileparts(fileparts(mfilename('fullpath')));
source=load(fullfile(seed.stanceFolder,'result.mat'),'result');
stance=source.result.final; fixed=source.result.parameters;
model='multi_body_merged_spring';
if ~isfield(fixed,'springMassMergedIntoL2') || ~fixed.springMassMergedIntoL2, model='multi_body'; end
p=robot_parameters(model);
p.springEnabled=~isfield(fixed,'springEnabled') || fixed.springEnabled;
bodyMass=sum(p.linkMass([1,6]));
bodyCOM=p.linkMass([1,6])'*p.linkCOM([1,6],:)/bodyMass;
p.linkMass([1,6])=0; p.linkInertia([1,6])=0;
mass=bodyMass+2*sum(p.linkMass); L=p.lengthScale; timeRef=sqrt(L/p.g);
Ts=stance.stanceTime; Tf=stance.flightTime; step=Ts+Tf; T=Ts+2*Tf;
distance=stance.speed*step; n=11;
knots=[zeros(1,4),(1:n-4)/(n-3),ones(1,4)];
simple=seed.simplified;
if isfield(seed,'swingTorqueControls')
 swingSeed=seed.swingTorqueControls;
elseif stage==7 && isfield(seed,'trajectory')
 [init_tt,init_rows]=unique(seed.trajectory.time,'stable');
 swingSeed=spline_basis(init_tt/T,knots,3)\seed.trajectory.torque(init_rows,1:2);
else
 [init_tt,init_rows]=unique(simple.t,'stable');
 init_relative=simple.l(init_rows).*[sin(simple.theta(init_rows)),-cos(simple.theta(init_rows))];
 init_hip=simple.foot(init_rows,:)-init_relative;
 [~,init_ankle]=eflm_geometry(simple.q(init_rows,1),simple.q(init_rows,2),simple.springDisplacement(init_rows),p);
 init_q=[init_hip,zeros(numel(init_tt),1),simple.q(init_rows,:),init_ankle];
 init_v=zeros(size(init_q)); init_a=init_v;
 for init_j=1:6
  init_v(:,init_j)=gradient(init_q(:,init_j),init_tt); init_a(:,init_j)=gradient(init_v(:,init_j),init_tt);
 end
 init_tau=zeros(numel(init_tt),2);
 for init_j=1:numel(init_tt)
  [~,~,~,init_d]=torque_dynamics_stage4([init_q(init_j,:)';init_v(init_j,:)'],[0;0],p,true);
  init_f=init_d.mass*init_a(init_j,:)'+init_d.bias-init_d.passive;
  init_tau(init_j,:)=init_f(4:5)';
 end
 swingSeed=spline_basis(init_tt/T,knots,3)\init_tau;
end
swingSeed=max(-p.tauMax,min(p.tauMax,swingSeed));
if stage==6, swingSeed([1,end],:)=stance.tau([end,1],:); end
torqueJumpWeight=1;
stanceSeed=spline_basis(stance.time/Ts,knots,3)\stance.tau;
stanceSeed=max(-p.tauMax,min(p.tauMax,stanceSeed));
stanceSeed([1,end],:)=stance.tau([1,end],:);
% Prescribed hip position, velocity and acceleration for Stage 6.
qStart=stance.state(1,1:12)'; qEnd=stance.state(end,1:12)';
flightPP=cell(1,2); stancePP=cell(1,2);
[startRate,~,~]=torque_dynamics_stage4(qStart,stance.tau(1,:),fixed);
[endRate,~,~]=torque_dynamics_stage4(qEnd,stance.tau(end,:),fixed);
flightMap=[1,0,0,0,0,0;0,1,0,0,0,0;0,0,2,0,0,0;...
 ones(1,6);0:5;[0,0,2,6,12,20]];
for init_j=1:2
 init_coefficients=flightMap\[qEnd(init_j);qEnd(init_j+6)*Tf;endRate(init_j+6)*Tf^2;...
  qStart(init_j)+distance*(init_j==1);qStart(init_j+6)*Tf;startRate(init_j+6)*Tf^2];
 flightPP{init_j}=mkpp([0,Tf],flipud(init_coefficients./Tf.^(0:5)')');
 stancePP{init_j}=spline(stance.time',[qStart(init_j+6),stance.state(:,init_j)',qEnd(init_j+6)]);
end
if stage==6
 x0=reshape(swingSeed(2:end-1,:)/p.tauMax,[],1);
 lower=-ones(size(x0)); upper=ones(size(x0));
else
 target=load(fullfile(source.result.sourceFolder,'result.mat'),'result');
 targetSpeed=target.result.final.body.speed;
 [~,i]=min(abs(seed.trajectory.time-Tf)); other=seed.trajectory.state(i,:)';
 initialQ=[qStart(1:2);qStart(4:6);other(4:6)];
 initialV=[qStart(7:8);qStart(10:12);other(10:12)];
 initialQ(1)=0;
 x0=[stanceSeed(:)/p.tauMax;swingSeed(:)/p.tauMax;0;0;zeros(14,1)];
 lower=[-ones(4*n,1);log(.5);log(.5);-.3*ones(6,1);-.5*ones(8,1)];
 upper=[ones(4*n,1);log(2);log(2);.3*ones(6,1);.5*ones(8,1)];
end
last=[]; cached=[]; best=[]; bestViolation=Inf; bestCost=Inf;
opts=optimoptions('fmincon','Algorithm','sqp','Display','off','MaxIterations',maxIterations,'FiniteDifferenceStepSize',1e-5,...
 'MaxFunctionEvaluations',max(10000,200*maxIterations),'ConstraintTolerance',1e-6);
retain(x0);
assert(~isempty(best),'Initial torque trajectory could not be integrated.');
if maxIterations>0
 progress=stage6_solver_progress('LSQ recovery',min(60,maxIterations),sprintf('Stage %d',stage));
 lsq=optimoptions('lsqnonlin','Display','off','MaxIterations',min(60,maxIterations),'FiniteDifferenceStepSize',1e-5,...
  'OutputFcn',@(x,values,state)track(x,values,state,progress,false,true));
 x=lsqnonlin(@residual,x0,lower,upper,lsq); retain(x);
 for round=1:recoveryRounds
  if bestViolation<=1e-5, break; end
  previousViolation=bestViolation;
  x=best; r=run(x);
  progress=stage6_solver_progress(sprintf('recovery %d',round),maxIterations,sprintf('Stage %d',stage));
  phaseOpts=optimoptions(opts,'OutputFcn',@(x,values,state)track(x,values,state,progress,true,true));
  z=fmincon(@recoveryCost,[x;max([0;r.c;abs(r.e)])],[],[],[],[],...
   [lower;0],[upper;Inf],@relaxed,phaseOpts);
  retain(z(1:end-1));
  fprintf('Stage %d | recovery %d | max violation %.9g\n',stage,round,bestViolation);
  if bestViolation>=previousViolation && isequal(best,x), break; end
 end
 if bestViolation<=1e-5
  progress=stage6_solver_progress('performance',maxIterations,sprintf('Stage %d',stage));
  phaseOpts=optimoptions(opts,'OutputFcn',@(x,values,state)track(x,values,state,progress,false,false));
  x=fmincon(@cost,best,[],[],[],[],lower,upper,@constraints,phaseOpts); retain(x);
 end
end
r=run(best); result=seed;
result.stage=stage; result.forwardDynamics=true; result.variables=best;
result.simplified=simple; result.swingTorqueControls=r.swingControls;
result.stanceTorqueControls=r.stanceControls; result.trajectory=r.trajectory;
result.maxViolation=bestViolation; result.swingConstraintsSatisfied=bestViolation<=1e-5;
result.inequalityResiduals=r.c;
result.equalityResiduals=r.e;
result.controlCount=n; result.jointOptimization=stage==7;
result.matchFootVelocity=true; result.matchFootAcceleration=false; result.matchTorqueRate=false;
result.speed=r.speed; result.cot=r.cot; result.cost=r.cost;
result.stanceTime=r.Ts; result.flightTime=r.Tf; result.swingTime=r.Ts+2*r.Tf;
result.vx0=r.vx0; result.thetaL=r.thetaL; result.r0=r.r0;
result.peakBodyMoment=max(abs(r.trajectory.moment)); result.normalizedMomentCost=r.momentCost;
if stage==7
 result.targetStage1Speed=targetSpeed;
 result.endpointTorqueJump=r.endpointTorqueJump;
 result.torqueJumpWeight=torqueJumpWeight;
 result.torqueJumpCost=r.torqueJumpCost;
end
category='stage6_swing'; if stage==7, category='stage7_joint'; end
folder=fullfile(root,'_logs',category,char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
if ~isempty(outputFolder), folder=char(outputFolder); end
mkdir(folder); save(fullfile(folder,'result.mat'),'result');
fid=fopen(fullfile(folder,'report.txt'),'w');
fprintf(fid,'Stage %d torque-driven forward dynamics\nValid: %d\n',stage,result.swingConstraintsSatisfied);
write_gait_summary(fid,r.speed,r.cot,bestViolation,r.Ts,r.Tf,r.vx0,r.thetaL,r.r0); fclose(fid);
tr=r.trajectory;
stateNames={'hipX','hipZ','pitch','hipAngle','kneeAngle','ankleAngle','hipVx','hipVz','pitchRate','hipRate','kneeRate','ankleRate'};
if stage==6
 data=[tr.time,tr.phase,tr.state,tr.torque,tr.spring,tr.foot,tr.moment,tr.reaction];
 names=[{'time','phase'},stateNames,{'hipTorque','kneeTorque','springDisplacement','relativeFootX','relativeFootZ','bodyMoment','reactionX','reactionZ'}];
else
 data=[tr.time,tr.phase,tr.state,tr.otherState(:,[4:6,10:12]),tr.torque,tr.spring,tr.foot,tr.moment,tr.reaction];
 names=[{'time','phase'},stateNames,{'otherHipAngle','otherKneeAngle','otherAnkleAngle','otherHipRate','otherKneeRate','otherAnkleRate',...
  'hipTorque','kneeTorque','otherHipTorque','otherKneeTorque','springDisplacement','otherSpringDisplacement','footX','footZ','otherFootX','otherFootZ','bodyMoment','reactionX','reactionZ'}];
end
writetable(array2table(data,'VariableNames',names),fullfile(folder,'trajectory.csv'));

 function retain(x)
  r=run(x); if ~isfield(r,'trajectory'), return; end
  violation=max([0;r.c;abs(r.e)]);
  if isempty(best) || (violation<=1e-5 && (bestViolation>1e-5 || r.cost<bestCost)) || (bestViolation>1e-5 && violation<bestViolation)
   best=x; bestViolation=violation; bestCost=r.cost;
  end
 end
 function stop=track(x,values,state,progress,augmented,recoveryPhase)
  if augmented, x=x(1:end-1); end
  retain(x);
  if isfield(values,'fval')
   current=run(x);
   values.constrviolation=max([0;current.c;abs(current.e)]);
  end
  stop=progress(x,values,state);
  stop=stop || (recoveryPhase && bestViolation<=1e-5 && ~strcmp(state,'done'));
 end
 function v=cost(x), r=run(x); v=r.cost; end
 function [c,e]=constraints(x), r=run(x); c=r.c; e=r.e; end
 function v=residual(x), r=run(x); v=[max(0,r.c);r.e]; end
 function [c,e]=relaxed(z), r=run(z(1:end-1)); c=[r.c;r.e;-r.e]-z(end); e=[]; end
 function v=recoveryCost(z)
  r=run(z(1:end-1)); a=[max(0,r.c);abs(r.e)];
  v=z(end)+.5*(sum(a)-max(a))/max(1,numel(a)-1);
 end
 function r=run(x)
  if isequal(x,last), r=cached; return; end
  try
  if stage==6
   sc=swingSeed; sc(2:end-1,:)=reshape(x,[],2)*p.tauMax;
   r=simulateSwing(sc);
  else
   count=2*n; st=reshape(x(1:count),n,2)*p.tauMax;
   sc=reshape(x(count+1:4*n),n,2)*p.tauMax;
   k=4*n; ts=Ts*exp(x(k+1)); tf=Tf*exp(x(k+2));
   q=initialQ; q(3:8)=q(3:8)+x(k+3:k+8);
   v=initialV+x(k+9:k+16).*[L/timeRef;L/timeRef;ones(6,1)/timeRef];
   r=simulateJoint(st,sc,ts,tf,q,v);
  end
  if any(~isfinite([r.c;r.e;r.cost])), error('EFLM:ForwardIntegration','Nonfinite trajectory.'); end
  catch failure
   if ~strcmp(failure.identifier,'EFLM:ForwardIntegration'), rethrow(failure); end
   if stage==6, nc=13; ne=6; else, nc=31; ne=21; end
   r=struct('c',1e3*ones(nc,1),'e',1e3*ones(ne,1),'cost',1e6);
  end
  last=x; cached=r;
 end
 function tau=torque(c,u), tau=(spline_basis(max(0,min(1,u)),knots,3)*c)'; end
 function [h,v,a]=hipAt(t,phase)
  h=zeros(2,1); v=h; a=h;
  for j=1:2
   if phase==2, pp=stancePP{j}; local=t-Tf; shift=distance*(j==1);
   else, pp=flightPP{j}; local=t-(phase==3)*step; shift=(phase==3)*distance*(j==1); end
   h(j)=ppval(pp,local)+shift; dv=derivative(pp); v(j)=ppval(dv,local); a(j)=ppval(derivative(dv),local);
  end
 end
 function pp=derivative(pp)
  [breaks,c,~,order,dim]=unmkpp(pp); pp=mkpp(breaks,c(:,1:end-1).*(order-1:-1:1),dim);
 end
 function [M,b,H,hbias,d,toe]=legTerms(q,v,tau)
  [~,~,toe,d]=torque_dynamics_stage4([q;v],tau,p,true);
  M=d.mass; b=d.passive-d.bias; H=d.springJacobian; hbias=d.springBias;
 end
 function [dy,base,tau,foot,spring]=swingRhs(t,y,phase,sc)
  [h,v,a]=hipAt(t,phase); q=[h;0;y(1:3)]; vel=[v;0;y(4:6)]; tau=torque(sc,t/T);
  [M,b,H,hbias,d,toe]=legTerms(q,vel,tau);
  A=M(4:6,4:6); f=b(4:6)-M(4:6,1:3)*[a;0]; reaction=zeros(6,1);
  g=kinematics_stage4(q,p); spring=g(15)-p.L3;
  if p.springEnabled, acc=A\f;
  else
   solution=[A,-H(4:6)';H(4:6),0]\[f;-hbias-200*(H*vel)-10000*spring];
   acc=solution(1:3); reaction=H'*solution(4);
  end
  dy=[y(4:6);acc]; base=M*[a;0;acc]+d.bias-d.passive-reaction; foot=toe'-h;
 end
 function r=simulateSwing(sc)
  times=[0,Tf,step,T]; y=[qEnd(4:6);qEnd(10:12)]; allT=[]; allY=[]; phases=[];
  for phase=1:3
   t=linspace(times(phase),times(phase+1),121)';
   [t,Y]=ode15s(@(t,y)swingRhs(t,y,phase,sc),t,y,odeOptions(times(phase+1)-times(phase)));
   assertIntegrated(t,Y,times(phase+1));
   y=Y(end,:)'; allT=[allT;t]; allY=[allY;Y]; phases=[phases;phase*ones(numel(t),1)];
  end
  N=numel(allT); state=zeros(N,12); tau=zeros(N,2); foot=tau; base=zeros(N,3); spring=zeros(N,1);
  for j=1:N
   [h,v]=hipAt(allT(j),phases(j)); state(j,:)=[h;0;allY(j,1:3)';v;0;allY(j,4:6)']';
   [~,b,u,f,s]=swingRhs(allT(j),allY(j,:)',phases(j),sc); tau(j,:)=u'; foot(j,:)=f'; base(j,:)=b(1:3)'; spring(j)=s;
  end
  moment=base(:,3); reaction=zeros(N,2);
  for j=1:N
   t=allT(j); phase=phases(j); [h,v,a]=hipAt(t,phase);
   moment(j)=moment(j)+bodyMass*(bodyCOM(2)*a(1)-bodyCOM(1)*(a(2)+p.g));
   if phase==2
    local=t-Tf; z=interp1(stance.time,stance.state(:,1:12),local,'spline')';
    u=interp1(stance.time,stance.tau,local,'spline')';
    [dy,loads]=torque_dynamics_stage4(z,u,fixed);
    [M,b,~,~,supportTerms]=legTerms(z(1:6),z(7:12),u);
    other=M*dy(7:12)-b;
    moment(j)=moment(j)+other(3)-supportTerms.toeJacobian(:,3)'*loads(1:2)';
    reaction(j,:)=loads(1:2);
   else
    shifted=t+step*(2*(phase==1)-1);
    [ut,ix]=unique(allT,'stable'); oy=interp1(ut,allY(ix,:),shifted,'pchip')';
    [~,ob]=swingRhs(shifted,oy,4-phase,sc); moment(j)=moment(j)+ob(3);
   end
  end
  c=limits(state(:,4:6),state(:,10:12),tau,spring,foot(:,2)+state(:,2));
  e=[(y(1:3)-qStart(4:6));(y(4:6)-qStart(10:12))*timeRef];
  power=sum(abs(tau.*state(:,10:11)),2);
  mc=trapz(allT,(1-.5*(phases~=2)).*(moment/p.tauMax).^2)/step;
  tr=struct('time',allT,'phase',phases,'state',state,'torque',tau,'foot',foot,'moment',moment,'reaction',reaction,'spring',spring);
  r=struct('c',c,'e',e,'trajectory',tr,'swingControls',sc,'stanceControls',stanceSeed,...
   'speed',stance.speed,'cot',stance.cot+trapz(allT,power)/(mass*p.g*distance),'cost',100*mc+trapz(allT,sum((tau/p.tauMax).^2,2))/step,...
   'momentCost',mc,'Ts',Ts,'Tf',Tf,'vx0',stance.vx0,'thetaL',stance.gait(2),'r0',stance.gait(3));
 end
 function opt=odeOptions(duration)
  opt=odeset('RelTol',1e-7,'AbsTol',1e-9,'MaxStep',duration/60);
 end
 function assertIntegrated(t,Y,finish)
  if abs(t(end)-finish)>1e-10 || any(~isfinite(Y),'all')
   error('EFLM:ForwardIntegration','The integrator stopped before the phase endpoint.');
  end
 end
 function c=limits(q,v,tau,spring,height)
  [lo,hi,rpm]=motor_envelope(v(:,1:2),p);
  c=[q(:,1:2)-p.jointUpper,p.jointLower-q(:,1:2),(tau-hi)/p.tauMax,(lo-tau)/p.tauMax,abs(rpm)/p.rpmLimit-1,...
   -height/L,(spring-p.smax)/p.smax,(-.001-spring)/p.smax];
  if ~p.springEnabled, c(:,end-1:end)=[spring,-spring]/p.smax; end
  c=max(c,[],1)';
 end
 function r=simulateJoint(st,sc,ts,tf,q,v)
  % One stance followed by flight; the terminal state must equal the initial state with legs swapped.
  duration=ts+tf; sw=ts+2*tf; maps={ [1,2,0,3,4,5],[1,2,0,6,7,8] };
  E=cell(1,2); for side=1:2, E{side}=zeros(6,8); ids=maps{side}; for j=find(ids), E{side}(j,ids(j))=1; end, end
  g=kinematics_stage4(E{1}*q,p); q(1:2)=q(1:2)-g(13:14);
  y0=[q;v]; [~,J]=kinematics_stage4(E{1}*q,p); contactV=J(13:14,:)*E{1}*v;
  y=y0; times=[0,ts,duration]; allT=[]; allY=[]; phases=[];
  for phase=1:2
   t=linspace(times(phase),times(phase+1),121)';
   [t,Y]=ode15s(@(t,y)jointRhs(t,y,phase,E,st,sc,ts,tf),t,y,odeOptions(times(phase+1)-times(phase)));
   assertIntegrated(t,Y,times(phase+1));
   y=Y(end,:)'; allT=[allT;t]; allY=[allY;Y]; phases=[phases;phase*ones(numel(t),1)];
  end
  d=y(1)-q(1); scale=[L;L;ones(6,1)]; vscale=scale/timeRef;
  swap=[1,2,6,7,8,3,4,5]; e=[(y(1:8)-q(swap)-[d;zeros(7,1)])./scale;(y(9:16)-v(swap))./vscale;contactV*timeRef/L];
  N=numel(allT); tau=zeros(N,4); reaction=zeros(N,2); spring=zeros(N,2); feet=zeros(N,4); moment=zeros(N,1); state=zeros(N,12); otherState=state;
  for j=1:N
    [~,u,f,m,s,xy]=jointRhs(allT(j),allY(j,:)',phases(j),E,st,sc,ts,tf); tau(j,:)=u; reaction(j,:)=f; moment(j)=m; spring(j,:)=s; feet(j,:)=xy;
   state(j,:)=[E{1}*allY(j,1:8)';E{1}*allY(j,9:16)']'; otherState(j,:)=[E{2}*allY(j,1:8)';E{2}*allY(j,9:16)']';
  end
  c=[limits(state(:,4:6),state(:,10:12),tau(:,1:2),spring(:,1),feet(:,2));limits(otherState(:,4:6),otherState(:,10:12),tau(:,3:4),spring(:,2),feet(:,4));...
   max(-reaction(:,2))/(mass*p.g);max(abs(reaction(:,1))-p.frictionCoefficient*reaction(:,2))/(mass*p.g);(.001-d)/L;...
   max(vecnorm(feet(phases==1,1:2),2,2))/L;max(abs(feet(phases==1,2)))/L];
  % No impact reset: the next stance toe must already be on the ground and stationary.
  [g,J]=kinematics_stage4(E{2}*y(1:8),p); e=[e;g(14)/L;J(13:14,:)*E{2}*y(9:16)*timeRef/L];
  power=sum(abs(tau.*[state(:,10:11),otherState(:,10:11)]),2);
  cot=trapz(allT,power)/(mass*p.g*max(d,1e-6)); speed=d/duration;
  mc=trapz(allT,(moment/p.tauMax).^2)/duration;
  jump=sc([1,end],:)-st([end,1],:);
  jumpCost=mean((jump(:)/p.tauMax).^2);
  tr=struct('time',allT,'phase',phases,'state',state,'otherState',otherState,'torque',tau,'moment',moment,'reaction',reaction,'spring',spring,'foot',feet);
  g=kinematics_stage4(E{1}*q,p); rel=g(13:14)-q(1:2);
  momentum=bodyMass*v(1); for side=1:2, [~,J]=kinematics_stage4(E{side}*q,p); momentum=momentum+p.linkMass'*J([1:2:12,17:2:2*numel(p.linkMass)+4],:)*E{side}*v; end
  r=struct('c',c,'e',e,'trajectory',tr,'swingControls',sc,'stanceControls',st,'speed',speed,'cot',cot,...
   'endpointTorqueJump',jump,'torqueJumpCost',jumpCost,...
   'cost',100*((speed-targetSpeed)/targetSpeed)^2+cot+mc+torqueJumpWeight*jumpCost,'momentCost',mc,'Ts',ts,'Tf',tf,'vx0',momentum/mass,'thetaL',atan2(rel(1),-rel(2)),'r0',norm(rel));
 end
 function [dy,torques,reaction,moment,spring,feet]=jointRhs(t,y,phase,E,st,sc,ts,tf)
   sw=ts+2*tf;
   q=y(1:8); v=y(9:16); M=zeros(8); M(1:2,1:2)=bodyMass*eye(2); b=zeros(8,1); b(2)=-bodyMass*p.g;
   H=zeros(0,8); rhs=zeros(0,1); terms=cell(1,2); bs=cell(1,2); Ms=cell(1,2); spring=zeros(1,2); feet=zeros(1,4);
   if phase==1, u1=torque(st,t/ts); else, u1=torque(sc,(t-ts)/sw); end
   u2=torque(sc,(tf+t)/sw); torques=[u1',u2']; contactCount=0;
   for side=1:2
    Q=E{side}*q; V=E{side}*v; u=torques(2*side-1:2*side)';
     [m,f,springJac,bias,terms{side},toe]=legTerms(Q,V,u); Ms{side}=m; bs{side}=f;
    M=M+E{side}'*m*E{side}; b=b+E{side}'*f;
    g=kinematics_stage4(Q,p); spring(side)=g(15)-p.L3; feet(2*side-1:2*side)=toe;
    if side==1 && phase==1
     h=terms{side}.toeJacobian*E{side}; H=[H;h]; rhs=[rhs;-terms{side}.toeBias-200*h*v-10000*toe']; contactCount=2;
    end
     if ~p.springEnabled, H=[H;springJac*E{side}]; rhs=[rhs;-bias-200*springJac*V-10000*spring(side)]; end
   end
   if isempty(H), a=M\b; lambda=[]; else, z=[M,-H';H,zeros(size(H,1))]\[b;rhs]; a=z(1:8); lambda=z(9:end); end
   dy=[v;a]; reaction=[0,0]; if contactCount, reaction=lambda(1:2)'; end
   moment=bodyMass*(bodyCOM(2)*a(1)-bodyCOM(1)*(a(2)+p.g));
   for side=1:2, f=Ms{side}*(E{side}*a)-bs{side}; moment=moment+f(3); end
   if contactCount, moment=moment-terms{1}.toeJacobian(:,3)'*reaction'; end
 end
end
