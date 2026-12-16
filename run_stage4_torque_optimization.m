function [result,folder]=run_stage4_torque_optimization(sourceFolder,maxIterations,warmFile,adjustGait,count,hardEqualities,initialForceZero,referenceWeight,objectiveMode,terminalSpringTolerance,legCount)
% Optimize two torque splines with fixed-contact forward dynamics.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(sourceFolder), sourceFolder=fullfile(root,'_logs','stage1_point_mass','20261122_170947_000'); end
if nargin<2, maxIterations=8; end
if nargin<3, warmFile=''; end
if nargin<4, adjustGait=true; end
if nargin<5, count=21; end
if nargin<6, hardEqualities=false; end
if nargin<7, initialForceZero=true; end
if nargin<8, referenceWeight=0; end
if nargin<9, objectiveMode='stage1_tradeoff'; end
if nargin<10, terminalSpringTolerance=1e-6; end
if nargin<11, legCount=1; end
validateattributes(legCount,{'numeric'},{'scalar','integer','>=',1,'<=',2});
validateattributes(terminalSpringTolerance,{'numeric'},{'real','finite','scalar','nonnegative'});
objectiveMode=validatestring(objectiveMode,{'stage1_tradeoff','saved','match_stage1_speed'});
validateattributes(referenceWeight,{'numeric'},{'real','finite','scalar','nonnegative'});
validateattributes(count,{'numeric'},{'scalar','integer','>=',4});
restart=[]; refinement=[];
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'),fullfile(root,'stage1_point_mass'));
saved=load(fullfile(sourceFolder,'result.mat'),'result'); seed=saved.result;
cfg=seed.settings; p=robot_parameters('multi_body_merged_spring');
if legCount==2, p=stage4_fixed_swing_parameters(p); end
cfg.terminalSpringTolerance=terminalSpringTolerance; % m, symmetric about the nominal spring length.
r=seed.final; b=r.body;
if strcmp(objectiveMode,'stage1_tradeoff')
 assert(b.speed>0 && r.cot>0,'Stage 1 speed and CoT references must be positive.');
 cfg.objectiveKind='speed_cot_tradeoff';
 cfg.targetSpeed=b.speed; cfg.targetCoT=r.cot;
end
if strcmp(objectiveMode,'match_stage1_speed')
 cfg.targetSpeed=b.speed; cfg.targetCoT=r.cot;
 cfg.upper(1)=max(cfg.upper(1),6);
 cfg.lower(4)=min(cfg.lower(4),.025);
 cfg.lower(5)=min(cfg.lower(5),.10);
 cfg.minGaitDuration=.05;
end
sourceTime=b.t; sourceTorque=r.tau; angles=r.angles(1,:)';
hip0=[b.x(1);b.z(1)]; v0=[b.vx(1);b.vz(1)];
q0=[hip0;0;angles];
if ~isempty(warmFile)
 saved=load(warmFile);
 if isfield(saved,'result'), prior=saved.result;
 else, prior=struct('x',saved.x,'sourceFolder',sourceFolder,'final',saved.recovered); end
 if isfield(prior,'dense')
  assert(legCount==1,'A collocation warm start requires the single-leg model.');
  d=prior.dense; p=prior.parameters; b=d.body;
  [sourceTime,keep]=unique(d.time,'stable'); sourceTorque=d.torque(keep,1:2);
  q0=d.state(1,1:6)'; v0=[b.vx(1);b.vz(1)];
 else
  assert(strcmp(prior.sourceFolder,sourceFolder),'Continuation must use the same Stage 1 source.');
  restart=prior.x;
  if adjustGait && isfield(prior,'settings')
   oldLower=prior.settings.lower(1:5);
   oldUpper=prior.settings.upper(1:5);
   physicalGait=oldLower+restart(end-4:end).*(oldUpper-oldLower);
   restart(end-4:end)=(physicalGait-cfg.lower(1:5))./(cfg.upper(1:5)-cfg.lower(1:5));
  end
  d=prior.final;
  [bottom,top]=motor_envelope(d.state(:,10:11),p);
  motor=max([bottom-d.tau,d.tau-top],[],2)/p.tauMax;
  cone=(abs(d.force(:,1))-p.frictionCoefficient*d.force(:,2))/(p.m*p.g);
  traces=[motor,cone,-d.force(:,2)/(p.m*p.g),d.spring(:,1)/p.smax];
  for diagnostic=1:size(traces,2)
   [~,rank]=sort(traces(:,diagnostic),'descend');
   selected=rank(1:min(12,numel(rank)));
   refinement=[refinement;d.time(selected)/d.time(end)]; %#ok<AGROW>
  end
 end
end
[geometry,J]=kinematics_stage4(q0,p);
assert(isfield(p,'springMassMergedIntoL2') && p.springMassMergedIntoL2,...
 'Stage 4 continuation requires a merged-spring warm start.');
assert(norm([geometry(13:14);geometry(15)-p.L3],inf)<1e-7,'Initial contact and spring length must agree.');
Jcom=[p.linkMass'*J(1:2:12,:);p.linkMass'*J(2:2:12,:)]/p.m;
initialMap=[J(13:14,:);0 0 1 0 0 0;Jcom;J(15,:)];
com0=reshape(geometry(1:12),2,6)*p.linkMass/p.m;
knots=[zeros(1,3),linspace(0,1,count-2),ones(1,3)];
spanCount=count-3;
localNodes=(0:3)'/3;
localPowers=localNodes.^(0:3);
polynomialBasis=zeros(4,spanCount,count);
for span=1:spanCount
 samples=(span-1+localNodes)/spanCount;
 polynomialBasis(:,span,:)=reshape(localPowers\spline_basis(samples,knots,3),4,1,count);
end
polynomialBasis=reshape(polynomialBasis,4*spanCount,count);
u=sourceTime/b.Ts; weights=sqrt([u(2)-u(1);u(3:end)-u(1:end-2);u(end)-u(end-1)]/2);
coef=(spline_basis(u,knots,3).*weights)\(sourceTorque.*weights);
x0=[reshape(coef/p.tauMax,1,[]),v0(2)];
lower=[-ones(1,2*count),-4]; upper=[ones(1,2*count),2];
gaitLower=cfg.lower(1:5); gaitWidth=cfg.upper(1:5)-gaitLower;
gait0=[v0(1),atan2(-q0(1),q0(2)),norm(q0(1:2)),b.Ts,b.Ts/b.T];
if adjustGait
 x0=[x0,(gait0-gaitLower)./gaitWidth];
 lower=[lower,zeros(1,5)]; upper=[upper,ones(1,5)];
end
if ~isempty(restart)
 extra=1+5*double(adjustGait);
 oldCount=(numel(restart)-extra)/2;
 assert(oldCount>=4 && oldCount==floor(oldCount),'Continuation requires the same gait variable setting.');
 if oldCount==count
  x0=restart;
 else
  uFit=linspace(0,1,401)';
  oldKnots=[zeros(1,3),linspace(0,1,oldCount-2),ones(1,3)];
  oldTorque=spline_basis(uFit,oldKnots,3)*reshape(restart(1:2*oldCount),oldCount,2);
  fit=spline_basis(uFit,knots,3)\oldTorque;
  x0=[fit(:)',restart(2*oldCount+1:end)];
 end
end
x0=max(lower,min(upper,x0));
T=b.T; Ts=b.Ts; Tf=b.Tf;
forceScale=p.m*p.g; tolerance=1e-5;
referenceBody=seed.final.body;
referencePhase=referenceBody.t/referenceBody.Ts;
referenceForce=griddedInterpolant(referencePhase,[referenceBody.Fx,referenceBody.Fz]/...
 (seed.parameters.m*seed.parameters.g),'pchip','nearest');
referenceSpring=griddedInterpolant(referencePhase,seed.final.s,'pchip','nearest');
referenceHip=[referenceBody.x(1),referenceBody.z(1)];
referenceVelocity=[referenceBody.vx(1),referenceBody.vz(1)];
folder=fullfile(root,'_logs','stage4_torque',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
checkpointFolder=fullfile(folder,'checkpoints'); mkdir(checkpointFolder);
phase='recovery';
save(fullfile(folder,'settings.mat'),'cfg','p','sourceFolder','warmFile','count','knots','q0','v0','T','Ts','Tf','x0','adjustGait','gait0','hardEqualities','initialForceZero','referenceWeight','objectiveMode');
last=[]; cached=[];
initial=evaluate(x0);
save(fullfile(folder,'initial.mat'),'initial');
bestX=x0; bestResidual=initial.maxViolation;
denseInitial=calculate(x0,601,true);
initialFeasible=denseInitial.completed && denseInitial.maxViolation<=tolerance;
if maxIterations>0 && ~initialFeasible && ~isempty(restart) && initial.maxViolation<.08
 lsOptions=optimoptions('lsqnonlin','Display','iter','MaxIterations',min(12,maxIterations),...
  'FiniteDifferenceStepSize',1e-5,'FunctionTolerance',1e-12,'StepTolerance',1e-10);
 repaired=lsqnonlin(@restorationResidual,x0,lower,upper,lsOptions);
 check=evaluate(repaired);
 if check.maxViolation<bestResidual, bestX=repaired; bestResidual=check.maxViolation; end
end
z0=[bestX,bestResidual];
options=optimoptions('fmincon','Algorithm','sqp','Display','iter','MaxIterations',max(1,maxIterations),...
 'ConstraintTolerance',tolerance,'FiniteDifferenceStepSize',2e-5,'MaxFunctionEvaluations',4000,'OutputFcn',@recordCheckpoint);
clock=tic;
if maxIterations>0 && ~initialFeasible
 [z,~,recoveryFlag,recovery]=fmincon(@(z) z(end),z0,[],[],[],[],...
  [lower,0],[upper,Inf],@relaxed,options);
 x=z(1:end-1);
else
 x=x0; recovery=[]; recoveryFlag=[];
end
recoverySeconds=toc(clock);
recovered=evaluate(x);
save(fullfile(folder,'recovery.mat'),'recovered','recovery','recoveryFlag','recoverySeconds','x');
dense=calculate(x,601,true);
if ~isequal(x,bestX)
 bestDense=calculate(bestX,601,true);
 if bestDense.completed && bestDense.maxViolation<dense.maxViolation, x=bestX; dense=bestDense; end
end
performance=[]; performanceSeconds=0;
if maxIterations>0 && dense.completed && dense.maxViolation<=tolerance
 recoveredDense=dense; recoveredX=x;
 save(fullfile(folder,'feasible_recovery.mat'),'recoveredDense','recoveredX');
 phase='performance'; clock=tic;
 performanceLower=lower; performanceUpper=upper;
 if referenceWeight>0 || strcmp(objectiveMode,'stage1_tradeoff')
  radius=.025;
  performanceLower=max(lower,x-radius);
  performanceUpper=min(upper,x+radius);
 end
 [candidate,~,~,performance]=fmincon(@cost,x,[],[],[],[],...
  performanceLower,performanceUpper,@constraints,options);
 performanceSeconds=toc(clock);
 for fraction=2.^-(0:9)
  trialX=x+fraction*(candidate-x);
  checked=calculate(trialX,601,true);
  if checked.completed && checked.maxViolation<=tolerance && checked.objective<dense.objective && ...
    (referenceWeight==0 || checked.referenceCost<dense.referenceCost)
   x=trialX; dense=checked;
   break;
  end
 end
end
result=struct('initial',initial,'recovered',recovered,'final',dense,'x',x,'parameters',p,...
 'settings',cfg,'sourceFolder',sourceFolder,'warmFile',warmFile,'recovery',recovery,...
 'recoveryFlag',recoveryFlag,'recoverySeconds',recoverySeconds,'performance',performance,...
 'performanceSeconds',performanceSeconds,'controlCount',count,'adjustGait',adjustGait,'initialForceZero',initialForceZero,'referenceWeight',referenceWeight,'objectiveMode',objectiveMode,'denseInitial',denseInitial,'valid',dense.completed && dense.maxViolation<=tolerance);
save(fullfile(folder,'result.mat'),'result');
checkpoint=struct('x',result.x,'valid',result.valid,'phase','final');
save(fullfile(checkpointFolder,'final.mat'),'checkpoint');
writeOutputs();
render_stage4_torque_outputs(folder);
 function stop=recordCheckpoint(y,values,state)
  stop=false;
  current=reshape(y(1:numel(x0)),1,[]);
  trial=evaluate(current);
  if strcmp(phase,'recovery') && trial.completed && trial.maxViolation<bestResidual
   bestX=current; bestResidual=trial.maxViolation;
  end
  checkpoint=struct('x',current,'solverVariables',y,'values',values,'state',state,'phase',phase);
  file=fullfile(checkpointFolder,[phase,'_latest.mat']);
  temporary=[file,'.tmp.mat'];
  save(temporary,'checkpoint');
  movefile(temporary,file,'f');
 end
 function residual=restorationResidual(y)
  check=evaluate(y);
  residual=[max(0,check.nodeConstraints);4*check.ceq];
 end
 function value=cost(y)
  r=evaluate(y); value=r.objective;
  if ~r.completed || ~isfinite(value), value=100+sum(log1p(abs([max(0,r.c);r.ceq])).^2); end
 end
 function [c,e]=constraints(y)
  r=evaluate(y); c=r.nodeConstraints; e=r.ceq;
 end
 function [c,e]=relaxed(y)
  [values,residual]=constraints(y(1:end-1));
  if hardEqualities
   c=values-y(end); e=residual;
  else
   c=[values;residual;-residual]-y(end); e=[];
  end
 end
 function r=evaluate(y)
  if isequal(y,last), r=cached; return; end
  samples=81;
  if strcmp(objectiveMode,'match_stage1_speed') && hardEqualities, samples=161; end
  r=calculate(y,samples,false); cached=r; last=y;
 end
 function r=calculate(y,n,denseCheck)
  coefficients=p.tauMax*reshape(y(1:2*count),count,2);
  polynomials=polynomialBasis*coefficients;
  vz0=y(2*count+1);
  gait=gait0;
  if adjustGait, gait=gaitLower+y(2*count+2:end).*gaitWidth; end
  vx0=gait(1); stanceTime=gait(4); period=stanceTime/gait(5); flightTime=period-stanceTime;
  if adjustGait
   [pose,map,center,closure]=startGeometry(gait);
  else
   pose=q0; map=initialMap; center=com0; closure=0;
  end
  vel0=map\[0;0;0;vx0;vz0;0];
  state0=[pose;vel0;0;0;0];
  relTol=1e-6; step=stanceTime/30;
  if hardEqualities, relTol=1e-7; step=stanceTime/60; end
  if denseCheck || (strcmp(objectiveMode,'match_stage1_speed') && hardEqualities)
   relTol=1e-8; step=stanceTime/100;
  end
  opts=odeset('RelTol',relTol,'AbsTol',relTol*.01,'MaxStep',step,'Events',@guard);
  sol=ode15s(@rhs,[0,stanceTime],state0,opts);
  grid=linspace(0,1,n)';
  if ~denseCheck, grid=unique([grid;refinement]); end
  t=grid*sol.x(end);
  n=numel(t);
  state=deval(sol,t)';
  tau=spline_basis(t/stanceTime,knots,3)*coefficients;
  force=zeros(n,3); spring=zeros(n,2); com=zeros(n,2); toe=zeros(n,2);
  for k=1:n
   [~,force(k,:),toe(k,:)]=torque_dynamics_stage4(state(k,1:12)',tau(k,:),p);
   [g,jac]=kinematics_stage4(state(k,1:6)',p);
   spring(k,:)=[g(15)-p.L3,jac(15,:)*state(k,7:12)'];
   com(k,:)=(reshape(g(1:12),2,6)*p.linkMass/p.m)';
  end
  [lo,hi,rpm]=motor_envelope(state(:,10:11),p);
  joints=state(:,4:5);
  terminalSpringResidual=([spring(end,1);-spring(end,1)]-cfg.terminalSpringTolerance)/p.smax;
  c=[max([p.jointLower-joints,joints-p.jointUpper],[],'all');...
   max([lo-tau,tau-hi],[],'all')/p.tauMax;max(abs(rpm),[],'all')/p.rpmLimit-1;...
   max(spring(:,1))/p.smax-1;max(terminalSpringResidual);...
   -min(force(:,2))/forceScale;max(abs(force(:,1))-p.frictionCoefficient*force(:,2))/forceScale;...
   max(abs(toe),[],'all')/p.lengthScale-1e-5;(stanceTime-t(end))/stanceTime;cfg.minGaitDuration/period-1;closure];
  % Keep time-local constraints visible to SQP instead of differentiating a max.
  % Endpoint friction follows from the explicitly zero endpoint reactions.
  interior=2:n-1;
  contact=interior;
  if ~initialForceZero, contact=1:n-1; end
  cone=force(contact,1)/forceScale;
  capacity=p.frictionCoefficient*force(contact,2)/forceScale;
  nodes=[reshape(p.jointLower-joints,[],1);reshape(joints-p.jointUpper,[],1);...
   reshape((lo-tau)/p.tauMax,[],1);reshape((tau-hi)/p.tauMax,[],1);...
   reshape(abs(rpm)/p.rpmLimit-1,[],1);spring(interior,1)/p.smax-1;...
   terminalSpringResidual;-force(contact,2)/forceScale;...
   cone-capacity;-cone-capacity;c(end-3:end)];
  if isfield(p,'fixedSwing')
   swingClearance=(p.fixedSwing.length-state(:,2))/p.lengthScale;
   c=[c;max(swingClearance)];
   nodes=[nodes;swingClearance];
  end
  impulse=state(end,13:14);
  verticalMoment=state(end,15);
  heightResidual=vz0*period-p.g*period^2/2+(period*impulse(2)-verticalMoment)/p.m;
  e=[impulse(1)/(forceScale*period);impulse(2)/(forceScale*period)-1;heightResidual/p.lengthScale;...
   spring(end,2)/sqrt(p.g*p.lengthScale);...
   force(end,1:2)'/forceScale];
  if initialForceZero, e=[e;force(1,1:2)'/forceScale]; end
  forwardVelocity=vx0+impulse(1)/p.m;
  distance=com(end,1)-center(1)+flightTime*forwardVelocity;
  work=trapz(t,sum(abs(tau.*state(:,10:11)),2));
  cot=work/(forceScale*max(distance,eps)); speed=distance/period;
  phaseTime=t/stanceTime;
  forceError=force(:,1:2)/forceScale-referenceForce(phaseTime);
  forceCost=trapz(phaseTime,forceError.^2,1);
  poseCost=sum(((state(1,1:2)-referenceHip)/p.lengthScale).^2)+...
   sum((state(1,4:6)-seed.final.angles(1,:)).^2);
  velocityCost=sum((state(1,7:8)-referenceVelocity).^2)/(p.g*p.lengthScale);
  timingCost=((stanceTime-referenceBody.Ts)/referenceBody.Ts)^2+...
   ((period-referenceBody.T)/referenceBody.T)^2;
  springCost=trapz(phaseTime,((spring(:,1)-referenceSpring(phaseTime))/p.smax).^2);
  referenceCost=forceCost(2)+.3*forceCost(1)+.15*(poseCost+velocityCost+timingCost)+.1*springCost;
  gaitCost=stage1_target_cost(speed,cot,cfg);
  if strcmp(objectiveMode,'match_stage1_speed')
   gaitCost=((speed-cfg.targetSpeed)/cfg.targetSpeed)^2;
  end
  r=struct('completed',t(end)==stanceTime,'time',t,'state',state,'force',force,'tau',tau,...
   'spring',spring,'com',com,'toe',toe,'impulse',impulse,'verticalMoment',verticalMoment,...
   'stanceTime',stanceTime,'flightTime',flightTime,'period',period,'vx0',vx0,'vz0',vz0,'gait',gait,...
   'heightResidual',heightResidual,'speed',speed,'cot',cot,'c',c,'ceq',e,...
   'nodeConstraints',nodes,'gaitCost',gaitCost,'referenceCost',referenceCost,'forceCost',forceCost,...
   'objective',gaitCost+referenceWeight*referenceCost,'maxViolation',max([0;c;abs(e)]));
  function dy=rhs(time,y)
   scaled=time/stanceTime*spanCount;
   span=min(spanCount,max(1,floor(scaled)+1));
   local=scaled-span+1;
   rows=4*(span-1)+(1:4);
   torque=[1,local,local^2,local^3]*polynomials(rows,:);
   [dy,reaction]=torque_dynamics_stage4(y(1:12),torque,p);
   dy=[dy;reaction(1:2)';time*reaction(2)];
  end
  function [value,terminal,direction]=guard(~,y)
   value=4*p.rpmLimit*pi/30-max(abs(y(10:12)));
   terminal=1; direction=-1;
  end
 end
 function [pose,map,center,closure]=startGeometry(gait)
  hip=[-gait(3)*sin(gait(2));gait(3)*cos(gait(2))];
  pose=[hip;0;q0(4:6)];
  for iteration=1:18
   [g,jacobian]=kinematics_stage4(pose,p);
   err=[g(13:14);g(15)-p.L3];
   if norm(err,inf)<1e-11, break; end
   delta=jacobian(13:15,4:6)\err;
   pose(4:6)=pose(4:6)-delta/max(1,norm(delta)/.25);
  end
  [g,jacobian]=kinematics_stage4(pose,p);
  closure=norm([g(13:14);g(15)-p.L3],inf)/p.lengthScale;
  jacCOM=[p.linkMass'*jacobian(1:2:12,:);p.linkMass'*jacobian(2:2:12,:)]/p.m;
  map=[jacobian(13:14,:);0 0 1 0 0 0;jacCOM;jacobian(15,:)];
  center=reshape(g(1:12),2,6)*p.linkMass/p.m;
 end
 function writeOutputs()
  r=result.final;
  tableData=[r.time,r.state(:,1:12),r.tau,r.force,r.spring,r.com];
  columns={'t','hipX','hipZ','pitch','hip','knee','ankle','hipVx','hipVz','pitchRate',...
   'hipRate','kneeRate','ankleRate','hipTorque','kneeTorque','Fx','Fz','bodyMoment','spring','springRate','comX','comZ'};
  writetable(array2table(tableData,'VariableNames',columns),fullfile(folder,'trajectory.csv'));
  fid=fopen(fullfile(folder,'report.txt'),'w'); closeFile=onCleanup(@()fclose(fid));
  fprintf(fid,'Torque-driven Stage 4 | %d free controls per joint\nValid: %d\nRecovery elapsed [s]: %.9g\nPerformance elapsed [s]: %.9g\n',...
   count,result.valid,recoverySeconds,performanceSeconds);
  fprintf(fid,'Require zero initial reaction: %d\n',initialForceZero);
  fprintf(fid,'Leg count: %d\nSystem mass [kg]: %.9g\n',legCount,p.m);
  if isfield(p,'fixedSwing')
   fprintf(fid,'Fixed swing angles [deg]: %s\nFixed swing length [m]: %.9g\nMinimum swing toe clearance [m]: %.9g\n',...
    mat2str(rad2deg(p.fixedSwing.angles),7),p.fixedSwing.length,min(r.state(:,2))-p.fixedSwing.length);
  end
  fprintf(fid,'Initial violation: %.9g\nFinal violation: %.9g\nIntegrated time [s]: %.9g of %.9g\n',...
   result.initial.maxViolation,r.maxViolation,r.time(end),r.stanceTime);
  fprintf(fid,'Impulse [N s]: %s\nHeight periodic residual [m]: %.9g\nSpeed [m/s]: %.9g\nCoT: %.9g\n',...
   mat2str(r.impulse,9),r.heightResidual,r.speed,r.cot);
  fprintf(fid,'Objective mode: %s\nSpeed and CoT references: %.12g %.12g\n',...
   objectiveMode,cfg.targetSpeed,cfg.targetCoT);
  if strcmp(objectiveMode,'match_stage1_speed')
   fprintf(fid,'Gait objective: squared relative error from Stage 1 speed\n');
  else
   fprintf(fid,'Speed and CoT weights: %.9g %.9g\n',cfg.w1,cfg.w2);
  end
  fprintf(fid,'Minimum gait period [s]: %.9g\nInitial COM horizontal speed bounds [m/s]: %s\n',cfg.minGaitDuration,mat2str([cfg.lower(1),cfg.upper(1)]));
  fprintf(fid,'Final gait period [s]: %.9g\n',result.final.period);
  fprintf(fid,'Terminal spring displacement band [m]: +/-%.9g\n',cfg.terminalSpringTolerance);
  fprintf(fid,'Minimum and terminal spring displacement [m]: %.9g %.9g\n',...
   min(r.spring(:,1)),r.spring(end,1));
  fprintf(fid,'Stage 1 reference weight: %.9g\nStage 1 tracking cost initial/final: %.9g %.9g\n', ...
   referenceWeight,result.denseInitial.referenceCost,r.referenceCost);
  fprintf(fid,'Objective initial/final: %.9g %.9g\nFz normalized RMS initial/final: %.9g %.9g\n', ...
   result.denseInitial.objective,r.objective,sqrt(result.denseInitial.forceCost(2)),sqrt(r.forceCost(2)));
  fprintf(fid,'Inequality residuals: %s\nEquality residuals: %s\n',mat2str(r.c',9),mat2str(r.ceq',9));
  fig=figure('Visible','off'); finish=onCleanup(@()close(fig));
  tiledlayout(fig,2,2);
  nexttile; hold on;
  plot(referencePhase*100,referenceBody.Fx,'--','Color',[0 0.447 0.741]);
  plot(referencePhase*100,referenceBody.Fz,'--','Color',[0.85 0.325 0.098]);
  plot(r.time/r.stanceTime*100,r.force(:,1),'Color',[0 0.447 0.741]);
  plot(r.time/r.stanceTime*100,r.force(:,2),'Color',[0.85 0.325 0.098]);
  legend({'F_x  Stage 1','F_z  Stage 1','F_x  Stage 4','F_z  Stage 4'},'Location','southoutside','NumColumns',2);
  xlabel('Stance [%]'); ylabel('GRF [N]'); grid on
  nexttile; hold on;
  plot(referencePhase*100,seed.final.tau(:,1),'--','Color',[0 0.447 0.741]);
  plot(referencePhase*100,seed.final.tau(:,2),'--','Color',[0.85 0.325 0.098]);
  plot(r.time/r.stanceTime*100,r.tau(:,1),'-','Color',[0 0.447 0.741]);
  plot(r.time/r.stanceTime*100,r.tau(:,2),'-','Color',[0.85 0.325 0.098]);
  legend({'Hip Stage 1','Knee Stage 1','Hip Stage 4','Knee Stage 4'},'Location','southoutside','NumColumns',2);
  xlabel('Stance [%]'); ylabel('Torque [Nm]'); grid on
  nexttile; hold on;
  plot(referencePhase*100,seed.final.s*1000,'--','Color',[0 0.447 0.741]);
  plot(r.time/r.stanceTime*100,r.spring(:,1)*1000,'-','Color',[0 0.447 0.741]);
  legend({'Stage 1','Stage 4'},'Location','southoutside','NumColumns',2);
  xlabel('Stance [%]'); ylabel('Spring [mm]'); grid on
  nexttile; plot(r.time/r.stanceTime*100,r.force(:,3)); xlabel('Stance [%]'); ylabel('Body moment [Nm]'); grid on
  mkdir(fullfile(folder,'plots')); exportgraphics(fig,fullfile(folder,'plots','stance.png'));
 end
end
