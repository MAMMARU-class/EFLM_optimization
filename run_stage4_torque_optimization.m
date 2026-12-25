function [result,folder]=run_stage4_torque_optimization(sourceFolder,maxIterations,warmFile,adjustGait,count,hardEqualities,initialForceZero,referenceWeight,objectiveMode,terminalSpringTolerance,legCount,outputFolder)
% Optimize two torque splines with fixed-contact forward dynamics.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(sourceFolder), sourceFolder=fullfile(root,'_logs','stage1_point_mass','20261122_170947_000'); end
if nargin<2 || isempty(maxIterations), maxIterations=200; end
validateattributes(maxIterations,{'numeric'},{'scalar','integer','nonnegative','finite'});
if nargin<3, warmFile=''; end
if nargin<4, adjustGait=true; end
if nargin<5, count=21; end
if nargin<6, hardEqualities=false; end
if nargin<7, initialForceZero=true; end
if nargin<8, referenceWeight=0; end
if nargin<9, objectiveMode='stage1_tradeoff'; end
if nargin<10, terminalSpringTolerance=1e-6; end
if nargin<11, legCount=[]; end
if nargin<12, outputFolder=''; end
validateattributes(terminalSpringTolerance,{'numeric'},{'real','finite','scalar','nonnegative'});
objectiveMode=validatestring(objectiveMode,{'stage1_tradeoff','saved','match_stage1_speed'});
validateattributes(referenceWeight,{'numeric'},{'real','finite','scalar','nonnegative'});
validateattributes(count,{'numeric'},{'scalar','integer','>=',4});
restart=[]; refinement=[];
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'),fullfile(root,'stage1_point_mass'));
saved=load(fullfile(sourceFolder,'result.mat'),'result'); seed=saved.result;
cfg=seed.settings; p=robot_parameters('multi_body');
p.springEnabled=~isfield(cfg,'springEnabled') || cfg.springEnabled;
if ~isfield(cfg,'useParallel'), cfg.useParallel=true; end
if ~isfield(cfg,'parallelWorkers'), cfg.parallelWorkers=20; end
if maxIterations>0
 cfg=prepare_optional_optimization_pool(cfg,'Stage 4 parallel finite differences');
end
% Keep the selected Stage 1 run's physical search box for recovery and
% performance, including its minimum-period constraint.
sourceGaitBounds=[cfg.lower(1:5);cfg.upper(1:5)];
directFlight=isfield(cfg,'adaptiveSwing') && cfg.adaptiveSwing && ...
 isfield(cfg,'adaptiveFlightTime') && cfg.adaptiveFlightTime;
legacySwing=isfield(cfg,'adaptiveSwing') && cfg.adaptiveSwing && ~directFlight;
minimumFlightTime=seed.final.body.Tf;
if directFlight
 cfg.lower(5)=max(cfg.lower(5),minimumFlightTime);
 assert(cfg.lower(5)<cfg.upper(5),'Stage 1 flight time leaves no Stage 4 search interval.');
end
sourceGaitBounds=[cfg.lower(1:5);cfg.upper(1:5)];
if isempty(legCount)
 legCount=1;
 if isfield(cfg,'legCount'), legCount=cfg.legCount; end
end
validateattributes(legCount,{'numeric'},{'scalar','integer','>=',1,'<=',2});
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
assert(isfield(p,'splitSpring') || (isfield(p,'springMassMergedIntoL2') && p.springMassMergedIntoL2),...
 'Stage 4 continuation requires a merged-spring warm start.');
assert(norm([geometry(13:14);geometry(15)-p.L3],inf)<1e-7,'Initial contact and spring length must agree.');
Jcom=[p.linkMass'*J([1:2:12,17:2:2*numel(p.linkMass)+4],:);p.linkMass'*J([2:2:12,18:2:2*numel(p.linkMass)+4],:)]/p.m;
initialMap=[J(13:14,:);0 0 1 0 0 0;Jcom;J(15,:)];
com0=reshape(geometry([1:12,17:2*numel(p.linkMass)+4]),2,[])*p.linkMass/p.m;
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
if directFlight
 gait0(5)=b.Tf;
elseif legacySwing
 gait0(5)=b.Ts+2*b.Tf;
end
gaitNames={'vx0 [m/s]','theta_L [rad]','r0 [m]','T_st [s]','Duty'};
if directFlight, gaitNames{5}='T_fl [s]'; end
if legacySwing, gaitNames{5}='T_sw [s]'; end
fprintf('Stage 4 | gait bounds inherited from Stage 1: %s\n',sourceFolder);
for j=1:5
 fprintf('  %s: %.9g .. %.9g\n',gaitNames{j},sourceGaitBounds(1,j),sourceGaitBounds(2,j));
end
if adjustGait
 x0=[x0,(gait0-gaitLower)./gaitWidth];
 lower=[lower,zeros(1,5)]; upper=[upper,ones(1,5)];
end
springStart=isfield(p,'springEnabled') && p.springEnabled && initialForceZero;
springScale=[(p.preload/p.springStopCoefficient)^(1/p.stopExponent),0.03]; % m, m/s
hasSpringSeed=~isempty(restart) && isfield(prior.final,'springStartScale');
if hasSpringSeed
 lastSpring=numel(restart)-5*double(adjustGait);
 firstSpring=lastSpring-numel(prior.final.springStartScale)+1;
 savedSpring=[0 0]; % Older displacement-only results used zero initial speed.
 savedSpring(1:numel(prior.final.springStartScale))=...
  restart(firstSpring:lastSpring).*prior.final.springStartScale(:)';
 restart(firstSpring:lastSpring)=[];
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
if springStart
 idx=2*count+1;
 if hasSpringSeed
  startSeed=savedSpring./springScale;
 else
  seedGait=gait0;
  if adjustGait, seedGait=gaitLower+x0(idx+1:end).*gaitWidth; end
  seedVz=x0(idx);
  % Use equilibrium only for the initial guess. Both spring states are free.
  offsets=linspace(-1,1,81);
  residuals=arrayfun(@springResidual,offsets);
  brackets=find(residuals(1:end-1).*residuals(2:end)<=0);
  if isempty(brackets)
   [~,nearest]=min(abs(residuals));
   zSpring=offsets(nearest);
  else
   [~,nearest]=min(abs(offsets(brackets)+offsets(brackets+1)));
   kRoot=brackets(nearest);
   zSpring=fzero(@springResidual,offsets(kRoot:kRoot+1));
  end
  [~,seedTorque]=springResidual(zSpring);
  x0([1 count+1])=max(-1,min(1,seedTorque'/p.tauMax));
  startSeed=[zSpring 0];
 end
 x0=[x0(1:idx),startSeed,x0(idx+1:end)];
 lower=[lower(1:idx),-1,-1,lower(idx+1:end)];
 upper=[upper(1:idx),1,1,upper(idx+1:end)];
end
x0=max(lower,min(upper,x0));
T=b.T; Ts=b.Ts; Tf=b.Tf;
forceScale=p.m*p.g; tolerance=1e-5;
referenceBody=seed.final.body;
hipReference=griddedInterpolant(referenceBody.t/referenceBody.Ts,seed.final.tau(:,1),'linear','nearest');
hipWeight=100*double(p.springEnabled);
hipBasis=spline_basis(linspace(0,1,81)',knots,3);
hipTarget=hipReference(linspace(0,1,81)')/p.tauMax;
recoverySpeedReference=referenceBody.speed;
assert(isfinite(recoverySpeedReference) && recoverySpeedReference>0,...
 'Recovery requires a positive Stage 1 reference speed.');
recoveryViolationWeight=100;
recoverySpeedWeight=1;
referencePhase=referenceBody.t/referenceBody.Ts;
referenceForce=griddedInterpolant(referencePhase,[referenceBody.Fx,referenceBody.Fz]/...
 (seed.parameters.m*seed.parameters.g),'pchip','nearest');
referenceSpring=griddedInterpolant(referencePhase,seed.final.s,'pchip','nearest');
referenceHip=[referenceBody.x(1),referenceBody.z(1)];
referenceVelocity=[referenceBody.vx(1),referenceBody.vz(1)];
folder=fullfile(root,'_logs','stage4_torque',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
if ~isempty(outputFolder), folder=char(outputFolder); end
mkdir(folder);
checkpointFolder=fullfile(folder,'checkpoints'); mkdir(checkpointFolder);
phase='recovery';
progressLength=0;
save(fullfile(folder,'settings.mat'),'cfg','p','sourceFolder','warmFile','count','knots','q0','v0','T','Ts','Tf','x0','adjustGait','gait0','hardEqualities','initialForceZero','referenceWeight','objectiveMode','maxIterations');
save(fullfile(folder,'settings.mat'),'tolerance','recoveryViolationWeight','recoverySpeedWeight','recoverySpeedReference','-append');
last=[]; cached=[]; useDenseRecovery=false;
initial=evaluate(x0);
save(fullfile(folder,'initial.mat'),'initial');
bestX=x0; bestResidual=initial.maxViolation;
denseInitial=calculate(x0,601,true);
initialFeasible=denseInitial.completed && denseInitial.maxViolation<=tolerance;
leastSquaresRecovery=[];
recoveryStartFeasible=initialFeasible;
if maxIterations>0 && ~initialFeasible
 phase='least_squares_recovery'; lsClock=tic;
 lsOptions=optimoptions('lsqnonlin','Display','off','MaxIterations',min(50,maxIterations),...
  'UseParallel',cfg.useParallel,...
  'MaxFunctionEvaluations',max(1000,100*min(50,maxIterations)),'FiniteDifferenceStepSize',1e-5,...
  'FunctionTolerance',1e-12,'StepTolerance',1e-10,'OutputFcn',@recordCheckpoint);
 [repaired,resnorm,residual,lsFlag,lsOutput]=lsqnonlin(@restorationResidual,x0,lower,upper,lsOptions);
 check=evaluate(repaired);
 if check.completed && check.maxViolation<bestResidual
  bestX=repaired; bestResidual=check.maxViolation;
 end
 bestDense=calculate(bestX,601,true);
 recoveryStartFeasible=bestDense.completed && bestDense.maxViolation<=tolerance;
 leastSquaresRecovery=struct('x',repaired,'resnorm',resnorm,'residual',residual,...
  'exitflag',lsFlag,'output',lsOutput,'elapsed',toc(lsClock),...
  'final',check,'selectedX',bestX,'selectedDense',bestDense);
 save(fullfile(folder,'least_squares_recovery.mat'),'leastSquaresRecovery');
end
phase='recovery';
z0=[bestX,bestResidual];
options=optimoptions('fmincon','Algorithm','sqp','Display','off','MaxIterations',max(1,maxIterations),...
 'UseParallel',cfg.useParallel,'ConstraintTolerance',tolerance,...
 'StepTolerance',1e-10,'OptimalityTolerance',1e-8,...
 'FiniteDifferenceStepSize',2e-5,'MaxFunctionEvaluations',max(4000,100*maxIterations),...
 'OutputFcn',@recordCheckpoint);
clock=tic;
if maxIterations>0 && ~recoveryStartFeasible
 [z,~,recoveryFlag,recovery]=fmincon(@recoveryCost,z0,[],[],[],[],...
  [lower,0],[upper,Inf],@relaxed,options);
 x=z(1:end-1);
else
 x=bestX; recovery=[]; recoveryFlag=[];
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
% A coarse-grid success can still violate constraints on the final grid.
% Continue recovery on the verification grid from the best dense candidate.
denseRecovery=[]; useDenseRecovery=false;
if maxIterations>0 && (~dense.completed || dense.maxViolation>tolerance)
 phase='dense recovery';
 useDenseRecovery=true; last=[]; cached=[];
 bestX=x; bestResidual=dense.maxViolation;
 denseClock=tic;
 [z,~,denseFlag,denseOutput]=fmincon(@recoveryCost,[x,bestResidual],[],[],[],[],...
  [lower,0],[upper,Inf],@relaxed,options);
 candidate=z(1:end-1); checked=calculate(candidate,601,true);
 if checked.completed && checked.maxViolation<dense.maxViolation
  x=candidate; dense=checked;
 end
 checked=calculate(bestX,601,true);
 if checked.completed && checked.maxViolation<dense.maxViolation
  x=bestX; dense=checked;
 end
 denseRecovery=struct('exitflag',denseFlag,'output',denseOutput,'elapsed',toc(denseClock),'final',dense,'x',x);
 save(fullfile(folder,'dense_recovery.mat'),'denseRecovery');
 recovered=dense;
 useDenseRecovery=false; last=[]; cached=[];
end
if maxIterations>0 && dense.completed && dense.maxViolation<=tolerance
 recoveredDense=dense; recoveredX=x;
 save(fullfile(folder,'feasible_recovery.mat'),'recoveredDense','recoveredX');
 phase='performance'; clock=tic;
 performanceLower=lower; performanceUpper=upper;
 if referenceWeight>0 || strcmp(objectiveMode,'stage1_tradeoff')
  radius=.025;
  if hipWeight>0
   radius=.025*ones(size(x));
   radius(1:count)=.15;
  end
  performanceLower=max(lower,x-radius);
  performanceUpper=min(upper,x+radius);
 end
 [candidate,~,~,performance]=fmincon(@cost,x,[],[],[],[],...
  performanceLower,performanceUpper,@constraints,options);
 for fraction=2.^-(0:9)
  trialX=x+fraction*(candidate-x);
  checked=calculate(trialX,601,true);
  if checked.completed && checked.maxViolation<=tolerance && checked.objective<dense.objective && ...
    (referenceWeight==0 || checked.referenceCost<dense.referenceCost)
   x=trialX; dense=checked;
   break;
  end
 end
 performanceSeconds=toc(clock);
end
result=struct('initial',initial,'recovered',recovered,'final',dense,'x',x,'parameters',p,...
 'settings',cfg,'sourceFolder',sourceFolder,'warmFile',warmFile,'recovery',recovery,...
 'recoveryFlag',recoveryFlag,'recoverySeconds',recoverySeconds,'performance',performance,...
 'performanceSeconds',performanceSeconds,'controlCount',count,'adjustGait',adjustGait,'initialForceZero',initialForceZero,'referenceWeight',referenceWeight,'objectiveMode',objectiveMode,'denseInitial',denseInitial,'valid',dense.completed && dense.maxViolation<=tolerance);
result.leastSquaresRecovery=leastSquaresRecovery;
result.denseRecovery=denseRecovery;
save(fullfile(folder,'result.mat'),'result');
checkpoint=struct('x',result.x,'valid',result.valid,'phase','final');
save(fullfile(checkpointFolder,'final.mat'),'checkpoint');
writeOutputs();
if progressLength>0, fprintf('\n'); progressLength=0; end
fprintf('Stage 4 | finished | valid %d | max violation %.3g | speed %.6g m/s | CoT %.6g\n',...
 result.valid,dense.maxViolation,dense.speed,dense.cot);
if ~isempty(recoveryFlag)
 fprintf('Stage 4 | recovery exit flag %d | iterations %d | evaluations %d\n',...
  recoveryFlag,recovery.iterations,recovery.funcCount);
 if recoveryFlag==-2
  fprintf('Stage 4 | recovery stopped at an infeasible point; see recovery.mat for the solver message.\n');
 end
end
render_stage4_torque_outputs(folder);
 function stop=recordCheckpoint(y,values,state)
  stop=false;
  current=reshape(y(1:numel(x0)),1,[]);
  trial=evaluate(current);
  limit=max(1,maxIterations); phaseLabel=phase;
  if strcmp(phase,'least_squares_recovery')
   limit=min(50,limit); phaseLabel='lsq recovery';
  end
  iteration=0;
  if isfield(values,'iteration'), iteration=values.iteration; end
  fraction=min(1,iteration/limit); filled=floor(20*fraction);
  line=sprintf('Stage 4 | %s [%s%s] %3.0f%% | iter %d/%d | max violation %.3g | speed %.6g m/s | CoT %.6g',...
   phaseLabel,repmat('=',1,filled),repmat(' ',1,20-filled),100*fraction,...
   iteration,limit,trial.maxViolation,trial.speed,trial.cot);
  if strcmp(phase,'performance')
   line=sprintf('%s | cost %.6g',line,trial.objective);
  end
  names={'joint angle','motor torque','joint speed','spring upper',...
   'terminal spring','vertical force','friction','contact position',...
   'integration duration','minimum period','initial closure'};
  if isfield(p,'fixedSwing'), names{end+1}='fixed swing clearance'; end
  names{end+1}='minimum flight time';

  [violation,worst]=max(trial.c);
  equality=max(abs(trial.ceq));
  if trial.completed && trial.maxViolation<=tolerance
   line=[line ' | feasible'];
  elseif equality>max(0,violation)
   line=[line ' | worst: terminal equality'];
  elseif worst<=numel(names)
   line=[line ' | worst: ' names{worst}];
  end
  if progressLength>0, fprintf('%s',repmat(char(8),1,progressLength)); end
  padding=max(0,progressLength-numel(line));
  fprintf('%s%s',line,repmat(' ',1,padding));
  progressLength=numel(line)+padding;
  if strcmp(state,'done')
   fprintf('\n'); progressLength=0;
  end
  if ismember(phase,{'recovery','least_squares_recovery','dense recovery'}) && trial.completed && trial.maxViolation<bestResidual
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
  if hipWeight>0
   residual=[residual;0.25*(hipBasis*reshape(y(1:count),[],1)-hipTarget)];
  end
 end
 function value=recoveryCost(y)
  % Scale slack by the acceptance tolerance and reward normalized speed.
  % Feasibility is still decided from the original constraint residuals.
  r=evaluate(y(1:end-1));
  speedReward=0;
  if r.completed && isfinite(r.speed)
   speedReward=recoverySpeedWeight*r.speed/recoverySpeedReference;
  end
  value=recoveryViolationWeight*y(end)/tolerance-speedReward;
  if hipWeight>0
   value=value+0.1/tolerance*mean((hipBasis*reshape(y(1:count),[],1)-hipTarget).^2);
  end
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
  if useDenseRecovery
   r=calculate(y,601,true); cached=r; last=y; return;
  end
  samples=81;
  if strcmp(objectiveMode,'match_stage1_speed') && hardEqualities, samples=161; end
  r=calculate(y,samples,false); cached=r; last=y;
 end
 function r=calculate(y,n,denseCheck)
  coefficients=p.tauMax*reshape(y(1:2*count),count,2);
  polynomials=polynomialBasis*coefficients;
  vz0=y(2*count+1);
  gait=gait0;
  if adjustGait, gait=gaitLower+y(end-4:end).*gaitWidth; end
  startPair=[0 0];
  if springStart, startPair=reshape(y(2*count+(2:3)),1,2).*springScale; end
  vx0=gait(1); stanceTime=gait(4);
  if directFlight
   flightTime=gait(5); period=stanceTime+flightTime;
  elseif legacySwing
   flightTime=(gait(5)-stanceTime)/2; period=stanceTime+flightTime;
  else
   period=stanceTime/gait(5); flightTime=period-stanceTime;
  end
  if adjustGait || springStart
   [pose,map,center,closure]=startGeometry(gait,startPair(1));
  else
   pose=q0; map=initialMap; center=com0; closure=0;
  end
  vel0=map\[0;0;0;vx0;vz0;startPair(2)];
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
   com(k,:)=(reshape(g([1:12,17:2*numel(p.linkMass)+4]),2,[])*p.linkMass/p.m)';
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
  flightLowerResidual=(minimumFlightTime-flightTime)/minimumFlightTime;
  c=[c;flightLowerResidual]; nodes=[nodes;flightLowerResidual];
  if springStart
   startAcc=springAcceleration(state0(1:12),tau(1,:));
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
  hipError=trapz(phaseTime,((tau(:,1)-hipReference(phaseTime))/p.tauMax).^2);
  r=struct('completed',t(end)==stanceTime,'time',t,'state',state,'force',force,'tau',tau,...
   'spring',spring,'com',com,'toe',toe,'impulse',impulse,'verticalMoment',verticalMoment,...
   'stanceTime',stanceTime,'flightTime',flightTime,'period',period,'vx0',vx0,'vz0',vz0,'gait',gait,...
   'heightResidual',heightResidual,'speed',speed,'cot',cot,'c',c,'ceq',e,...
   'nodeConstraints',nodes,'gaitCost',gaitCost,'referenceCost',referenceCost,'forceCost',forceCost,...
   'hipRmsError',sqrt(hipError)*p.tauMax,'hipWeight',hipWeight,...
   'objective',gaitCost+referenceWeight*referenceCost+hipWeight*hipError,'maxViolation',max([0;c;abs(e)]));
  if springStart
   r.springStartScale=springScale;
   r.initialSpringAcceleration=startAcc;
  end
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
 function [res,tor]=springResidual(zs)
  dsPair=[zs*springScale(1) 0];
  [qs,vsMap]=startGeometry(seedGait,dsPair(1));
  ys=[qs;vsMap\[0;0;0;seedGait(1);seedVz;dsPair(2)]];
  % At fixed state the contact force is affine in the two motor torques.
  [~,f0]=torque_dynamics_stage4(ys,[0;0],p);
  [~,fh]=torque_dynamics_stage4(ys,[1;0],p);
  [~,fk]=torque_dynamics_stage4(ys,[0;1],p);
  response=[fh(1:2)-f0(1:2);fk(1:2)-f0(1:2)]';
  tor=-pinv(response)*f0(1:2)';
  res=springAcceleration(ys,tor);
 end
 function acc=springAcceleration(ys,tor)
  [rate,~,~,terms]=torque_dynamics_stage4(ys,tor,p);
  acc=terms.springJacobian*rate(7:12)+terms.springBias;
 end
 function [pose,map,center,closure]=startGeometry(gait,displacement)
  hip=[-gait(3)*sin(gait(2));gait(3)*cos(gait(2))];
  pose=[hip;0;q0(4:6)];
  for iteration=1:18
   [g,jacobian]=kinematics_stage4(pose,p);
   err=[g(13:14);g(15)-p.L3-displacement];
   if norm(err,inf)<1e-11, break; end
   delta=jacobian(13:15,4:6)\err;
   pose(4:6)=pose(4:6)-delta/max(1,norm(delta)/.25);
  end
  [g,jacobian]=kinematics_stage4(pose,p);
  closure=norm([g(13:14);g(15)-p.L3-displacement],inf)/p.lengthScale;
  jacCOM=[p.linkMass'*jacobian([1:2:12,17:2:2*numel(p.linkMass)+4],:);p.linkMass'*jacobian([2:2:12,18:2:2*numel(p.linkMass)+4],:)]/p.m;
  map=[jacobian(13:14,:);0 0 1 0 0 0;jacCOM;jacobian(15,:)];
  center=reshape(g([1:12,17:2*numel(p.linkMass)+4]),2,[])*p.linkMass/p.m;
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
  fprintf(fid,'Recovery objective: %.12g * rho / %.12g - %.12g * speed / %.12g\n',...
   recoveryViolationWeight,tolerance,recoverySpeedWeight,recoverySpeedReference);
  fprintf(fid,'Minimum flight time from selected Stage 1 solution [s]: %.12g\n',minimumFlightTime);
  if ~isempty(leastSquaresRecovery)
   fprintf(fid,'Least-squares recovery exit flag: %d\nLeast-squares recovery elapsed [s]: %.9g\nLeast-squares selected dense violation: %.9g\n',...
    leastSquaresRecovery.exitflag,leastSquaresRecovery.elapsed,leastSquaresRecovery.selectedDense.maxViolation);
  end
  fprintf(fid,'Leg count: %d\nSystem mass [kg]: %.9g\n',legCount,p.m);
  fprintf(fid,'Gait search bounds inherited from Stage 1:\n');
  for j=1:5
   fprintf(fid,'%s: %.12g .. %.12g\n',gaitNames{j},sourceGaitBounds(1,j),sourceGaitBounds(2,j));
  end
  if isfield(p,'fixedSwing')
   fprintf(fid,'Fixed swing angles [deg]: %s\nFixed swing length [m]: %.9g\nMinimum swing toe clearance [m]: %.9g\n',...
    mat2str(rad2deg(p.fixedSwing.angles),7),p.fixedSwing.length,min(r.state(:,2))-p.fixedSwing.length);
  end
  fprintf(fid,'Initial violation: %.9g\nFinal violation: %.9g\nIntegrated time [s]: %.9g of %.9g\n',...
   result.initial.maxViolation,r.maxViolation,r.time(end),r.stanceTime);
  fprintf(fid,'Impulse [N s]: %s\nHeight periodic residual [m]: %.9g\n',...
   mat2str(r.impulse,9),r.heightResidual);
  write_gait_summary(fid,r.speed,r.cot,r.maxViolation,r.stanceTime,r.flightTime,...
   r.vx0,r.gait(2),r.gait(3));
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
  if springStart
   fprintf(fid,'Initial spring speed bounds [m/s]: +/-%.9g, acceleration from forward dynamics (unconstrained)\n',springScale(2));
   fprintf(fid,'Initial spring displacement [m], velocity [m/s], acceleration [m/s^2]: %.12g %.12g %.12g\n',r.spring(1,:),r.initialSpringAcceleration);
  end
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
