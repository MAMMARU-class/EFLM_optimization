function [result,folder]=run_stage4_swing_optimization(stanceFolder,maxIterations,jointRun,swingSeed,simplifiedCount,matchFootAcceleration,search)
% Optimize alternating swing, optionally coupling stance and flight dynamics.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(stanceFolder)
 stanceFolder=fullfile(root,'_logs','stage4_torque','20261215_144217_039');
end
if nargin<2, maxIterations=100; end
if nargin<3, jointRun=false; end
if nargin<4, swingSeed=[]; end
if nargin<5, simplifiedCount=[]; end
if nargin<6, matchFootAcceleration=true; end
if nargin<7, search=[]; end
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'),...
 fullfile(root,'stage3_swing_motion'),fullfile(root,'stage4_1_multi_body_stance'));
saved=load(fullfile(stanceFolder,'result.mat'),'result');
stance=saved.result.final; fixed=saved.result.parameters;
assert(saved.result.valid && isfield(fixed,'fixedSwing'),'Use a verified fixed-swing stance result.');
if jointRun && ~(isstruct(search) && isfield(search,'stage7') && search.stage7)
 assert(strcmp(saved.result.objectiveMode,'match_stage1_speed') && saved.result.referenceWeight==0,...
  'Joint optimization requires the speed-matching stance objective.');
end
allowLegacySource=isstruct(search) && isfield(search,'allowLegacySource') && search.allowLegacySource;
directFromStance=isstruct(search) && isfield(search,'directFromStance') && search.directFromStance;
matchTorqueRate=~(isstruct(search) && isfield(search,'matchTorqueRate') && ~search.matchTorqueRate);
matchEndpointTorque=jointRun || ~(isstruct(search) && isfield(search,'matchEndpointTorque') && ~search.matchEndpointTorque);
matchFootVelocity=~(isstruct(search) && isfield(search,'matchFootVelocity') && ~search.matchFootVelocity);
feasibilityFirst=isstruct(search) && isfield(search,'feasibilityFirst') && search.feasibilityFirst;
recoveryRounds=10;
if isstruct(search) && isfield(search,'recoveryRounds')
 recoveryRounds=search.recoveryRounds;
end
validateattributes(recoveryRounds,{'numeric'},{'scalar','integer','positive','finite'});
stage7=jointRun && isstruct(search) && isfield(search,'stage7') && search.stage7;
rigidStage7=stage7 && isfield(fixed,'springEnabled') && ~fixed.springEnabled;
if stage7
 stage1Source=load(fullfile(saved.result.sourceFolder,'result.mat'),'result');
 targetStage7Speed=stage1Source.result.final.body.speed;
 assert(isfinite(targetStage7Speed) && targetStage7Speed>0,'Invalid Stage 1 reference speed.');
end
if isempty(simplifiedCount)
 assert(isfield(fixed,'splitSpring') || (isfield(fixed,'springMassMergedIntoL2') && fixed.springMassMergedIntoL2) || allowLegacySource,...
  'Regenerate Stage 4 with the merged spring mass model, or explicitly allow the saved legacy model.');
end
if isfield(fixed,'springMassMergedIntoL2') && fixed.springMassMergedIntoL2
 massModel='multi_body_merged_spring';
else
 massModel='multi_body';
end
leg=apply_hip_motor_mass(robot_parameters(massModel),2);
useSpringBoundary=isfield(stance,'springStartScale');
assert(useSpringBoundary || max(abs(stance.spring([1,end],1)))<1e-5,...
 'Swing spring release requires both stance boundary displacements below 0.01 mm.');
bodyMass=sum(leg.linkMass([1,6]));
bodyFirstMoment=leg.linkCOM([1,6],:)'*leg.linkMass([1,6]);
leg.linkMass([1,6])=0; leg.linkInertia([1,6])=0;
Ts=stance.stanceTime; Tf=stance.flightTime; step=Ts+Tf; T=Ts+2*Tf;
stanceSpring=spline(stance.time,stance.spring(:,1)');
stanceSpringRate=derivativePP(stanceSpring);
stanceSpringAcceleration=derivativePP(stanceSpringRate);
assert(Tf>0,'Positive flight duration required.');
endpoints=[numel(stance.time),1];
footBoundary=zeros(6,2);
hipBoundary=zeros(6,2);
stepDistance=stance.speed*step;
for i=1:2
 j=endpoints(i); y=stance.state(j,1:12)';
 [dy,~,~]=torque_dynamics_stage4(y,stance.tau(j,:),fixed);
 if useSpringBoundary
  [~,~,position,terms]=torque_dynamics_stage4(y,stance.tau(j,:),fixed);
  relative=position-y(1:2)';
  velocity=(terms.toeJacobian*y(7:12)-y(7:8))';
  acceleration=(terms.toeJacobian*dy(7:12)+terms.toeBias-dy(7:8))';
 else
  [relative,velocity,acceleration]=unloadedSwingBoundary(y,dy);
 end
 xy=relative;
 radius=norm(xy); radialRate=dot(xy,velocity)/radius;
 angleRate=(-xy(2)*velocity(1)+xy(1)*velocity(2))/radius^2;
 rows=(i-1)*3+(1:3);
 hipBoundary(rows,:)=[y(1:2)'+[(i-1)*stepDistance,0];y(7:8)';dy(7:8)'];
 footBoundary(rows,:)=[radius,atan2(xy(1),-xy(2));radialRate,angleRate;...
  (dot(velocity,velocity)+dot(xy,acceleration)-radialRate^2)/radius,...
  (-xy(2)*acceleration(1)+xy(1)*acceleration(2))/radius^2-2*radialRate*angleRate/radius];
end
flightMap=[1,0,0,0,0,0;0,1,0,0,0,0;0,0,2,0,0,0;...
 ones(1,6);0:5;[0,0,2,6,12,20]];
flightCoefficients=flightMap\(hipBoundary.*[1;Tf;Tf^2;1;Tf;Tf^2]);
% Reuse the Stage 3 point-foot optimization with the Stage 4 boundary data.
seedBody=struct('Tf',T,'t',stance.time,'x',stance.state(:,1),'z',stance.state(:,2),...
 'vx',stance.state(:,7),'vz',stance.state(:,8),'Fx',stance.force(:,1),'Fz',stance.force(:,2));
seed=struct('body',seedBody,'s',zeros(size(stance.spring(:,1))));
cfg=struct('controlCount',12,'nodes',81,'narrowNodes',141,'finalNodes',201,...
 'maxIterations',min(maxIterations,30),'maxEvaluations',2500,'constraintTolerance',1e-6,...
 'seed',1,'broadStarts',1,'localStarts',1,'useParallel',false,'localRadius',.1,...
 'minimumHeight',0,'footMass',sum(leg.linkMass),'weights',[0,0,1],...
 'boundary',footBoundary,'hipTrajectory',@hipSeed);
if ~isempty(simplifiedCount)
 cfg.controlCount=simplifiedCount;
 cfg.geometryOnly=true;
 cfg.progressPrefix='Stage 5';
 cfg.narrowNodes=601;
 cfg.finalNodes=1201;
 cfg.maxIterations=maxIterations;
 cfg.maxEvaluations=10000;
 cfg.matchAcceleration=false; % Stage 5 connects position and velocity only.
 if isstruct(search)
  cfg.geometryMultiStart=true;
  defaults=struct('broadStarts',3000,'localStarts',2000,'localRadius',.15,...
   'nodes',121,'narrowNodes',1201,'seed',20261127,'useParallel',true,'parallelWorkers',20,...
   'initialSwingFolder','','save_interval',100,'resumeCheckpoint','',...
   'feasibilityFirst',false,'matchAcceleration',false,'outputFolder','');
  for name=fieldnames(search)'
   assert(isfield(defaults,name{1}),'Unknown Stage 5 search option: %s',name{1});
   defaults.(name{1})=search.(name{1});
  end
  for name=fieldnames(defaults)'
   cfg.(name{1})=defaults.(name{1});
  end
  for name={'broadStarts','localStarts','nodes','narrowNodes','parallelWorkers'}
   validateattributes(cfg.(name{1}),{'numeric'},{'scalar','integer','positive','finite'});
  end
  validateattributes(cfg.save_interval,{'numeric'},{'scalar','integer','positive','finite'});
  if ~isempty(cfg.initialSwingFolder)
   prior=load(fullfile(cfg.initialSwingFolder,'result.mat'),'result');
   assert(prior.result.simplified.valid && prior.result.controlCount==simplifiedCount,...
    'The initial swing must be valid and have the requested control count.');
   cfg.initialControls=prior.result.simplified.controls;
  end
 end
 if isempty(cfg.resumeCheckpoint)
  folder=fullfile(root,'_logs','stage5_swing',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
  if isfield(cfg,'outputFolder') && ~isempty(cfg.outputFolder), folder=char(cfg.outputFolder); end
  mkdir(folder);
 else
  cfg.resumeCheckpoint=char(cfg.resumeCheckpoint);
  assert(isfile(cfg.resumeCheckpoint),'Stage 5 checkpoint does not exist.');
  folder=fileparts(cfg.resumeCheckpoint);
  if isfield(cfg,'outputFolder') && ~isempty(cfg.outputFolder)
   assert(strcmp(char(cfg.outputFolder),folder),'Stage 5 checkpoint must belong to its output folder.');
  end
 end
 cfg.checkpointFile=fullfile(folder,'search_checkpoint.mat');
 cfg=prepare_optional_optimization_pool(cfg,'Stage 5');
 simplified=optimize_swing_guess(seed,seed,fixed,cfg);
 result=struct('stage',5,'stanceFolder',stanceFolder,'controlCount',simplifiedCount,...
  'simplified',simplified,'searchSettings',rmfield(cfg,'hipTrajectory'));
 save(fullfile(folder,'result.mat'),'result');
 fid=fopen(fullfile(folder,'report.txt'),'w');
 fprintf(fid,'Stage 5 simplified swing\nValid: %d\nCoT scope: Stage 4 stance work only\n',simplified.valid);
 write_gait_summary(fid,stance.speed,stance.cot,simplified.maxViolation,Ts,Tf,...
  stance.vx0,stance.gait(2),stance.gait(3));
 fclose(fid);
 writetable(table(simplified.t,simplified.l,simplified.theta,simplified.foot(:,1),simplified.foot(:,2),...
  simplified.q(:,1),simplified.q(:,2),simplified.qd(:,1)*30/pi,simplified.qd(:,2)*30/pi,...
  'VariableNames',{'time','legLength','legAngle','footX','footZ','hipAngle','kneeAngle','hipRPM','kneeRPM'}),...
  fullfile(folder,'trajectory.csv'));
 fprintf('Simplified swing: %s, valid %d, max geometry residual %.9g, peak RPM %s\n',...
  folder,simplified.valid,simplified.maxViolation,mat2str(max(abs(simplified.qd),[],1)*30/pi,6));
 return
end
if directFromStance
 simplified=struct('source','Stage 4 boundary interpolation');
elseif isempty(swingSeed)
 simplified=optimize_swing_guess(seed,seed,fixed,cfg);
else
 simplified=swingSeed.simplified;
end
footCount=12; springCount=18;
if directFromStance, footCount=21; end
useStage5Basis=directFromStance || (~isempty(swingSeed) && isfield(swingSeed,'controlCount') && ...
 (~isfield(swingSeed,'footControls') || (isfield(swingSeed,'footSplineDegree') && swingSeed.footSplineDegree==3)));
if ~isempty(swingSeed)
 if isfield(swingSeed,'footControls')
  footCount=size(swingSeed.footControls,1);
 elseif isfield(swingSeed,'controlCount')
  footCount=swingSeed.controlCount;
 end
end
footBoundaryRows=1:6;
if ~matchFootAcceleration, footBoundaryRows=[1,2,4,5]; end
if ~matchFootVelocity, footBoundaryRows=[1,4]; end
[footBase,footFree]=boundarySpline(footCount,footBoundary,footBoundaryRows);
% Prescribe the spring near the joins and keep the interior unloaded.
springBase=zeros(springCount,1); springFree=zeros(springCount,0);
if useSpringBoundary
 springEdges=[stance.spring(end,:) 0;stance.spring(1,:) stance.initialSpringAcceleration];
 springBase=boundarySpline(springCount,reshape(springEdges',[],1),1:6);
end
if directFromStance
 u=linspace(0,1,201)'; initialMesh=phaseSpline(footCount,u);
 path=(1-u)*footBoundary(1,:)+u*footBoundary(4,:);
 geometry=exact_polar_geometry([fixed.jointUpper(2);fixed.jointLower(2)],[0;0],leg);
 low=geometry.R(1); high=geometry.R(2);
 path(:,1)=max(low+.001,min(high-.001,path(:,1)-.03*sin(pi*u).^2));
 fit=(initialMesh.B*footFree)\(path-initialMesh.B*footBase);
elseif useStage5Basis
 fit=footFree'*(simplified.controls-footBase);
else
 initialMesh=phaseSpline(footCount,simplified.t/T);
 fit=(initialMesh.B*footFree)\([simplified.l,simplified.theta]-initialMesh.B*footBase);
end
variableLower=-inf(numel(fit),1); variableUpper=inf(numel(fit),1);
if ~jointRun
 freeRows=find(any(footFree,2));
 freeCount=size(footFree,2);
 assert(all(footBase(~any(footFree,2),2)>=-pi/2 & ...
  footBase(~any(footFree,2),2)<=pi/2),...
  'Fixed swing angle controls exceed the [-90, 90] degree range.');
 variableLower(freeCount+(1:freeCount))=-pi/2-footBase(freeRows,2);
 variableUpper(freeCount+(1:freeCount))= pi/2-footBase(freeRows,2);
 fit(:,2)=max(variableLower(freeCount+(1:freeCount)),...
  min(variableUpper(freeCount+(1:freeCount)),fit(:,2)));
end
if useStage5Basis
 geometry=exact_polar_geometry([fixed.jointUpper(2);fixed.jointLower(2)],[0;0],leg);
 lengthLower=geometry.R(1); lengthUpper=geometry.R(2);
 freeRows=find(any(footFree,2));
 fixedRows=find(~any(footFree,2));
 assert(all(footBase(fixedRows,1)>=lengthLower-1e-9 & ...
  footBase(fixedRows,1)<=lengthUpper+1e-9),...
  'Stage 4 endpoint derivatives require leg length controls outside the reachable interval.');
 variableLower(1:size(footFree,2))=lengthLower-footBase(freeRows,1);
 variableUpper(1:size(footFree,2))=lengthUpper-footBase(freeRows,1);
 fit(:,1)=max(variableLower(1:size(footFree,2)),...
  min(variableUpper(1:size(footFree,2)),fit(:,1)));
end
initial=[fit(:);zeros(size(springFree,2),1)];
if ~isempty(swingSeed) && isfield(swingSeed,'variables')
 if isfield(swingSeed,'footControls') && (~jointRun || stage7)
  warmFoot=footFree'*(swingSeed.footControls-footBase);
  initial=warmFoot(:);
 else
  initial=swingSeed.variables(1:numel(initial));
 end
end
initial=max(variableLower,min(variableUpper,initial));
swingVariableCount=numel(initial);
if jointRun
 initial=[initial;zeros(18,1)];
 if ~isempty(swingSeed) && swingSeed.jointOptimization, initial=swingSeed.variables; end
end
auditNodes=201;
if feasibilityFirst, auditNodes=1001; end
auditGrid=makeGrid(auditNodes);
% Stage 6 uses the final validation grid throughout, including LSQ.
objectiveGrid=auditGrid;
if jointRun, objectiveGrid=makeGrid(31); end
cachedPoint=[]; cachedLimits=[]; cachedEqualities=[]; cachedMotion=[];
if jointRun && ~isempty(swingSeed) && swingSeed.jointOptimization
 previous=swingSeed.trajectory;
 extra=[];
 for phase=1:3
  indices=find(previous.phase==phase);
  [~,order]=sort(max(previous.bounds(indices,:),[],2),'descend');
  extra=[extra;indices(order(1:min(8,numel(order))))]; %#ok<AGROW>
 end
 referenceTime=previous.time(extra)*Ts/swingSeed.stanceTime;
 pairs=unique([objectiveGrid.phase,objectiveGrid.time;previous.phase(extra),referenceTime],'rows');
 objectiveGrid=prepare(pairs(:,2),pairs(:,1));
end
h=min(Ts,Tf)/1000;
edgeTime=[0;h;2*h;T-2*h;T-h;T];
edgeGrid=prepare(edgeTime,phaseAt(edgeTime));
switchTime=[Tf;step];
switchSamples=reshape((switchTime+[-2,-1,0,0,1,2]*h)',[],1);
switchGrid=prepare(switchSamples,repelem([1;2;2;3],3));
stanceEdgeGrid=prepare([Tf;Tf+h;Tf+2*h;step-2*h;step-h;step],2*ones(6,1));
tauTarget=stance.tau(endpoints,:);
tauRate=derivativePP(spline(stance.time,stance.tau'));
rateTarget=ppval(tauRate,stance.time(endpoints))';
options=optimoptions('fmincon','Algorithm','sqp','Display','iter',...
 'MaxIterations',maxIterations,'MaxFunctionEvaluations',10000,'ConstraintTolerance',1e-6);
stage6Phases=struct('round',{},'coarseNodes',{},'coarseViolationAfterRecovery',{},...
 'denseViolationAfterRecovery',{},'denseViolationAfterCost',{},...
 'selectedDenseViolation',{},'selectedCost',{},'selectedSource',{});
if maxIterations==0
 recovered=initial; x=initial; cost=objective(x);
 [c,e]=constraints(x);
 slack=max([0;c;abs(e)]);
 flag=0; solver=struct('message','Saved candidate evaluated without optimization.');
elseif feasibilityFirst && ~jointRun
 slack=0;
 candidate=initial;
 for refinement=1:recoveryRounds
  fprintf('Stage 6 round %d | feasibility recovery | %d nodes\n',...
   refinement,numel(objectiveGrid.time));
  if refinement==1 && ~(~isempty(swingSeed) && ...
    isfield(swingSeed,'feasibilityFirst') && swingSeed.feasibilityFirst && ...
    swingSeed.maxViolation<1e-3)
   recoveryOptions=optimoptions('lsqnonlin','Display','off',...
    'MaxIterations',min(maxIterations,60),'OutputFcn',...
    stage6_solver_progress(sprintf('round %d | 1/3 recovery LSQ',refinement),min(maxIterations,60)));
   candidate=lsqnonlin(@recovery,candidate,variableLower,variableUpper,recoveryOptions);
  end
  [c,e]=constraints(candidate);
  initialRho=max([0;c;abs(e)]);
  phaseOptions=optimoptions(options,'Display','off','OutputFcn',...
   stage6_solver_progress(sprintf('round %d | 1/3 recovery fmincon',refinement),maxIterations,'Stage 6',@physicalViolation));
  [augmented,~,flag,solver]=fmincon(@stage6RecoveryObjective,...
   [candidate;initialRho],[],[],[],[],[variableLower;0],...
   [variableUpper;inf],@feasibilityConstraints,phaseOptions);
  recovered=augmented(1:end-1);
  [c,e]=constraints(recovered);
  coarseViolation=max([0;c;abs(e)]);
  [recoveredTrajectory,~,recoveredDenseViolation]=audit(recovered);
  recoveredCost=objective(recovered);
  fprintf('Stage 6 round %d | physical violation %.9g\n',refinement,coarseViolation);
  x=recovered; cost=recoveredCost; selectedSource='recovery';
  costDenseViolation=NaN;
  if coarseViolation<=1e-5
   fprintf('Stage 6 round %d | cost minimization\n',refinement);
   phaseOptions=optimoptions(options,'Display','off','OutputFcn',...
    stage6_solver_progress(sprintf('round %d | 2/3 cost',refinement),maxIterations));
   [trial,trialCost,trialFlag,trialSolver]=fmincon(@objective,recovered,...
    [],[],[],[],variableLower,variableUpper,@constraints,phaseOptions);
   [trialTrajectory,~,costDenseViolation]=audit(trial);
   if (costDenseViolation<=1e-5 && ...
     (recoveredDenseViolation>1e-5 || trialCost<recoveredCost)) || ...
     (recoveredDenseViolation>1e-5 && costDenseViolation<recoveredDenseViolation)
    x=trial; cost=trialCost; flag=trialFlag; solver=trialSolver;
    selectedSource='cost'; selectedTrajectory=trialTrajectory;
   end
  end
  if strcmp(selectedSource,'recovery'), selectedTrajectory=recoveredTrajectory; end
  [~,~,selectedDenseViolation]=audit(x);
  stage6Phases(end+1)=struct('round',refinement,...
   'coarseNodes',numel(objectiveGrid.time),...
   'coarseViolationAfterRecovery',coarseViolation,...
   'denseViolationAfterRecovery',recoveredDenseViolation,...
   'denseViolationAfterCost',costDenseViolation,...
   'selectedDenseViolation',selectedDenseViolation,...
   'selectedCost',cost,'selectedSource',selectedSource); %#ok<AGROW>
  fprintf('Stage 6 | round %d | 3/3 dense validation | nodes %d | violation %.9g | feasible %d | cost %.6g | %s selected\n',...
   refinement,numel(selectedTrajectory.time),selectedDenseViolation,...
   selectedDenseViolation<=1e-5,cost,selectedSource);
  if selectedDenseViolation<=1e-5, break; end
  % No extra nodes to insert. Stop retrying when recovery stalls.
  if selectedDenseViolation>=initialRho-1e-9, break; end
  candidate=x;
 end
elseif stage7
 lower=[variableLower;-.4*ones(14,1);-.5*ones(4,1)];
 upper=[variableUpper; .4*ones(14,1); .5*ones(4,1)];
 if rigidStage7
  lower(swingVariableCount+(15:17))=0;
  upper(swingVariableCount+(15:17))=0;
 end
 initial=max(lower,min(upper,initial));
 fprintf('Stage 7 | LSQ feasibility recovery\n');
 recoveryOptions=optimoptions('lsqnonlin','Display','off','MaxIterations',min(100,maxIterations),...
  'MaxFunctionEvaluations',max(10000,100*maxIterations),'OutputFcn',stage6_solver_progress('LSQ recovery',min(100,maxIterations),'Stage 7'));
 recovered=lsqnonlin(@recovery,initial,lower,upper,recoveryOptions);
 [~,~,initialViolation]=audit(initial); [~,~,recoveredViolation]=audit(recovered);
 if initialViolation<recoveredViolation, recovered=initial; recoveredViolation=initialViolation; end
 options=optimoptions(options,'Display','off','MaxFunctionEvaluations',max(10000,100*maxIterations));
 flag=0; solver=struct('message','LSQ recovery');
 for recoveryRound=1:3
  if recoveredViolation<=1e-5, break; end
  if recoveryRound>1
   % Add the worst dense nodes to the next optimization grid.
   [denseCandidate,~,~]=audit(recovered);
   [peaks,indices]=max(denseCandidate.bounds,[],1);
   indices=indices(peaks>1e-5);
   denseResidual=max([abs(denseCandidate.stancePassive)/fixed.tauMax,...
    abs(denseCandidate.forceResidual)/(fixed.m*fixed.g)],[],2);
   [~,worstRows]=sort(denseResidual,'descend');
   worstRows=worstRows(denseResidual(worstRows)>1e-5);
   indices=unique([indices(:);worstRows(1:min(16,numel(worstRows)))]);
   [~,~,~,timeScale]=decode(recovered);
   pairs=unique([objectiveGrid.phase,objectiveGrid.time;...
    denseCandidate.phase(indices),denseCandidate.time(indices)/timeScale],'rows');
   objectiveGrid=prepare(pairs(:,2),pairs(:,1));
  end
  fprintf('Stage 7 | slack feasibility recovery\n');
  [c,e]=constraints(recovered);
  [z,~,flag,solver]=fmincon(@(z)z(end),[recovered;max([0;c;abs(e)])],[],[],[],[],...
   [lower;0],[upper;Inf],@feasibilityConstraints,optimoptions(options,'OutputFcn',stage6_solver_progress('recovery',maxIterations,'Stage 7')));
  [~,~,trialViolation]=audit(z(1:end-1));
  if trialViolation<recoveredViolation, recovered=z(1:end-1); recoveredViolation=trialViolation; end
 end
 x=recovered; cost=objective(x); slack=0;
 if recoveredViolation<=1e-5
  fprintf('Stage 7 | performance optimization\n');
  [trial,trialCost,trialFlag,trialSolver]=fmincon(@objective,x,[],[],[],[],lower,upper,@strictStage7Constraints,...
   optimoptions(options,'OutputFcn',stage6_solver_progress('performance',maxIterations,'Stage 7')));
  [~,~,trialViolation]=audit(trial);
  if trialViolation<=1e-5 && trialCost<cost, x=trial; cost=trialCost; flag=trialFlag; solver=trialSolver; end
 end
elseif jointRun
 % Restore dynamics and actuator limits before minimizing the gait cost.
 lower=[variableLower;-.4*ones(14,1);-.5*ones(4,1)];
 upper=[variableUpper; .4*ones(14,1); .5*ones(4,1)];
 recoveryOptions=optimoptions('lsqnonlin','Display','iter','MaxIterations',maxIterations);
 recovered=lsqnonlin(@recovery,initial,lower,upper,recoveryOptions);
 [c,e]=constraints(recovered);
 slack=max([0;c;abs(e)]);
 % Use inequalities for the sampled residuals, which outnumber the controls.
 % Dense validation still uses the original physical tolerances.
 slack=max(slack,1e-6);
 [x,cost,flag,solver]=fmincon(@objective,recovered,[],[],[],[],lower,upper,@restoredConstraints,options);
else
 recoveryOptions=optimoptions('lsqnonlin','Display','iter','MaxIterations',maxIterations);
 recovered=lsqnonlin(@recovery,initial,variableLower,variableUpper,recoveryOptions);
 [c,e]=constraints(recovered);
 slack=max([1e-6;c;abs(e)]);
 [x,cost,flag,solver]=fmincon(@objective,recovered,[],[],[],[],...
  variableLower,variableUpper,@restoredConstraints,options);
end
[trajectory,equalities,maximum]=audit(x);
[recoveredTrajectory,recoveredEqualities,recoveredMaximum]=audit(recovered);
if recoveredMaximum>1e-5 && maximum>recoveredMaximum || recoveredMaximum<=1e-5 && maximum>1e-5
 x=recovered; trajectory=recoveredTrajectory; equalities=recoveredEqualities;
 maximum=recoveredMaximum; cost=objective(x);
end
[footControls,springControls,~,timeScale,distance]=decode(x);
[endpointRateResidual,switchRateResidual]=torqueRateResidual(x);
work=trapz(trajectory.time,trajectory.mechanicalPower);
if ~matchEndpointTorque
 % Reconstruct the legacy 16 diagnostic entries only after feasibility checks.
 jump=trajectory.torque([1,end],:)-tauTarget;
 equalities=[jump(:)/fixed.tauMax;equalities];
end
result=struct('stanceFolder',stanceFolder,'simplified',simplified,'trajectory',trajectory,...
 'variables',x,'footControls',footControls,'springControls',springControls,...
 'cost',cost,'exitflag',flag,'solver',solver,'maxViolation',maximum,'recoveredVariables',recovered,...
 'swingConstraintsSatisfied',maximum<=1e-5,...
 'normalizedTorqueContinuityResidual',equalities(end-15:end),...
 'peakPrescribedHipForceResidual',max(vecnorm(trajectory.forceResidual,2,2)),...
 'stanceTime',Ts*timeScale,'flightTime',Tf*timeScale,'swingTime',T*timeScale,...
 'momentWeight',100,'momentNormalization',fixed.tauMax,...
 'maxConstraintSlackUsed',slack,'peakBodyMoment',max(abs(trajectory.moment)),...
 'speed',distance/(step*timeScale),'cot',work/(fixed.m*fixed.g*distance),'jointOptimization',jointRun,...
 'normalizedTorqueJump',equalities(end-15:end-12),...
 'normalizedTorqueRateJump',equalities(end-11:end-8));
result.controlCount=footCount;
result.matchEndpointTorque=matchEndpointTorque;
if ~jointRun
 % Preserve measured jumps even when excluded from the constraint vector.
 result.endpointTorqueJump=trajectory.torque([1,end],:)-tauTarget;
end
result.massModel=massModel;
result.directFromStance=directFromStance;
result.matchTorqueRate=matchTorqueRate;
result.actualNormalizedEndpointTorqueRateResidual=endpointRateResidual;
result.actualNormalizedSwitchTorqueRateResidual=switchRateResidual;
result.footSplineDegree=4-double(useStage5Basis);
result.matchFootAcceleration=matchFootAcceleration;
result.matchFootVelocity=matchFootVelocity;
result.feasibilityFirst=feasibilityFirst;
result.stage6Phases=stage6Phases;
result.auditNodesPerPhase=auditNodes;
result.initialFootControls=footBase+footFree*fit;
result.vx0=stance.vx0;
result.thetaL=stance.gait(2);
result.r0=stance.gait(3);
category='stage6_swing';
if jointRun, category='stage4_joint'; end
if stage7
 category='stage7_joint'; result.stage=7; result.targetStage1Speed=targetStage7Speed;
 result.momentWeight=1; result.speedWeight=100; result.cotWeight=1;
 result.normalizedMomentCost=trapz(trajectory.time,(1-.5*(trajectory.phase~=2)).*...
  (trajectory.moment/fixed.tauMax).^2)/(step*timeScale);
 % Recover the actual initial stance geometry and whole-body COM velocity.
 [~,~,correction,~,~]=decode(x);
 [offset,offsetV,offsetA]=hipCorrection(Tf,correction,distance);
 hip=stance.state(1,1:2)+[stepDistance,0]+offset;
 hv=(stance.state(1,7:8)+offsetV)/timeScale;
 relative=stance.toe(1,:)+[distance,0]-hip;
 s0=stance.spring(1,1);
 sd0=ppval(stanceSpringRate,0)/timeScale;
 [qs,vs]=solveLeg(relative,-hv,[0,0],s0,sd0,0,hip,hv,offsetA/timeScale^2);
 [~,Js]=kinematics_stage4(qs',leg);
 swingIndex=find(trajectory.phase==2,1);
 swingState=trajectory.state(swingIndex,:);
 [~,Jw]=kinematics_stage4(swingState(1:6)',leg);
 stanceCOMVelocity=leg.linkMass'*Js([1:2:12,17:2:2*numel(leg.linkMass)+4],:)*vs';
 swingCOMVelocity=leg.linkMass'*Jw([1:2:12,17:2:2*numel(leg.linkMass)+4],:)*swingState(7:12)';
 result.vx0=(bodyMass*hv(1)+stanceCOMVelocity+swingCOMVelocity)/(bodyMass+2*sum(leg.linkMass));
 result.thetaL=atan2(relative(1),-relative(2));
 result.r0=norm(relative);
end
folder=fullfile(root,'_logs',category,char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
if isstruct(search) && isfield(search,'outputFolder') && ~isempty(search.outputFolder)
 folder=char(search.outputFolder);
end
mkdir(folder);
save(fullfile(folder,'result.mat'),'result');
if ~jointRun
 fid=fopen(fullfile(folder,'report.txt'),'w');
 fprintf(fid,'Stage 6 multi-body swing\nValid: %d\nCoT scope: stance and swing work\nSwing CoT: %.15g\n',...
  result.swingConstraintsSatisfied,result.cot);
 write_gait_summary(fid,result.speed,stance.cot+result.cot,result.maxViolation,...
  result.stanceTime,result.flightTime,result.vx0,result.thetaL,result.r0);
 fprintf(fid,'Endpoint torque equality enforced: %d\n',matchEndpointTorque);
 fprintf(fid,'Swing minus stance [Nm] (hip, knee) at liftoff: %.9g %.9g, touchdown: %.9g %.9g\n',result.endpointTorqueJump.');
 fclose(fid);
end
writetable(table(trajectory.time,trajectory.phase,trajectory.foot(:,1),trajectory.foot(:,2),...
 trajectory.state(:,4),trajectory.state(:,5),trajectory.state(:,6),...
 trajectory.state(:,10),trajectory.state(:,11),trajectory.state(:,12),...
 trajectory.torque(:,1),trajectory.torque(:,2),trajectory.moment,...
 trajectory.stanceTorque(:,1),trajectory.stanceTorque(:,2),trajectory.reaction(:,1),trajectory.reaction(:,2),...
 trajectory.stancePassive,...
 trajectory.forceResidual(:,1),trajectory.forceResidual(:,2),...
 'VariableNames',{'time','phase','relativeFootX','relativeFootZ','hipAngle','kneeAngle','ankleAngle',...
 'hipRate','kneeRate','ankleRate','hipTorque','kneeTorque',...
 'bodyMoment','stanceHipTorque','stanceKneeTorque','reactionX','reactionZ',...
 'stancePassiveAnkleResidual','hipForceResidualX','hipForceResidualZ'}),fullfile(folder,'trajectory.csv'));
fprintf('Result: %s, speed %.6g, maximum sampled normalized violation %.6g\n',folder,result.speed,maximum);

 function residual=recovery(y)
  [c,e,r]=constraints(y);
  residual=[max(c,0);max(r.bounds(:),0)/sqrt(size(r.bounds,1));e];
  % The swing spring link is rigid, so there is no swing spring equation.
 end
 function [r,e,violation]=audit(y)
  if ~jointRun
   [c,e,r]=constraints(y);
   violation=max([0;c;abs(e)]);
   return
  end
  r=evaluate(y,auditGrid);
  [c,e]=constraints(y);
  violation=max([0;c;r.bounds(:);abs(e)]);
  if jointRun
   flight=r.phase~=2;
   violation=max([violation;reshape(abs(r.forceResidual(flight,:)),[],1)/(fixed.m*fixed.g);...
    abs(r.stancePassive)/fixed.tauMax]);
  end
 end
 function [c,e]=restoredConstraints(y)
  [c,e]=constraints(y);
  c=[c;e;-e]-slack;
  e=[];
 end
 function [c,e]=strictStage7Constraints(y)
  [c,equalities]=constraints(y);
  c=[c;equalities-1e-6;-equalities-1e-6]; e=[];
 end
 function [c,e]=feasibilityConstraints(z)
  [limits,equalities]=constraints(z(1:end-1));
  c=[limits;equalities;-equalities]-z(end);
  e=[];
 end
 function value=stage6RecoveryObjective(z)
  [limits,equalities,r]=constraints(z(1:end-1));
  % rho bounds every peak. Give each path constraint one secondary
  % contribution, split equally between its peak and all sampled times.
  pathEnergy=0.5*(max(limits,0).^2+mean(max(r.bounds,0).^2,1)');
  allRms=sqrt(mean([pathEnergy;equalities(:).^2]));
  value=z(end)+0.5*allRms;
 end
 function [coeff,spring,correction,scale,distance]=decode(y)
  correction=zeros(18,1); scale=1; distance=stepDistance;
  base=footBase;
  if jointRun
   correction=y(swingVariableCount+1:end);
   scale=exp(correction(18));
   distance=stepDistance+fixed.lengthScale*correction(14);
   [offset,dOffset,ddOffset]=hipCorrection([0;T],correction,distance);
   limits=footBoundary;
   for side=1:2
    rows=(side-1)*3+(1:3);
    b=footBoundary(rows,:);
    er=[sin(b(1,2)),-cos(b(1,2))]; et=[cos(b(1,2)),sin(b(1,2))];
    xy=b(1,1)*er-offset(side,:)+[2*(side-1)*(distance-stepDistance),0];
    velocity=b(2,1)*er+b(1,1)*b(2,2)*et-dOffset(side,:);
    acceleration=(b(3,1)-b(1,1)*b(2,2)^2)*er+...
     (2*b(2,1)*b(2,2)+b(1,1)*b(3,2))*et-ddOffset(side,:);
    radius=max(hypot(xy(1),xy(2)),1e-6);
    radialRate=dot(xy,velocity)/radius;
    angleRate=(-xy(2)*velocity(1)+xy(1)*velocity(2))/radius^2;
    limits(rows,:)=[radius,atan2(xy(1),-xy(2));radialRate,angleRate;...
     (dot(velocity,velocity)+dot(xy,acceleration)-radialRate^2)/radius,...
     (-xy(2)*acceleration(1)+xy(1)*acceleration(2))/radius^2-2*radialRate*angleRate/radius];
   end
   base=boundarySpline(footCount,limits,footBoundaryRows);
  end
  coeff=base+footFree*reshape(y(1:numel(fit)),[],2);
  spring=springBase+springFree*y(numel(fit)+1:swingVariableCount);
 end
 function [offset,velocity,acceleration]=hipCorrection(t,dofs,distance)
  frequency=(1:3)*2*pi/step;
  angle=(t-Tf)*frequency;
  coefficients=reshape(dofs(1:12),6,2)*.01;
  offset=[cos(angle),sin(angle)]*coefficients+...
   [(distance-stepDistance)*(t+Ts)/step,ones(size(t))*.1*dofs(13)];
  velocity=[-sin(angle).*frequency,cos(angle).*frequency]*coefficients+...
   repmat([(distance-stepDistance)/step,0],numel(t),1);
  acceleration=-[cos(angle).*frequency.^2,sin(angle).*frequency.^2]*coefficients;
 end

 function value=objective(y)
  r=evaluate(y,objectiveGrid);
  momentWeight=1-.5*(r.phase~=2); % Both flight windows represent the same step phase.
  if jointRun
   [~,~,~,scale,dist]=decode(y);
   speed=dist/(step*scale);
   target=saved.result.settings.targetSpeed;
   if stage7
    target=targetStage7Speed;
    cot=trapz(r.time,r.mechanicalPower)/(fixed.m*fixed.g*max(dist,eps));
    momentCost=trapz(r.time,momentWeight.*(r.moment/fixed.tauMax).^2)/(step*scale);
    value=100*((speed-target)/target)^2+cot+momentCost;
   else
    value=((speed-target)/target)^2+100*trapz(r.time,momentWeight.*(r.moment/fixed.tauMax).^2)/(step*scale);
   end
   return
  end
  density=(100*momentWeight.*r.moment.^2+sum(r.torque.^2,2))/fixed.tauMax^2;
  value=trapz(r.time,density)/step;
 end
 function violation=physicalViolation(z)
  [limits,eq]=constraints(z(1:end-1));
  violation=max([0;limits;abs(eq)]);
 end
 function [c,e,r]=constraints(y)
  if ~jointRun && isequal(y,cachedPoint)
   c=cachedLimits; e=cachedEqualities; r=cachedMotion;
   return
  end
  r=evaluate(y,objectiveGrid);
  c=max(r.bounds,[],1)';
  edge=evaluate(y,edgeGrid);
  join=evaluate(y,switchGrid);
  rate=[[-3,4,-1]*edge.torque(1:3,:);[1,-4,3]*edge.torque(4:6,:)]/(2*h);
  before=join.torque([3,9],:); after=join.torque([4,10],:);
  rateBefore=[1,-4,3]*join.torque(1:3,:); rateBefore(2,:)=[1,-4,3]*join.torque(7:9,:);
  rateAfter=[-3,4,-1]*join.torque(4:6,:); rateAfter(2,:)=[-3,4,-1]*join.torque(10:12,:);
  if ~matchTorqueRate
   rate=rateTarget;
   rateBefore=rateAfter;
  end
  e=[reshape(edge.torque([1,6],:)-tauTarget,[],1);...
   T*reshape(rate-rateTarget,[],1);reshape(before-after,[],1);...
   T*reshape((rateBefore-rateAfter)/(2*h),[],1)]/fixed.tauMax;
  if ~matchEndpointTorque
   e(1:4)=[]; % Keep internal phase joins and any requested rate matching.
  end
  if jointRun
   [~,~,~,scale]=decode(y);
   stanceEdge=evaluate(y,stanceEdgeGrid);
   stanceRate=[[1,-4,3]*stanceEdge.stanceTorque(4:6,:);...
    [-3,4,-1]*stanceEdge.stanceTorque(1:3,:)]/(2*h);
   e(end-15:end-12)=reshape(edge.torque([1,6],:)-stanceEdge.stanceTorque([6,1],:),[],1)/fixed.tauMax;
   if matchTorqueRate
    e(end-11:end-8)=T*reshape(rate-stanceRate,[],1)/fixed.tauMax;
   end
   flight=r.phase~=2;
   forceScale=fixed.m*fixed.g;
   e=[r.stancePassive(~flight)/fixed.tauMax;...
    reshape(r.forceResidual(flight,:)/forceScale,[],1);...
    reshape(stanceEdge.reaction([1,6],:)/forceScale,[],1);e(end-15:end)];
   c=[c;(.05-step*scale)/step];
  else
   cachedPoint=y; cachedLimits=c; cachedEqualities=e; cachedMotion=r;
  end
 end
 function [endpointResidual,switchResidual]=torqueRateResidual(y)
  edge=evaluate(y,edgeGrid); join=evaluate(y,switchGrid);
  rate=[[-3,4,-1]*edge.torque(1:3,:);[1,-4,3]*edge.torque(4:6,:)]/(2*h);
  before=[1,-4,3]*join.torque(1:3,:);
  before(2,:)=[1,-4,3]*join.torque(7:9,:);
  after=[-3,4,-1]*join.torque(4:6,:);
  after(2,:)=[-3,4,-1]*join.torque(10:12,:);
  endpointResidual=T*reshape(rate-rateTarget,[],1)/fixed.tauMax;
  switchResidual=T*reshape((before-after)/(2*h),[],1)/fixed.tauMax;
 end
 function r=evaluate(y,grid)
  [coeff,spring,correction,scale,distance]=decode(y);
  [offset,offsetV,offsetA]=hipCorrection(grid.time,correction,distance);
  hip=grid.hip+offset;
  hv=(grid.velocity+offsetV)/scale;
  ha=(grid.acceleration+offsetA)/scale^2;
  [q,v,a,foot,gap]=legMotion(grid.foot,grid.spring,coeff,spring,hip,hv,ha,scale);
  [force,torque]=inverse(q,v,a,true);
  moment=force(:,3)+grid.support(:,3);
  forceResidual=force(:,1:2)+grid.support(:,1:2);
  flight=grid.phase~=2;
  if any(flight)
   [otherQ,otherV,otherA]=legMotion(grid.otherFoot,grid.otherSpring,coeff,spring,...
    hip(flight,:),hv(flight,:),ha(flight,:),scale);
   other=inverse(otherQ,otherV,otherA,true);
   moment(flight)=moment(flight)+other(:,3);
   forceResidual(flight,:)=forceResidual(flight,:)+other(:,1:2);
  end
  [lo,hi,rpm]=motor_envelope(v(:,4:5),fixed);
  displacement=grid.spring.B*spring;
  bounds=[(q(:,4:5)-fixed.jointUpper),(fixed.jointLower-q(:,4:5)),...
   (torque-hi)/fixed.tauMax,(lo-torque)/fixed.tauMax,abs(rpm)/fixed.rpmLimit-1,...
   -(foot(:,2)+hip(:,2))/fixed.lengthScale,gap/fixed.lengthScale,...
   (displacement-fixed.smax)/fixed.smax,(-.001-displacement)/fixed.smax];
  stanceTorque=zeros(size(torque)); stancePassive=zeros(size(torque,1),1); reaction=zeros(size(torque));
  mechanicalPower=sum(abs(torque.*v(:,4:5)),2);
  if jointRun
   middle=~flight;
   bodyAcceleration=ha+[0,fixed.g];
   bodyForce=bodyMass*bodyAcceleration;
   bodyMoment=bodyAcceleration*[bodyFirstMoment(2);-bodyFirstMoment(1)];
   moment(flight)=moment(flight)-grid.support(flight,3)+bodyMoment(flight);
   forceResidual(flight,:)=forceResidual(flight,:)-grid.support(flight,1:2)+bodyForce(flight,:);
   if any(middle)
    u=(grid.time(middle)-Tf)/Ts;
    local=grid.time(middle)-Tf;
    nominalSpring=reshape(ppval(stanceSpring,local),[],1);
    sd=reshape(ppval(stanceSpringRate,local),[],1);
    sdd=reshape(ppval(stanceSpringAcceleration,local),[],1);
    amplitudes=.01*correction(15:17);
    shape=stage4_spring_mesh(9,u,3);
    s=nominalSpring+shape.B(:,4:6)*amplitudes;
    sd=(sd+shape.D(:,4:6)*amplitudes/Ts)/scale;
    sdd=(sdd+shape.A(:,4:6)*amplitudes/Ts^2)/scale^2;
    toe=stance.toe(1,:)+[distance,0];
    [qs,vs,as,gapStance]=solveLeg(toe-hip(middle,:),-hv(middle,:),-ha(middle,:),...
     s,sd,sdd,hip(middle,:),hv(middle,:),ha(middle,:));
    [support,ts,ps,toeMap,stanceSpringMap]=inverse(qs,vs,as,false);
    grf=force(middle,1:2)+support(:,1:2)+bodyForce(middle,:);
    contact=zeros(size(qs));
    for k=1:size(qs,1), contact(k,:)=(toeMap(:,:,k)'*grf(k,:)')'; end
    stanceTorque(middle,:)=ts-contact(:,4:5);
    stancePassive(middle)=ps-contact(:,6);
    if rigidStage7
     stanceTorque(middle,:)=stanceTorque(middle,:)-stanceSpringMap(:,1:2).*(stancePassive(middle)./stanceSpringMap(:,3));
     stancePassive(middle)=0;
    end
    mechanicalPower(middle)=mechanicalPower(middle)+sum(abs(stanceTorque(middle,:).*vs(:,4:5)),2);
    reaction(middle,:)=grf;
    moment(middle)=force(middle,3)+support(:,3)+bodyMoment(middle)-contact(:,3);
    forceResidual(middle,:)=0;
    [sl,sh,srpm]=motor_envelope(vs(:,4:5),fixed);
    contactBounds=[qs(:,4:5)-fixed.jointUpper,fixed.jointLower-qs(:,4:5),...
     (stanceTorque(middle,:)-sh)/fixed.tauMax,(sl-stanceTorque(middle,:))/fixed.tauMax,...
     abs(srpm)/fixed.rpmLimit-1,(s-fixed.smax)/fixed.smax,(-.001-s)/fixed.smax,...
     gapStance/fixed.lengthScale,-grf(:,2)/(fixed.m*fixed.g),...
     (abs(grf(:,1))-fixed.frictionCoefficient*grf(:,2))/(fixed.m*fixed.g)];
   else
    contactBounds=zeros(0,15);
   end
   stanceBounds=zeros(numel(grid.time),size(contactBounds,2));
   stanceBounds(middle,:)=contactBounds;
   bounds=[bounds,stanceBounds];
  end
  r=struct('time',grid.time*scale,'phase',grid.phase,'foot',foot,'torque',torque,...
   'state',[q,v],'acceleration',a,...
   'stanceTorque',stanceTorque,'stancePassive',stancePassive,'reaction',reaction,...
   'mechanicalPower',mechanicalPower,...
   'moment',moment,'bounds',bounds,'forceResidual',forceResidual);
 end
 function [q,v,a,foot,gap]=legMotion(f,s,c,b,hip,hv,ha,scale)
  duration=T*scale;
  polar=f.B*c; d=f.D*c/duration; dd=f.A*c/duration^2;
  er=[sin(polar(:,2)),-cos(polar(:,2))]; et=[cos(polar(:,2)),sin(polar(:,2))];
  foot=polar(:,1).*er;
  fd=d(:,1).*er+polar(:,1).*d(:,2).*et;
  fdd=(dd(:,1)-polar(:,1).*d(:,2).^2).*er+(2*d(:,1).*d(:,2)+polar(:,1).*dd(:,2)).*et;
  spring=s.B*b; sd=s.D*b/duration; sdd=s.A*b/duration^2;
  [q,v,a,gap]=solveLeg(foot,fd,fdd,spring,sd,sdd,hip,hv,ha);
  gap=gap+max(0,-polar(:,1));
 end
 function [q,v,a,gap]=solveLeg(foot,fd,fdd,spring,sd,sdd,hip,hv,ha)
  radiusRequested=hypot(foot(:,1),foot(:,2));
  angle=atan2(foot(:,1),-foot(:,2));
  safeSpring=max(-.002,min(fixed.smax+.002,spring));
  low=exact_polar_geometry(fixed.jointUpper(2)+zeros(size(spring)),safeSpring,leg);
  high=exact_polar_geometry(fixed.jointLower(2)+zeros(size(spring)),safeSpring,leg);
  radius=min(high.R,max(low.R,radiusRequested));
  k=repmat((fixed.jointLower(2)+fixed.jointUpper(2))/2,size(radius));
  for iteration=1:10
   geo=exact_polar_geometry(k,safeSpring,leg);
   k=min(fixed.jointUpper(2),max(fixed.jointLower(2),k-(geo.R-radius)./geo.Rk));
  end
  geo=exact_polar_geometry(k,safeSpring,leg);
  gap=abs(geo.R-radiusRequested);
  q=[hip,zeros(size(k)),pi/2-angle-geo.beta,k,geo.qa];
  v=[hv,zeros(size(k)),zeros(numel(k),3)]; a=[ha,zeros(size(k)),zeros(numel(k),3)];
  for j=1:numel(k)
   [~,~,~,terms]=torque_dynamics_stage4([q(j,:)';v(j,:)'],[0;0],leg);
   map=[terms.toeJacobian(:,4:6);terms.springJacobian(4:6)];
   v(j,4:6)=(map\[fd(j,:)';sd(j)])';
   [~,~,~,terms]=torque_dynamics_stage4([q(j,:)';v(j,:)'],[0;0],leg);
   a(j,4:6)=(map\([fdd(j,:)';sdd(j)]-[terms.toeBias;terms.springBias]))';
  end
 end
 function [base,tau,passive,toeMap,springMap]=inverse(q,v,a,locked)
  if nargin<4, locked=false; end
  generalized=zeros(size(q));
  springMap=zeros(size(q,1),3);
  toeMap=zeros(2,6,size(q,1));
  for j=1:size(q,1)
   [~,~,~,terms]=torque_dynamics_stage4([q(j,:)';v(j,:)'],[0;0],leg);
   generalized(j,:)=(terms.mass*a(j,:)'+terms.bias-terms.passive)';
   toeMap(:,:,j)=terms.toeJacobian;
   springMap(j,:)=terms.springJacobian(4:6);
  end
  base=generalized(:,1:3); tau=generalized(:,4:5); passive=generalized(:,6);
  if locked
   axialLoad=passive./springMap(:,3);
   tau=tau-springMap(:,1:2).*axialLoad;
  end
 end
 function grid=makeGrid(n)
  times=[linspace(0,Tf,n),linspace(Tf,step,n),linspace(step,T,n)]';
  grid=prepare(times,repelem((1:3)',n));
 end
 function grid=prepare(t,phase)
  [hip,hv,ha,support]=hipReference(t,phase);
  flight=phase~=2; other=t(flight)+step*(2*(phase(flight)==1)-1);
  grid=struct('time',t,'phase',phase,'hip',hip,'velocity',hv,'acceleration',ha,'support',support,...
   'foot',phaseSpline(footCount,t/T),'spring',phaseSpline(springCount,t/T),...
   'otherFoot',phaseSpline(footCount,other/T),'otherSpring',phaseSpline(springCount,other/T));
 end
 function phase=phaseAt(t)
  phase=1+(t>=Tf)+(t>step);
 end
 function [hip,hv,ha]=hipSeed(t)
  [hip,hv,ha]=hipReference(t,phaseAt(t));
 end
 function [hip,hv,ha,support]=hipReference(t,phase)
  u=max(0,min(1,(t-step*(phase==3))/Tf));
  hip=u.^(0:5)*flightCoefficients+[stepDistance*(phase==3),zeros(size(t))];
  hv=(u.^(0:4).*(1:5))*flightCoefficients(2:6,:)/Tf;
  ha=(u.^(0:3).*((2:5).*(1:4)))*flightCoefficients(3:6,:)/Tf^2;
  effectiveAcceleration=ha+[0,fixed.g];
  support=[bodyMass*effectiveAcceleration,effectiveAcceleration*[bodyFirstMoment(2);-bodyFirstMoment(1)]];
  middle=find(phase==2);
  if isempty(middle), return; end
  local=max(0,min(Ts,t(middle)-Tf));
  state=interp1(stance.time,stance.state(:,1:12),local,'spline');
  tau=interp1(stance.time,stance.tau,local,'spline');
  hip(middle,:)=state(:,1:2)+[stepDistance,0]; hv(middle,:)=state(:,7:8);
  for k=1:numel(middle)
   j=middle(k);
   [dy,loads]=torque_dynamics_stage4(state(k,:)',tau(k,:),fixed);
   ha(j,:)=dy(7:8)';
   held=[hip(j,:),0,fixed.fixedSwing.angles,hv(j,:),zeros(1,4)];
   heldForce=inverse(held(1:6),held(7:12),[ha(j,:),zeros(1,4)]);
   support(j,:)=[0,0,loads(3)]-heldForce;
  end
 end
 function [base,free]=boundarySpline(n,values,rows)
  if nargin<3, rows=1:6; end
  m=phaseSpline(n,[0;1]);
  H=[m.B(1,:);m.D(1,:);m.A(1,:);m.B(2,:);m.D(2,:);m.A(2,:)];
  scaled=values.*[1;T;T^2;1;T;T^2];
  H=H(rows,:); base=H\scaled(rows,:); free=null(H);
  if useStage5Basis && n==footCount
   edgeCount=numel(rows)/2;
   free=zeros(n,n-2*edgeCount);
   free(edgeCount+1:n-edgeCount,:)=eye(n-2*edgeCount);
  end
 end
 function [xy,velocity,acceleration]=unloadedSwingBoundary(y,dy)
  % Preserve active joint position, velocity and acceleration when releasing
  % the small stance spring displacement at the phase boundary.
  [toe,ankle]=eflm_geometry(y(4),y(5),0,leg);
  q=[y(1:5);ankle]; v=[y(7:11);0]; a=[dy(7:11);0];
  [~,~,~,terms]=torque_dynamics_stage4([q;v],[0;0],leg);
  js=terms.springJacobian;
  v(6)=-js(4:5)*v(4:5)/js(6);
  [~,~,~,terms]=torque_dynamics_stage4([q;v],[0;0],leg);
  a(6)=-(js(4:5)*a(4:5)+terms.springBias)/js(6);
  xy=toe;
  velocity=(terms.toeJacobian*v-y(7:8))';
  acceleration=(terms.toeJacobian*a+terms.toeBias-dy(7:8))';
 end
 function mesh=phaseSpline(n,u)
  if useStage5Basis && n==footCount
   mesh=stage4_spring_mesh(n,u,3);
   return
  end
  % Double phase knots retain C2 without imposing jerk continuity.
  joins=[Tf,step]/T;
  count=n-9;
  interior=interp1(0:3,[0,joins,1],(1:count)*3/(count+1),'linear');
  knots=[zeros(1,5),sort([interior,repelem(joins,2)]),ones(1,5)];
  mesh=stage4_spring_mesh(n,u,4,knots);
 end
end

function differentiated=derivativePP(pp)
[breaks,coefficients,~,order,dimension]=unmkpp(pp);
differentiated=mkpp(breaks,coefficients(:,1:end-1).*(order-1:-1:1),dimension);
end
