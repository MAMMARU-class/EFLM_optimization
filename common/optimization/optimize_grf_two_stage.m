function result=optimize_grf_two_stage(p,tab,cfg,folder,finishBroadEarly)
% Broad/narrow MultiStart in resumable chunks; dense polish remains unchanged.
if nargin<5, finishBroadEarly=false; end
lo=cfg.lower; width=cfg.upper-lo; nv=numel(lo); timer=tic;
adaptive=isfield(cfg,'adaptiveSwing') && cfg.adaptiveSwing;
swingReference=[]; swingWinner=[]; batchCandidates=[];
swingReferenceReport=[NaN NaN NaN]; % accepted reference time, mean speed, CoT
fastestVerifiedSpeed=-Inf; swingCheckStatus='';
if adaptive
 swingReference=cfg.swingReference;
 root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
 addpath(fullfile(root,'stage3_swing_motion'),fullfile(root,'stage4_1_multi_body_stance'));
end
cfg.broadNodes=cfg.nodes;
cfg.flightEndpointsOnly=cfg.layoutVersion==4;
if cfg.layoutVersion==4
 springEnabled=~isfield(cfg,'springEnabled') || cfg.springEnabled;
 cfg.toeAngleStartTable=build_toe_angle_start_table(p,springEnabled);
end
lastX=[]; lastR=[]; stage=0; completed=0; feasible=0;
progressLabel='broad'; progressTotal=0;
batchCompleted=0; batchFeasible=0; generated=0; lineLength=0;
skipped=0; batchSkipped=0;
try
if cfg.useParallel
 queue=parallel.pool.DataQueue; afterEach(queue,@receiveStart);
else
 queue=[];
end
if cfg.layoutVersion==4
 op=spline_operators(cfg.controlCount,1); forceScale=p.m*p.g;
else
 op=spline_operators(cfg.bsplineXN,1); forceScale=cfg.bsplineForceBound;
end
A=zeros(2,nv); A(1,cfg.index.fx)=op.I(2:end-1)/forceScale;
A(2,cfg.index.fz)=1; Aeq=A.*width; beq=[0;1]-A*lo';
options=optimoptions('fmincon','Algorithm',cfg.algorithm,'Display','off',...
 'MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,...
 'ConstraintTolerance',cfg.constraintTolerance,'StepTolerance',cfg.stepTolerance,...
 'FiniteDifferenceStepSize',1e-6,'OutputFcn',@recordStart);
ms=MultiStart('Display','off','UseParallel',cfg.useParallel,'StartPointsToRun','all','MaxTime',Inf);
checkpoints=fullfile(folder,'checkpoints');
if ~isfolder(checkpoints), mkdir(checkpoints); end
checkpointBroadTotal=cfg.broadStarts;
if isfield(cfg,'checkpointBroadTotal'), checkpointBroadTotal=cfg.checkpointBroadTotal; end
broadLimit=cfg.broadStarts;
stopFile=fullfile(checkpoints,'broad_early_stop.mat');
if isfile(stopFile)
 saved=load(stopFile,'decision'); decision=saved.decision;
 if decision.plannedStarts~=cfg.broadStarts || decision.saveInterval~=cfg.save_interval || ...
    decision.completedStarts<1 || decision.completedStarts>cfg.broadStarts || ...
    mod(decision.completedStarts,cfg.save_interval)~=0
  error('EFLM:ResumeSettings','Early-stop marker does not match saved settings.');
 end
 broadLimit=decision.completedStarts;
 fprintf('Resuming early broad stop at %d/%d starts.\n',broadLimit,cfg.broadStarts);
elseif finishBroadEarly
 chunks=ceil(cfg.broadStarts/cfg.save_interval);
 completedChunks=0;
 for cutoffChunk=1:chunks
  path=fullfile(checkpoints,sprintf('broad_%05d.mat',cutoffChunk));
  if ~isfile(path), break; end
  saved=load(path,'record'); record=saved.record;
  first=(cutoffChunk-1)*cfg.save_interval+1;
  last=min(cutoffChunk*cfg.save_interval,cfg.broadStarts);
  if record.first~=first || record.last~=last || ...
     ~ismember(record.total,[cfg.broadStarts checkpointBroadTotal])
   error('EFLM:ResumeSettings','Broad checkpoint %s does not match saved settings.',path);
  end
  completedChunks=cutoffChunk;
 end
 if completedChunks==0
  error('EFLM:ResumeSettings','No completed broad checkpoint is available for early stop.');
 end
 if completedChunks<chunks
  broadLimit=min(completedChunks*cfg.save_interval,cfg.broadStarts);
  decision=struct('completedStarts',broadLimit,'plannedStarts',cfg.broadStarts,...
   'saveInterval',cfg.save_interval);
  atomicSave(stopFile,struct('decision',decision));
  fprintf('Stopping broad search at %d/%d completed starts.\n',broadLimit,cfg.broadStarts);
 end
end
problem=createOptimProblem('fmincon','x0',(cfg.initial-lo)./width,'objective',@objective,...
 'nonlcon',@constraints,'Aeq',Aeq,'beq',beq,'lb',zeros(1,nv),'ub',ones(1,nv),'options',options);
if adaptive
 timing=zeros(2,nv); timing(:,4:5)=[1 -1;-1 -1];
 problem.Aineq=timing.*width;
 problem.bineq=[-1e-8;-2*cfg.minGaitDuration]-timing*lo';
end
[xg,globalStats]=searchChunks('broad',cfg.broadStarts,problem,broadLimit);
if isempty(xg), error('EFLM:NoSolution','No broad-stage solution found.'); end
centers=xg;
if ~isfield(cfg,'narrowCenterCount'), cfg.narrowCenterCount=1; end
if cfg.layoutVersion==4 && ~isfield(cfg,'narrowStartRadius')
 cfg.narrowStartRadius=min(0.03,cfg.localRadius);
end
if cfg.narrowCenterCount>1
 planPath=fullfile(checkpoints,'narrow_plan.mat');
 if isfile(planPath)
  saved=load(planPath,'plan'); plan=saved.plan;
  if plan.requested~=cfg.narrowCenterCount || plan.broadLimit~=broadLimit
   error('EFLM:ResumeSettings','Saved narrow search plan differs from the requested plan.');
  end
 else
  centers=selectNarrowCenters(xg);
  plan=struct('centers',centers,'requested',cfg.narrowCenterCount,'broadLimit',broadLimit);
  atomicSave(planPath,struct('plan',plan));
 end
 centers=plan.centers;
end
centerCount=size(centers,1);
fprintf('Narrow: %d/%d non-overlapping boxes, %d starts per box (%d total).\n',...
 centerCount,cfg.narrowCenterCount,cfg.localStarts,centerCount*cfg.localStarts);
if isfield(cfg,'narrowNodes'), cfg.nodes=cfg.narrowNodes; end
lastX=[]; lastR=[];
localWinners=centers;
for box=1:centerCount
 label='narrow';
 if cfg.narrowCenterCount>1, label=sprintf('narrow_box_%03d',box); end
 if cfg.layoutVersion==4, label=sprintf('narrow_near_box_%03d',box); end
 problem.x0=centers(box,:);
 problem.lb=max(0,problem.x0-cfg.localRadius);
 problem.ub=min(1,problem.x0+cfg.localRadius);
 displayLabel=sprintf('narrow %d/%d',box,centerCount);
 [xl,boxStats(box)]=searchChunks(label,cfg.localStarts,problem,cfg.localStarts,displayLabel); %#ok<AGROW>
 if ~isempty(xl) && better(evaluate(xl),evaluate(problem.x0)), localWinners(box,:)=xl; end
end
localStats=struct;
for name=fieldnames(boxStats)'
 localStats.(name{1})=sum([boxStats.(name{1})]);
end
localStats.boxes=boxStats;
localStats.centers=centers;
stage=3; cfg.nodes=cfg.finalNodes; lastX=[]; lastR=[]; stageClock=tic;
if adaptive
 if isempty(swingWinner), error('EFLM:NoSolution','No stance candidate passed both swing models.'); end
 incumbent=swingWinner.x;
 incumbentDense=swingWinner.stance;
 polish=struct('starts',0,'successfulStarts',0,'iterations',0,'functionEvaluations',0,'elapsed',0);
else
winningBox=1; best=localWinners(1,:); bestDense=evaluate(best);
for box=2:centerCount
 other=evaluate(localWinners(box,:));
 if better(other,bestDense)
  winningBox=box; best=localWinners(box,:); bestDense=other;
 end
end
localLo=max(0,centers(winningBox,:)-cfg.localRadius);
localHi=min(1,centers(winningBox,:)+cfg.localRadius);
incumbent=best; dense=evaluate(best); incumbentDense=dense; active=[];
safe=(cfg.initial-lo)./width; safeDense=evaluate(safe);
if safeDense.success && safeDense.maxViolation<=cfg.constraintTolerance && better(safeDense,incumbentDense)
 incumbent=safe; incumbentDense=safeDense;
end
if ~dense.success && incumbentDense.success, best=incumbent; dense=incumbentDense; end
polish=struct('starts',0,'successfulStarts',0,'iterations',0,'functionEvaluations',0,'elapsed',0);
for pass=1:16
 if ~dense.success, break; end
 for ch=1:size(dense.constraintChannels,2)
  [~,rows]=maxk(dense.constraintChannels(:,ch),3);
  active=[active;(ch-1)*cfg.nodes+rows]; %#ok<AGROW>
 end
 active=unique([active;(numel(dense.constraintChannels)+1:numel(dense.constraints))']);
 [candidate,~,flag,out]=fmincon(@objective,best,[],[],Aeq,beq,...
  localLo,localHi,@activeConstraints,options);
 check=evaluate(candidate); polish.starts=pass;
 polish.successfulStarts=polish.successfulStarts+(flag>0);
 polish.iterations=polish.iterations+out.iterations;
 polish.functionEvaluations=polish.functionEvaluations+out.funcCount;
 if better(check,incumbentDense), incumbent=candidate; incumbentDense=check; end
 best=candidate; dense=check;
 if check.success && check.maxViolation<=cfg.constraintTolerance, break; end
end
polish.elapsed=toc(stageClock);
end
if ~incumbentDense.success
 error('EFLM:NoSolution','Dense evaluation failed: %s (%s)',...
  incumbentDense.errorMessage,incumbentDense.errorIdentifier);
end
if cfg.flightEndpointsOnly
 incumbentDense.body=sample_grf_flight(incumbentDense.body,p);
end
cfg=rmfield(cfg,'flightEndpointsOnly');
if isfield(cfg,'toeAngleStartTable'), cfg=rmfield(cfg,'toeAngleStartTable'); end
result=struct('parameters',p,'settings',cfg,'bestVariables',lo+incumbent.*width,...
 'final',incumbentDense,'elapsed',toc(timer));
result.valid=result.final.maxViolation<=cfg.constraintTolerance && result.final.body.distance>0 && ...
 max(abs(result.final.body.periodic([1 3])))<1e-8;
result.status='completed_but_infeasible';
if result.valid, result.status='feasible_within_sampled_constraints'; end
result.stageStats=struct('global',globalStats,'local',localStats,'polish',polish);
result.broadStoppedEarly=broadLimit<cfg.broadStarts;
result.broadCompletedStarts=broadLimit;
if adaptive, result.swing=swingWinner.swing; end
catch failure
 finishProgress();
 rethrow(failure);
end

 function centers=selectNarrowCenters(winner)
  % Merge candidate pools across chunks. Older checkpoints retain only their winner.
  candidates=winner; r=evaluate(winner); costs=r.objective;
  broadFiles=dir(fullfile(checkpoints,'broad_*.mat'));
  for broadFile=broadFiles'
   token=regexp(broadFile.name,'^broad_(\d+)\.mat$','tokens','once');
   if isempty(token), continue; end
   chunk=str2double(token{1});
   saved=load(fullfile(broadFile.folder,broadFile.name),'record');
   record=saved.record;
   if record.last>broadLimit, continue; end
   if adaptive
    auditFile=fullfile(checkpoints,sprintf('broad_swing_%05d.mat',chunk));
    if ~isfile(auditFile), continue; end
    audit=load(auditFile);
    if isfield(cfg,'swingKeepThrough') && record.last>cfg.swingKeepThrough && ...
      (~isfield(audit,'interval') || audit.interval~=cfg.swingCheckInterval), continue; end
    if isempty(audit.accepted), continue; end
    candidates(end+1,:)=audit.accepted.x;
    costs(end+1,1)=audit.accepted.stance.objective;
   elseif isfield(record,'narrowCandidates')
    candidates=[candidates;record.narrowCandidates]; %#ok<AGROW>
    costs=[costs;record.narrowCandidateCosts]; %#ok<AGROW>
   elseif ~isempty(record.x)
    r=evaluate(record.x);
    if r.success && r.maxViolation<=cfg.constraintTolerance
     candidates(end+1,:)=record.x; costs(end+1,1)=r.objective; %#ok<AGROW>
    end
   end
  end
  [~,order]=sort(costs);
  centers=zeros(0,nv); selectedLo=centers; selectedHi=centers;
  for i=order(:)'
   x=candidates(i,:); lower=max(0,x-cfg.localRadius); upper=min(1,x+cfg.localRadius);
   if any(all(lower<=selectedHi & upper>=selectedLo,2)), continue; end
   r=evaluate(x);
   if ~r.success || r.maxViolation>cfg.constraintTolerance, continue; end
   centers(end+1,:)=x; selectedLo(end+1,:)=lower; selectedHi(end+1,:)=upper; %#ok<AGROW>
   if size(centers,1)==cfg.narrowCenterCount, break; end
  end
  if isempty(centers)
   error('EFLM:NoSolution','No feasible broad candidate for narrow search.');
  end
 end

 function [winner,stats]=searchChunks(label,total,baseProblem,searchLimit,displayLabel)
  if nargin<5, displayLabel=label; end
  if ~strcmp(label,'broad')
   savedChunks=dir(fullfile(checkpoints,[label '_*.mat']));
   for savedChunk=savedChunks'
    if isempty(regexp(savedChunk.name,[ '^' label '_\d+\.mat$'],'once')), continue; end
    savedChunkData=load(fullfile(savedChunk.folder,savedChunk.name),'record');
    searchLimit=max(searchLimit,savedChunkData.record.last);
   end
  end
  stage=1; if ~strcmp(label,'broad'), stage=2; end
  progressLabel=displayLabel; progressTotal=searchLimit;
  completed=0; feasible=0; batchCompleted=0; batchFeasible=0; generated=0;
  skipped=0; batchSkipped=0;
  winner=[]; winnerResult=[];
  elapsed=0; solverTotal=0; solverSuccess=0; solutions=0;
  chunkSize=cfg.save_interval;
  if searchLimit<total
   fprintf('%s: %d/%d completed starts, %d nodes\n',displayLabel,searchLimit,total,cfg.nodes);
  else
   fprintf('%s: %d starts, %d nodes\n',displayLabel,total,cfg.nodes);
  end
  chunk=0;
  swingPending=zeros(0,nv); swingCheckedThrough=0; latestSaved=0;
  if adaptive
   if ~isfield(cfg,'swingCheckInterval'), cfg.swingCheckInterval=cfg.save_interval; end
   savedRecords=dir(fullfile(checkpoints,[label '_*.mat']));
   for savedRecord=savedRecords'
    if isempty(regexp(savedRecord.name,['^' label '_\d+\.mat$'],'once')), continue; end
    prior=load(fullfile(savedRecord.folder,savedRecord.name),'record');
    latestSaved=max(latestSaved,prior.record.last);
   end
  end
  while completed<searchLimit
   chunk=chunk+1;
   first=completed+1; last=min(first+chunkSize-1,total);
   if adaptive && first>latestSaved
    last=min(last,swingCheckedThrough+cfg.swingCheckInterval);
   end
   path=fullfile(checkpoints,sprintf('%s_%05d.mat',label,chunk));
   if isfile(path)
    saved=load(path,'record'); record=saved.record;
    allowedTotal=total;
    if strcmp(label,'broad'), allowedTotal=[total checkpointBroadTotal]; end
    if strcmp(label,'broad')
     matches=record.first==first && record.last==last && ismember(record.total,allowedTotal);
    else
     matches=record.first==first && record.last>=first;
    end
    if ~matches
     error('EFLM:ResumeSettings','Checkpoint %s does not match start positions.',path);
    end
    last=record.last;
   else
    chunkClock=tic; batchCompleted=0; batchFeasible=0; batchCandidates=zeros(0,nv);
    showGeneration(displayLabel,first-1,searchLimit);
    chunkCfg=cfg; chunkCfg.startChunkFirst=first;
    chunkProblem=baseProblem;
    if adaptive
     chunkProblem.lb(5)=max(chunkProblem.lb(5),max(cfg.swingLower,.8*swingReference)/width(5));
     chunkProblem.ub(5)=min(chunkProblem.ub(5),(swingReference+cfg.swingUpper)/(2*width(5)));
     chunkProblem.x0=max(chunkProblem.lb,min(chunkProblem.ub,chunkProblem.x0));
    end
    points=grf_start_chunk(checkpoints,label,chunk,total,chunkCfg,chunkProblem,...
     @(count)showGeneration(displayLabel,count,searchLimit));
    batchSkipped=last-first+1-size(points,1);
    generated=last;
    showProgress(displayLabel,searchLimit);
    if isempty(points)
     x=[]; ss=[];
     out=struct('localSolverTotal',0,'localSolverSuccess',0);
    else
     chunkProblem.x0=points(1,:);
     [x,~,~,out,ss]=run(ms,chunkProblem,CustomStartPointSet(points));
    end
    if cfg.useParallel, drawnow; end % Deliver completed worker messages before saving.
    record=struct('first',first,'last',last,'total',total,'x',x,...
     'elapsed',toc(chunkClock),'localSolverTotal',out.localSolverTotal,...
     'localSolverSuccess',out.localSolverSuccess,'solutions',numel(ss),...
     'reportedStarts',batchCompleted,'feasibleStarts',batchFeasible,...
     'skippedStarts',batchSkipped,...
     'completedAt',char(datetime('now','TimeZone','Asia/Tokyo','Format','yyyy-MM-dd HH:mm:ss Z')));
    if stage==1
     record.narrowCandidates=zeros(numel(ss),nv);
     record.narrowCandidateCosts=zeros(numel(ss),1);
     for solution=1:numel(ss)
      record.narrowCandidates(solution,:)=ss(solution).X(:)';
      record.narrowCandidateCosts(solution)=ss(solution).Fval;
     end
    end
    if adaptive, record.swingCandidates=unique(batchCandidates,'rows','stable'); end
    atomicSave(path,struct('record',record));
   end
   completed=last; generated=last; feasible=feasible+record.feasibleStarts;
   if isfield(record,'skippedStarts'), skipped=skipped+record.skippedStarts; end
   batchSkipped=0;
   batchCompleted=0; batchFeasible=0;
   if adaptive
    swingPending=[swingPending;record.swingCandidates]; %#ok<AGROW>
    auditPath=fullfile(checkpoints,sprintf('%s_swing_%05d.mat',label,chunk));
    keepAudit=isfile(auditPath);
    if isfield(cfg,'swingKeepThrough') && strcmp(label,'broad')
     if keepAudit && last>cfg.swingKeepThrough
      auditMetadata=load(auditPath,'interval');
      keepAudit=isfield(auditMetadata,'interval') && auditMetadata.interval==cfg.swingCheckInterval;
     end
    end
    due=last-swingCheckedThrough>=cfg.swingCheckInterval || last==searchLimit || ...
     (last==latestSaved && last>swingCheckedThrough);
    accepted=[];
    if keepAudit
     savedAudit=load(auditPath,'accepted'); accepted=savedAudit.accepted;
    elseif due && last>=latestSaved
     [accepted,swingChecks]=checkSwing(unique(swingPending,'rows','stable'));
     atomicSave(auditPath,struct('accepted',accepted,'checks',swingChecks,...
      'referenceBefore',swingReference,'first',swingCheckedThrough+1,'last',last,'interval',cfg.swingCheckInterval));
    end
    checked=keepAudit || (due && last>=latestSaved);
    if checked
     swingCheckedThrough=last; swingPending=zeros(0,nv);
    end
    if checked && ~isempty(accepted)
     acceptedTime=lo(5)+accepted.x(5)*width(5);
     acceptedSpeed=accepted.stance.body.speed;
     if acceptedSpeed>fastestVerifiedSpeed || acceptedTime<swingReference
      swingReference=acceptedTime;
      swingReferenceReport=[acceptedTime acceptedSpeed accepted.stance.cot];
     end
     fastestVerifiedSpeed=max(fastestVerifiedSpeed,acceptedSpeed);
     if isempty(swingWinner) || better(accepted.stance,swingWinner.stance), swingWinner=accepted; end
    elseif checked
     swingReference=min(cfg.swingUpper,swingReference+.05*(cfg.upper(5)-cfg.swingLower));
    end
   end
   if adaptive
    if ~isempty(accepted) && (isempty(winner) || better(accepted.stance,winnerResult))
     winner=accepted.x; winnerResult=accepted.stance;
    end
   elseif ~isempty(record.x)
    r=evaluate(record.x);
    if isempty(winner) || better(r,winnerResult), winner=record.x; winnerResult=r; end
   end
   swingCheckStatus='';
   elapsed=elapsed+record.elapsed; solverTotal=solverTotal+record.localSolverTotal;
   solverSuccess=solverSuccess+record.localSolverSuccess; solutions=solutions+record.solutions;
   showProgress(displayLabel,searchLimit);
  end
  finishProgress();
  stats=struct('starts',solverTotal,'successfulStarts',solverSuccess,...
   'distinctSolutions',solutions,'feasibleStarts',feasible,'skippedStarts',skipped,'elapsed',elapsed);
 end
 function stop=recordStart(x,~,state)
  stop=false;
  if ~strcmp(state,'done') || stage<1 || stage>2, return; end
  r=evaluate(x); isFeasible=r.success && r.maxViolation<=cfg.constraintTolerance;
  if cfg.useParallel && ~isempty(getCurrentTask())
   if adaptive, send(queue,[double(isFeasible),x(:)']); else, send(queue,double(isFeasible)); end
  else
   if adaptive, receiveStart([double(isFeasible),x(:)']); else, receiveStart(double(isFeasible)); end
  end
 end
 function receiveStart(message)
  isFeasible=message(1);
  if adaptive && isFeasible, batchCandidates(end+1,:)=message(2:end); end
  batchCompleted=batchCompleted+1; batchFeasible=batchFeasible+isFeasible;
  if mod(completed+batchCompleted,max(1,ceil(cfg.save_interval/20)))==0
   showProgress(progressLabel,progressTotal);
  end
 end
 function [accepted,checks]=checkSwing(candidates)
  accepted=[]; costs=inf(size(candidates,1),1);
  checks=struct('simplifiedTried',0,'simplifiedPassed',0,'multibodyPassed',0);
  for i=1:size(candidates,1)
   candidate=evaluate(candidates(i,:));
   if candidate.success, costs(i)=candidate.objective; end
  end
  [~,order]=sort(costs,'ascend');
  order=order(1:min(10,numel(order)));
  for rank=1:numel(order)
   i=order(rank);
   if ~isfinite(costs(i)), break; end
   try
    dense=sim_cycle_stage1_point_mass(lo+candidates(i,:).*width,p,tab,cfg,cfg.finalNodes);
   catch failure
    if startsWith(failure.identifier,'EFLM:'), continue; end
    rethrow(failure);
   end
   if ~dense.success || dense.maxViolation>cfg.constraintTolerance, continue; end
   xPhysical=lo+candidates(i,:).*width;
   if xPhysical(5)<=xPhysical(4), continue; end
   swingCheckStatus=sprintf('swing check %d/%d | speed %.6g m/s | CoT %.6g',...
    rank,min(10,nnz(isfinite(costs))),dense.body.speed,dense.cot);
   showProgress(progressLabel,progressTotal);
   drawnow;
   swing=stage1_candidate_swing(dense,p,cfg);
   checks.simplifiedTried=checks.simplifiedTried+1;
   if ~isempty(swing.simplified) && swing.simplified.valid
    checks.simplifiedPassed=checks.simplifiedPassed+1;
   end
   if swing.valid
    checks.multibodyPassed=1;
    accepted=struct('x',candidates(i,:),'stance',dense,'swing',swing);
    return;
   end
  end
 end
 function showProgress(label,total)
  processed=completed+batchCompleted+batchSkipped; good=feasible+batchFeasible;
  skipCount=skipped+batchSkipped; done=processed-skipCount;
  fraction=min(1,processed/total); ratio=good/max(1,done); barWidth=20;
  filled=floor(barWidth*fraction);
  line=sprintf('%s | generated %d/%d | optimized [%s%s] %3.0f%% (%d/%d) | feasible %.1f%% (%d/%d)',...
   label,generated,total,repmat('=',1,filled),repmat(' ',1,barWidth-filled),...
   100*fraction,processed,total,100*ratio,good,done);
  if stage==2 && skipCount>0
   line=strrep(line,'optimized [','processed [');
   line=sprintf('%s | skipped %d',line,skipCount);
  end
  if ~isempty(swingCheckStatus)
   line=sprintf('%s | T_sw_ref %.6g s | %s',line,swingReference,swingCheckStatus);
  elseif adaptive
   line=sprintf('%s | T_sw_ref %.6g s | speed %.6g m/s | CoT %.6g',line,swingReferenceReport);
  end
  writeProgressLine(line);
 end
 function showGeneration(label,count,total)
  generated=count;
  if count==completed || mod(count-completed,max(1,ceil(cfg.save_interval/20)))==0
   showProgress(label,total);
  end
 end
 function writeProgressLine(line)
  if lineLength>0, fprintf(1,'%s',repmat(char(8),1,lineLength)); end
  padding=max(0,lineLength-numel(line)); fprintf(1,'%s%s',line,repmat(' ',1,padding));
  lineLength=numel(line)+padding;
 end
 function finishProgress()
  if lineLength>0, fprintf('\n'); lineLength=0; end
 end
 function yes=better(a,b)
  yes=a.success && (~b.success || ...
   (a.maxViolation<=cfg.constraintTolerance && ...
    (b.maxViolation>cfg.constraintTolerance || a.objective<b.objective)) || ...
   (b.maxViolation>cfg.constraintTolerance && a.maxViolation<b.maxViolation));
 end
 function r=evaluate(x)
  if isequal(x,lastX), r=lastR; return; end
  try
   r=sim_cycle_stage1_point_mass(lo+x.*width,p,tab,cfg,cfg.nodes);
   if r.body.distance<=0 || ~isfinite(r.objective), error('EFLM:Distance','Invalid displacement.'); end
  catch ME
   if ~startsWith(ME.identifier,'EFLM:'), rethrow(ME); end
   channelCount=16; trailingCount=4;
   if cfg.layoutVersion==4
    channelCount=cfg.constraintChannelCount; trailingCount=cfg.shapeConstraintCount+4;
   end
   r=struct('success',false,'objective',cfg.penalty+sum(x.^2),'maxViolation',Inf,...
    'constraints',ones(channelCount*cfg.nodes+trailingCount,1),'constraintEnvelope',ones(channelCount+trailingCount,1),...
    'errorIdentifier',ME.identifier,'errorMessage',ME.message);
  end
  lastX=x; lastR=r;
 end
 function f=objective(x), r=evaluate(x); f=r.objective; end
 function [c,e]=constraints(x), r=evaluate(x); c=r.constraintEnvelope; e=[]; end
 function [c,e]=activeConstraints(x), r=evaluate(x); c=r.constraints(active); e=[]; end
 function atomicSave(path,value)
  temporary=[path '.tmp']; save(temporary,'-struct','value','-v7');
  movefile(temporary,path,'f');
 end
end
