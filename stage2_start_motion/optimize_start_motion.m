function result=optimize_start_motion(p,tab,cfg,folder)
improved=isfield(cfg,'improvedStartGeneration') && cfg.improvedStartGeneration;
if improved, cfg.flightEndpointsOnly=true; end
channelCount=18;
if isfield(cfg,'constraintChannelCount'), channelCount=cfg.constraintChannelCount; end
lo=cfg.lower; span=cfg.upper-lo; n=numel(lo); lastX=[]; lastR=[];
label='broad'; done=0; good=0; batchDone=0; batchGood=0; generated=0; lineLength=0; total=cfg.broadStarts;
try
queue=[];
if cfg.useParallel, queue=parallel.pool.DataQueue; afterEach(queue,@receive); end
options=optimoptions('fmincon','Algorithm',cfg.algorithm,'Display','off',...
 'MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,...
 'ConstraintTolerance',cfg.constraintTolerance,'StepTolerance',cfg.stepTolerance,'OutputFcn',@finished);
ms=MultiStart('Display','off','UseParallel',cfg.useParallel,'StartPointsToRun','all');
checkpoints=fullfile(folder,'checkpoints'); if ~isfolder(checkpoints), mkdir(checkpoints); end
earlyBroadTotal=[];
if isfield(cfg,'finishBroadEarly') && cfg.finishBroadEarly
 for chunk=1:ceil(cfg.broadStarts/cfg.save_interval)
  recordPath=fullfile(checkpoints,sprintf('broad_%05d.mat',chunk));
  if ~isfile(recordPath), break; end
  saved=load(recordPath,'record'); record=saved.record;
  expectedFirst=(chunk-1)*cfg.save_interval+1;
  assert(record.first==expectedFirst && record.total==cfg.broadStarts,...
   'Broad checkpoint sequence or original run total does not match.');
  earlyBroadTotal=record.last;
 end
 assert(~isempty(earlyBroadTotal),'No completed broad checkpoint is available.');
 fprintf('Finishing broad after %d completed starts (original target %d).\n',...
  earlyBroadTotal,cfg.broadStarts);
end
best=(cfg.initial-lo)./span; stats=struct;
for stage=1:2
 label='broad'; total=cfg.broadStarts; lb=zeros(1,n); ub=ones(1,n);
 if stage==1 && ~isempty(earlyBroadTotal), total=earlyBroadTotal; end
 if stage==2
  label='narrow'; total=cfg.localStarts; cfg.nodes=cfg.narrowNodes;
  lb=max(0,best-cfg.localRadius); ub=min(1,best+cfg.localRadius);
 end
 lastX=[]; lastR=[]; winner=[]; winnerR=[]; done=0; good=0; generated=0; elapsed=0;
 fprintf('%s: %d starts, %d nodes\n',label,total,cfg.nodes);
 for chunk=1:ceil(total/cfg.save_interval)
  first=(chunk-1)*cfg.save_interval+1; last=min(total,chunk*cfg.save_interval);
  recordPath=fullfile(checkpoints,sprintf('%s_%05d.mat',label,chunk));
  if isfile(recordPath)
   s=load(recordPath,'record'); record=s.record;
   savedTotal=total;
   if stage==1 && ~isempty(earlyBroadTotal), savedTotal=cfg.broadStarts; end
   assert(record.first==first && record.last==last && record.total==savedTotal,...
    'Checkpoint mismatch: existing narrow results use another localStarts setting.');
  else
   pointTag=sprintf('%s_points_%05d.mat',label,chunk);
   if stage==2 && isfield(cfg,'requestedLocalStarts')
    pointTag=sprintf('narrow_points_%d_%05d.mat',total,chunk);
   end
   pointPath=fullfile(checkpoints,pointTag);
   if isfile(pointPath)
    s=load(pointPath); points=s.points;
    validPointTotal=s.total==total;
    if stage==2 && isfield(cfg,'requestedLocalStarts')
     validPointTotal=validPointTotal || s.total>=total;
    end
    assert(isequal(s.lb,lb)&&isequal(s.ub,ub)&&validPointTotal && ...
     size(points,1)==last-first+1,'Start bounds mismatch.');
   else
    stream=RandStream('mt19937ar','Seed',mod(cfg.seed+chunk-1+(stage-1)*1e9,2^32));
    if improved
     generation(first-1);
     points=start_motion_points(stream,last-first+1,p,cfg,tab,lb,ub,best,first==1,...
      @(count)generation(first-1+count));
    else
     points=lb+rand(stream,last-first+1,n).*(ub-lb);
     if isfield(cfg,'automaticTiming') && cfg.automaticTiming
      % Sample the coupled (T_st,D) wedge inside this stage's box.
      timeLo=lo(1)+lb(1)*span(1); timeHi=lo(1)+ub(1)*span(1);
      dutyLo=lo(2)+lb(2)*span(2); dutyHi=lo(2)+ub(2)*span(2);
      minPeriod=max(cfg.minGaitDuration,cfg.minimumNecessaryTime);
      flightMax=cfg.maximumFlightTime;
      dutyLo=max([dutyLo,timeLo/(timeLo+flightMax),1-flightMax/minPeriod]);
      dutyHi=min(dutyHi,timeHi/minPeriod);
      assert(dutyLo<=dutyHi,'No feasible timing in the start-point box.');
      duty=dutyLo+rand(stream,size(points,1),1)*(dutyHi-dutyLo);
      timeMin=max(timeLo,duty*minPeriod);
      timeMax=min(timeHi,duty./(1-duty)*flightMax);
      assert(all(timeMin<=timeMax),'Invalid coupled time bounds.');
      stance=timeMin+rand(stream,size(points,1),1).*(timeMax-timeMin);
      points(:,1)=(stance-lo(1))/span(1);
      points(:,2)=(duty-lo(2))/span(2);
     end
     if stage==1
      z=points(:,cfg.index.fz); points(:,cfg.index.fz)=z./sum(z,2);
      % A force-shaped seed directed toward the requested horizontal impulse.
      for j=1:size(points,1)
       a=lo+points(j,:).*span;
       seedCfg=cfg; seedCfg.deriveInitialHeight=false; % Seed force generation does not require a feasible height.
       b=prescribed_start_motion(a,p,3,seedCfg);
       ep=spline_operators(cfg.controlCount,1);
       cap=max(0,p.frictionCoefficient*b.grf.cz(3:end-1))';
       shape=rand(stream,1,numel(cap)).*cap;
       area=ep.I(3:end-1)*shape';
       if area>0
        initialVx=0;
        if isfield(cfg,'initialState'), initialVx=cfg.initialState.vx; end
        shape=shape*(p.m*(cfg.target.vx-initialVx)/(a(1)*area));
        shape=min(cap,max(-cap,shape));
       end
       a(cfg.index.fx)=shape; points(j,:)=(a-lo)./span;
      end
     end
     if first==1, points(1,:)=best; end
    end
    atomic(pointPath,struct('points',points,'lb',lb,'ub',ub,'total',total));
   end
   problem=createOptimProblem('fmincon','objective',@objective,'nonlcon',@constraints,...
    'x0',points(1,:),'lb',lb,'ub',ub,'options',options);
   batchDone=0; batchGood=0; generated=last; progress;
   clock=tic;
   [candidate,~,~,out]=run(ms,problem,CustomStartPointSet(points));
   drawnow;
   record=struct('first',first,'last',last,'total',total,'x',candidate,...
    'elapsed',toc(clock),'feasibleStarts',batchGood,'solverTotal',out.localSolverTotal);
   atomic(recordPath,struct('record',record));
  end
  if ~isempty(record.x)
   rr=evaluate(record.x);
   if rr.success && (isempty(winner) || better(rr,winnerR)), winner=record.x; winnerR=rr; end
  end
  done=last; generated=last; good=good+record.feasibleStarts; elapsed=elapsed+record.elapsed;
  batchDone=0; batchGood=0; progress;
 end
 endLine;
 if isempty(winner), error('EFLM:NoSolution','No %s-stage solution found.',label); end
 best=winner; stats.(label)=struct('starts',done,'feasibleStarts',good,'elapsed',elapsed);
end
cfg.nodes=cfg.finalNodes; lastX=[]; lastR=[];
if improved
 cfg=rmfield(cfg,'flightEndpointsOnly');
end
final=evaluate(best);
if ~final.success, error('EFLM:NoSolution','Final evaluation failed.'); end
result=struct('parameters',p,'settings',cfg,'bestVariables',lo+best.*span,...
 'final',final,'stageStats',stats,'valid',final.maxViolation<=cfg.constraintTolerance);
result.status='completed_but_infeasible';
if result.valid, result.status='feasible_within_sampled_constraints'; end
catch failure
 endLine;
 rethrow(failure);
end

 function r=evaluate(x)
  if isequal(x,lastX), r=lastR; return; end
  try
   r=evaluate_start_motion(lo+x.*span,p,tab,cfg);
   if ~isfinite(r.objective), error('EFLM:Objective','Invalid work.'); end
  catch ME
   if ~startsWith(ME.identifier,'EFLM:'), rethrow(ME); end
   r=struct('success',false,'objective',cfg.penalty+sum(x.^2),'maxViolation',Inf,...
    'constraintEnvelope',ones(channelCount+cfg.shapeConstraintCount+5,1),'equalityConstraints',ones(3,1));
   if isfield(cfg,'maximumFlightTime'), r.constraintEnvelope(end+1)=1; end
   if isfield(cfg,'maximumTakeoffLegLength'), r.constraintEnvelope(end+1)=1; end
   if isfield(cfg,'deriveInitialHeight') && cfg.deriveInitialHeight
    r.equalityConstraints=ones(2,1);
   end
  end
  lastX=x; lastR=r;
 end
 function f=objective(x), r=evaluate(x); f=r.objective; end
 function [c,e]=constraints(x), r=evaluate(x); c=r.constraintEnvelope; e=r.equalityConstraints; end
 function yes=better(a,b)
  yes=a.success && (~b.success || (a.maxViolation<=cfg.constraintTolerance && ...
   (b.maxViolation>cfg.constraintTolerance || a.objective<b.objective)) || ...
   (b.maxViolation>cfg.constraintTolerance && a.maxViolation<b.maxViolation));
 end
 function stop=finished(x,~,state)
  stop=false; if ~strcmp(state,'done'), return; end
  rr=evaluate(x); value=double(rr.success && rr.maxViolation<=cfg.constraintTolerance);
  if cfg.useParallel && ~isempty(getCurrentTask()), send(queue,value); else, receive(value); end
 end
 function receive(value)
  batchDone=batchDone+1; batchGood=batchGood+value;
  if mod(batchDone,max(1,ceil(cfg.save_interval/20)))==0, progress; end
 end
 function progress
  completed=done+batchDone; feasible=good+batchGood; fraction=min(1,completed/total);
  bars=floor(20*fraction);
  line=sprintf('%s | generated %d/%d | optimized [%s%s] %3.0f%% (%d/%d) | feasible %.1f%% (%d/%d)',label,...
   generated,total,repmat('=',1,bars),repmat(' ',1,20-bars),100*fraction,completed,total,...
   100*feasible/max(1,completed),feasible,completed);
  padding=repmat(' ',1,max(0,lineLength-numel(line)));
  fprintf('%s%s%s',repmat(char(8),1,lineLength),line,padding);
  lineLength=max(lineLength,numel(line));
 end
 function generation(count)
  generated=count;
  if count==done || mod(count-done,max(1,ceil(cfg.save_interval/20)))==0
   progress;
  end
 end
 function endLine
  if lineLength>0, fprintf('\n'); lineLength=0; end
 end
end
function atomic(path,value)
tmp=[path '.tmp']; save(tmp,'-struct','value','-v7'); movefile(tmp,path,'f');
end
