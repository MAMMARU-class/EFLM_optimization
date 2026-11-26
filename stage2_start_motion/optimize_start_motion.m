function result=optimize_start_motion(p,tab,cfg,folder)
lo=cfg.lower; span=cfg.upper-lo; n=numel(lo); lastX=[]; lastR=[];
label='broad'; done=0; good=0; batchDone=0; batchGood=0; lineLength=0; total=cfg.broadStarts;
guard=onCleanup(@endLine); %#ok<NASGU>
queue=[];
if cfg.useParallel, queue=parallel.pool.DataQueue; afterEach(queue,@receive); end
options=optimoptions('fmincon','Algorithm',cfg.algorithm,'Display','off',...
 'MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,...
 'ConstraintTolerance',cfg.constraintTolerance,'StepTolerance',cfg.stepTolerance,'OutputFcn',@finished);
ms=MultiStart('Display','off','UseParallel',cfg.useParallel,'StartPointsToRun','all');
checkpoints=fullfile(folder,'checkpoints'); if ~isfolder(checkpoints), mkdir(checkpoints); end
best=(cfg.initial-lo)./span; stats=struct;
for stage=1:2
 label='broad'; total=cfg.broadStarts; lb=zeros(1,n); ub=ones(1,n);
 if stage==2
  label='narrow'; total=cfg.localStarts; cfg.nodes=cfg.narrowNodes;
  lb=max(0,best-cfg.localRadius); ub=min(1,best+cfg.localRadius);
 end
 lastX=[]; lastR=[]; winner=[]; winnerR=[]; done=0; good=0; elapsed=0;
 fprintf('%s: %d starts, %d nodes\n',label,total,cfg.nodes);
 for chunk=1:ceil(total/cfg.save_interval)
  first=(chunk-1)*cfg.save_interval+1; last=min(total,chunk*cfg.save_interval);
  recordPath=fullfile(checkpoints,sprintf('%s_%05d.mat',label,chunk));
  if isfile(recordPath)
   s=load(recordPath,'record'); record=s.record;
   assert(record.first==first && record.last==last && record.total==total,'Checkpoint mismatch.');
  else
   pointPath=fullfile(checkpoints,sprintf('%s_points_%05d.mat',label,chunk));
   if isfile(pointPath)
    s=load(pointPath); points=s.points;
    assert(isequal(s.lb,lb)&&isequal(s.ub,ub)&&s.total==total,'Start bounds mismatch.');
   else
    stream=RandStream('mt19937ar','Seed',mod(cfg.seed+chunk-1+(stage-1)*1e9,2^32));
    points=lb+rand(stream,last-first+1,n).*(ub-lb);
    if stage==1
     z=points(:,cfg.index.fz); points(:,cfg.index.fz)=z./sum(z,2);
     % A force-shaped seed directed toward the requested horizontal impulse.
     for j=1:size(points,1)
      a=lo+points(j,:).*span; b=prescribed_start_motion(a,p,3,cfg);
      ep=bspline_operators(cfg.controlCount,1);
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
    atomic(pointPath,struct('points',points,'lb',lb,'ub',ub,'total',total));
   end
   problem=createOptimProblem('fmincon','objective',@objective,'nonlcon',@constraints,...
    'x0',points(1,:),'lb',lb,'ub',ub,'options',options);
   batchDone=0; batchGood=0; clock=tic;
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
  done=last; good=good+record.feasibleStarts; elapsed=elapsed+record.elapsed;
  batchDone=0; batchGood=0; progress;
 end
 endLine;
 if isempty(winner), error('EFLM:NoSolution','No %s-stage solution found.',label); end
 best=winner; stats.(label)=struct('starts',done,'feasibleStarts',good,'elapsed',elapsed);
end
cfg.nodes=cfg.finalNodes; lastX=[]; lastR=[]; final=evaluate(best);
if ~final.success, error('EFLM:NoSolution','Final evaluation failed.'); end
result=struct('parameters',p,'settings',cfg,'bestVariables',lo+best.*span,...
 'final',final,'stageStats',stats,'valid',final.maxViolation<=cfg.constraintTolerance);
result.status='completed_but_infeasible';
if result.valid, result.status='feasible_within_sampled_constraints'; end

 function r=evaluate(x)
  if isequal(x,lastX), r=lastR; return; end
  try
   r=evaluate_start_motion(lo+x.*span,p,tab,cfg);
   if ~isfinite(r.objective), error('EFLM:Objective','Invalid work.'); end
  catch ME
   if ~startsWith(ME.identifier,'EFLM:'), rethrow(ME); end
   r=struct('success',false,'objective',cfg.penalty+sum(x.^2),'maxViolation',Inf,...
    'constraintEnvelope',ones(18+cfg.shapeConstraintCount+5,1),'equalityConstraints',ones(3,1));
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
  line=sprintf('%s progress [%s%s] %3.0f%% | feasible %.1f%% (%d/%d)',label,...
   repmat('=',1,bars),repmat(' ',1,20-bars),100*fraction,100*feasible/max(1,completed),feasible,completed);
  fprintf('%s%s',repmat(char(8),1,lineLength),line); lineLength=numel(line);
 end
 function endLine
  if lineLength>0, fprintf('\n'); lineLength=0; end
 end
end
function atomic(path,value)
tmp=[path '.tmp']; save(tmp,'-struct','value','-v7'); movefile(tmp,path,'f');
end
