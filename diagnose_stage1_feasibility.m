function [trials,folder]=diagnose_stage1_feasibility(runFolder,count,workers,rangeOptions)
% Generate broad starts and record why each local solve ends infeasible.
% Example: diagnose_stage1_feasibility(runFolder,2000,4)
% Pass zero workers for serial execution. Results go under _logs/stage1_diagnostics.
root=fileparts(mfilename('fullpath'));

% Diagnostic settings. Each range is [lower, upper, initial].
defaults.runFolder=fullfile(root,'_logs','stage1_point_mass','20261201_005204_751');
defaults.count=2000;
defaults.workers=20;                     % 0 runs in serial
defaults.retryMaxEvaluations=500;         % one retry for every infeasible first result
defaults.useCurrentCode=true;            % false uses the original source and settings
% Basic ranges from the 20261126_124653_117 run.
defaults.ranges.changeRanges=true;       % false uses the saved parameter ranges
defaults.ranges.vx0=[1.0,3.5,1.0];       % initial horizontal speed [m/s]
defaults.ranges.thetaL=deg2rad([40,65,50]); % initial leg angle [rad]
defaults.ranges.r0=[0.26,0.33,0.30];     % initial leg length [m]
defaults.ranges.stanceTime=[0.05,0.25,0.15]; % stance time [s]
defaults.ranges.duty=[0.3,0.6,0.5];       % T_st / T

if nargin<1 || isempty(runFolder), runFolder=defaults.runFolder; end
if nargin<2 || isempty(count), count=defaults.count; end
if nargin<3 || isempty(workers), workers=defaults.workers; end
if nargin<4, rangeOptions=struct; end
validateattributes(rangeOptions,{'struct'},{'scalar'});
ranges=defaults.ranges;
for key=fieldnames(rangeOptions)'
 assert(isfield(ranges,key{1}),'Unknown range option: %s',key{1});
 ranges.(key{1})=rangeOptions.(key{1});
end
validateattributes(ranges.changeRanges,{'logical'},{'scalar'});
validateattributes(count,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(workers,{'numeric'},{'scalar','integer','nonnegative','finite'});

saved=load(fullfile(runFolder,'settings.mat'),'cfg','p');
cfg=saved.cfg; p=saved.p;
assert(cfg.layoutVersion==4 && strcmp(cfg.curveType,'bspline'),...
 'Diagnostics require the current Stage 1 checkpoint layout.');
source=fullfile(runFolder,'source');
if defaults.useCurrentCode, source=root; end
assert(isfolder(fullfile(source,'common')) && isfolder(fullfile(source,'stage1_point_mass')),...
 'The original source snapshot is required.');
originalPath=path;
pathGuard=onCleanup(@()path(originalPath)); %#ok<NASGU>
addpath(genpath(fullfile(source,'common')),fullfile(source,'stage1_point_mass'));
if defaults.useCurrentCode
 currentDefaults=grf_optimization_settings(struct);
 cfg.minimumInteriorSpringDisplacement=currentDefaults.minimumInteriorSpringDisplacement;
end
if defaults.useCurrentCode
 cfg.constraintChannelCount=currentDefaults.constraintChannelCount;
else
 cfg.constraintChannelCount=15;
end
cfg.flightEndpointsOnly=true;
tab=build_exact_geometry_cache(p,true);
op=spline_operators(cfg.controlCount,1);
if ranges.changeRanges, cfg=applyDiagnosticRanges(cfg,p,op,ranges); end
width=cfg.upper-cfg.lower;
A=zeros(2,numel(width));
A(1,cfg.index.fx)=op.I(2:end-1)/(p.m*p.g);
A(2,cfg.index.fz)=1;
problem=struct('Aeq',A.*width,'beq',[0;1]-A*cfg.lower',...
 'lb',zeros(size(width)),'ub',ones(size(width)));
problem.x0=(cfg.initial-cfg.lower)./width;
stream=RandStream('mt19937ar','Seed',cfg.seed);
starts=grf_start_points(stream,count,cfg,problem,true,true);
indices=(1:count)';
options=optimoptions('fmincon','Algorithm',cfg.algorithm,'Display','off',...
 'MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,...
 'ConstraintTolerance',cfg.constraintTolerance,'StepTolerance',cfg.stepTolerance,...
 'FiniteDifferenceStepSize',1e-6);
retryOptions=optimoptions(options,'MaxFunctionEvaluations',defaults.retryMaxEvaluations);
names=constraintNames(cfg);
folder=fullfile(root,'_logs','stage1_diagnostics',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
fprintf('Run folder: %s\n',folder);
fprintf('Model source: %s\n',source);
fprintf('Restart budget: %d evaluations per initially infeasible trial\n',defaults.retryMaxEvaluations);
if isfield(cfg,'minimumInteriorSpringDisplacement')
 fprintf('Interior spring minimum: %.6g mm\n',1000*cfg.minimumInteriorSpringDisplacement);
end
if ranges.changeRanges, fprintf('Start points: generated with diagnostic ranges\n');
else, fprintf('Start points: generated with saved ranges\n'); end

results=cell(count,1);
completed=0; feasible=0; lineLength=0;
if workers>0
 pool=gcp('nocreate');
 if isempty(pool), pool=parpool('Processes',workers); end
 workers=min(workers,pool.NumWorkers);
 fprintf('MultiStart: %d workers\n',workers);
 queue=parallel.pool.DataQueue;
 listener=afterEach(queue,@receiveProgress);
end
fprintf('broad: %d starts, %d nodes\n',count,cfg.nodes);
showProgress();
if workers>0
 parfor (i=1:count,workers)
  record=solveTrial(starts(i,:),cfg,p,tab,problem,options,retryOptions,names);
  results{i}=record;
  send(queue,record.feasible);
 end
 drawnow;
 delete(listener);
else
 for i=1:count
  results{i}=solveTrial(starts(i,:),cfg,p,tab,problem,options,retryOptions,names);
  receiveProgress(results{i}.feasible);
 end
end
records=vertcat(results{:});
completed=count; feasible=nnz([records.feasible]);
showProgress(); fprintf('\n');
trials=struct2table(rmfield(records,{'violated','evaluationErrors','initialVariables','retryVariables','retryEvaluationErrors'}));
trials=addvars(trials,indices,'Before',1,'NewVariableNames','startIndex');
writetable(trials,fullfile(folder,'trials.csv'));
writeRetrySummary(trials,cfg.constraintTolerance,folder);
writetable(countLabels(trials.kneeLowerReason),fullfile(folder,'knee_torque_lower_reasons.csv'));
violations=vertcat(records.violated);
writetable(table(names(:),sum(violations,1)',...
 'VariableNames',{'constraint','trialsViolating'}),fullfile(folder,'constraints.csv'));
writetable(countLabels(string(trials.reason)),fullfile(folder,'final_reasons.csv'));
errors=vertcat(records.evaluationErrors);
writetable(countLabels(errors),fullfile(folder,'evaluation_errors.csv'));
save(fullfile(folder,'diagnostics.mat'),'records','indices','names','runFolder','cfg','ranges','starts','source');
fprintf('Feasible: %d/%d. Diagnostics saved in %s\n',nnz(trials.feasible),count,folder);
fprintf('Recovered: %d/%d restarted. Feasible after restart: %d/%d\n',...
 nnz(trials.retryFeasible),nnz(trials.retryAttempted),nnz(trials.feasible | trials.retryFeasible),count);
if any(trials.feasible)
 fprintf('Fastest feasible mean speed: %.6g m/s\n',max(trials.meanSpeed(trials.feasible)));
end

 function receiveProgress(isFeasible)
  completed=completed+1;
  feasible=feasible+isFeasible;
  if mod(completed,max(1,ceil(count/100)))==0, showProgress(); end
 end

 function showProgress()
  fraction=completed/count; ratio=feasible/max(1,completed);
  barWidth=20; doneBars=floor(barWidth*fraction); goodBars=floor(barWidth*ratio);
  line=sprintf('broad progress [%s%s] %3.0f%% | feasible [%s%s] %3.0f%% (%d/%d)',...
   repmat('=',1,doneBars),repmat(' ',1,barWidth-doneBars),100*fraction,...
   repmat('=',1,goodBars),repmat(' ',1,barWidth-goodBars),100*ratio,feasible,completed);
  padding=max(0,lineLength-numel(line));
  fprintf('%s%s%s',repmat(char(8),1,lineLength),line,repmat(' ',1,padding));
  lineLength=numel(line)+padding;
 end
end

function cfg=applyDiagnosticRanges(cfg,p,op,ranges)
keys={'vx0','thetaL','r0','stanceTime','duty'};
for i=1:numel(keys)
 values=ranges.(keys{i});
 validateattributes(values,{'numeric'},{'row','numel',3,'real','finite'});
 assert(values(1)<values(2) && values(3)>=values(1) && values(3)<=values(2),...
  '%s requires lower < upper and initial inside the range.',keys{i});
 cfg.lower(i)=values(1); cfg.upper(i)=values(2); cfg.initial(i)=values(3);
end
assert(all(cfg.lower([1 3 4 5])>0) && cfg.upper(5)<1,...
 'Speed, leg length, stance time and duty must be positive, and duty must be below 1.');
assert(cfg.initial(4)/cfg.initial(5)>=cfg.minGaitDuration,...
 'Initial stanceTime/duty must meet minGaitDuration.');
forceBounds=p.frictionCoefficient*p.m*p.g./(cfg.lower(5)*op.I(2:end-1));
cfg.lower(cfg.index.fx)=-forceBounds;
cfg.upper(cfg.index.fx)=forceBounds;
end

function record=solveTrial(start,cfg,p,tab,problem,options,retryOptions,names)
lastX=[]; lastResult=[]; errors=strings(0,1); clock=tic;
[x,~,flag,output]=fmincon(@objective,start,[],[],problem.Aeq,problem.beq,...
 problem.lb,problem.ub,@constraints,options);
final=evaluate(x);
violated=false(1,numel(names)); reason="feasible"; speed=NaN;
kneeMinimum=NaN; worstTime=NaN; worstTorque=NaN; worstRpm=NaN;
worstLower=NaN; worstExcess=NaN; belowAbsolute=false;
kneeLowerReason="evaluation_failed";
if ~final.success
 reason=string(final.errorIdentifier);
else
 speed=final.body.speed;
 kneeTorque=final.tau(:,2);
 kneeMinimum=min(kneeTorque);
 torqueTolerance=p.tauMax*cfg.constraintTolerance;
 belowAbsolute=kneeMinimum < -p.tauMax-torqueTolerance;
 [worstExcess,worstNode]=max(final.torqueLower(:,2)-kneeTorque);
 worstTime=final.body.t(worstNode);
 worstTorque=kneeTorque(worstNode);
 worstRpm=final.rpm(worstNode,2);
 worstLower=final.torqueLower(worstNode,2);
 kneeLowerReason="no_lower_violation";
 if worstExcess>torqueTolerance
  if worstTorque < -p.tauMax-torqueTolerance
   kneeLowerReason="below_absolute_limit_at_worst_point";
  elseif belowAbsolute
   kneeLowerReason="speed_limit_at_worst_point_absolute_limit_elsewhere";
  else
   kneeLowerReason="speed_limit_only";
  end
 end
 residuals=[final.constraintEnvelope;abs(final.equalityConstraints)];
 violated=residuals(:)'>cfg.constraintTolerance;
 if any(violated)
  [~,index]=max(residuals);
  reason=names(index);
 end
end
record=struct('feasible',final.success && final.maxViolation<=cfg.constraintTolerance,...
 'reason',reason,'maxViolation',final.maxViolation,'meanSpeed',speed,...
 'exitFlag',flag,'iterations',output.iterations,'functionEvaluations',output.funcCount,...
 'seconds',toc(clock),'kneeMinimumTorqueNm',kneeMinimum,...
 'kneeBelowAbsoluteLimit',belowAbsolute,'kneeWorstLowerTimeS',worstTime,...
 'kneeWorstLowerTorqueNm',worstTorque,'kneeWorstLowerRPM',worstRpm,...
 'kneeWorstLowerLimitNm',worstLower,'kneeWorstLowerExcessNm',worstExcess,...
 'kneeLowerReason',kneeLowerReason,'violated',violated,'evaluationErrors',errors);
record.initialVariables=x(:)';
record.retryAttempted=~record.feasible;
record.retryFeasible=false;
record.retryMaxViolation=NaN;
record.retryMeanSpeed=NaN;
record.retryExitFlag=NaN;
record.retryFunctionEvaluations=0;
record.retrySeconds=0;
record.retryError="";
record.retryVariables=[];
record.retryEvaluationErrors=strings(0,1);
if record.retryAttempted
 retryClock=tic;
 errors=strings(0,1);
 [retryX,~,retryFlag,retryOutput]=fmincon(@objective,x,[],[],problem.Aeq,problem.beq,...
  problem.lb,problem.ub,@constraints,retryOptions);
 retryFinal=evaluate(retryX);
 record.retryVariables=retryX(:)';
 record.retryFeasible=retryFinal.success && retryFinal.maxViolation<=cfg.constraintTolerance;
 record.retryMaxViolation=retryFinal.maxViolation;
 if retryFinal.success
  record.retryMeanSpeed=retryFinal.body.speed;
 else
  record.retryError=string(retryFinal.errorIdentifier);
 end
 record.retryExitFlag=retryFlag;
 record.retryFunctionEvaluations=retryOutput.funcCount;
 record.retrySeconds=toc(retryClock);
 record.retryEvaluationErrors=errors;
end

 function value=objective(x)
  result=evaluate(x); value=result.objective;
 end
 function [c,ceq]=constraints(x)
  result=evaluate(x); c=result.constraintEnvelope; ceq=[];
 end
 function result=evaluate(x)
  if isequal(x,lastX), result=lastResult; return; end
  try
   a=cfg.lower+x.*(cfg.upper-cfg.lower);
   result=sim_cycle_stage1_point_mass(a,p,tab,cfg,cfg.nodes);
   if result.body.distance<=0 || ~isfinite(result.objective)
    error('EFLM:Distance','Invalid displacement.');
   end
  catch failure
   if ~startsWith(failure.identifier,'EFLM:'), rethrow(failure); end
   errors(end+1,1)=string(failure.identifier);
   result=struct('success',false,'objective',cfg.penalty+sum(x.^2),...
    'constraintEnvelope',ones(numel(names)-2,1),'maxViolation',Inf,...
    'errorIdentifier',failure.identifier);
  end
  lastX=x; lastResult=result;
 end
end

function writeRetrySummary(trials,tolerance,folder)
retry=trials(trials.retryAttempted,:);
edges=[0,2,5,10,25,50,100,500,Inf];
labels=strings(numel(edges),1);
attempted=zeros(size(labels)); recovered=attempted; seconds=attempted; evaluations=attempted;
ratio=retry.maxViolation/tolerance;
for i=1:numel(edges)
 if i<numel(edges)
  selected=ratio>edges(i) & ratio<=edges(i+1) & isfinite(ratio);
  labels(i)=sprintf('(%.0f, %.0f]',edges(i),edges(i+1));
 else
  selected=~isfinite(ratio);
  labels(i)="initial_evaluation_failed";
 end
 attempted(i)=nnz(selected);
 recovered(i)=nnz(retry.retryFeasible(selected));
 seconds(i)=sum(retry.retrySeconds(selected));
 evaluations(i)=sum(retry.retryFunctionEvaluations(selected));
end
summary=table(labels,attempted,recovered,recovered./attempted,seconds,evaluations,...
 'VariableNames',{'initialViolationOverTolerance','attempted','recovered','recoveryRate',...
 'workerSeconds','functionEvaluations'});
writetable(summary,fullfile(folder,'retry_by_violation.csv'));
end

function names=constraintNames(cfg)
n=cfg.controlCount-2;
names=["hip_torque_upper","knee_torque_upper","hip_torque_lower","knee_torque_lower",...
 "hip_angle_upper","knee_angle_upper","hip_angle_lower","knee_angle_lower",...
 "spring_upper","spring_lower","hip_speed","knee_speed","stance_height"];
if cfg.constraintChannelCount==14
 names=[names,"toe_angle_from_up"];
else
 names=[names,"toe_angle_lower","toe_angle_upper"];
end
names=[names,...
 "friction_positive_"+string(1:n),"friction_negative_"+string(1:n),...
 "positive_distance","minimum_period","flight_height","initial_vertical_velocity",...
 "horizontal_impulse","vertical_control_sum"];
end

function counts=countLabels(labels)
[labelsUnique,~,index]=unique(labels);
counts=table(labelsUnique(:),accumarray(index(:),ones(numel(index),1),[numel(labelsUnique),1]),...
 'VariableNames',{'reason','count'});
counts=sortrows(counts,'count','descend');
end
