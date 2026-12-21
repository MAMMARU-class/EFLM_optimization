function compare_recovery_current(modes,count)
if nargin<1, modes=1:3; end
if nargin<2, count=20; end
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
folder=fullfile(root,'_logs','stage1_point_mass_rigid_adaptive_swing','20261219_004724_475');
s=load(fullfile(folder,'settings.mat')); cfg=s.cfg; p=s.p;
cfg.flightEndpointsOnly=true; cfg.startRecoveryIterations=20;
f=dir(fullfile(folder,'checkpoints','broad_points_*.mat'));
s=load(fullfile(f(1).folder,f(1).name)); starts=s.points;
lo=cfg.lower; width=cfg.upper-lo; n=numel(lo);
op=spline_operators(cfg.controlCount,1); A=zeros(2,n);
A(1,cfg.index.fx)=op.I(2:end-1)/(p.m*p.g); A(2,cfg.index.fz)=1;
opts=optimoptions('fmincon','Algorithm',cfg.algorithm,'Display','off',...
 'MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,...
 'ConstraintTolerance',cfg.constraintTolerance,'StepTolerance',cfg.stepTolerance,'FiniteDifferenceStepSize',1e-6);
records={};
for mode=modes
 cfg.springEnabled=ismember(mode,[1,5]); tab=build_exact_geometry_cache(p,cfg.springEnabled);
 for trial=1:min(count,size(starts,1))
  last=[]; cached=[]; timer=tic;
  lb=zeros(1,n); ub=ones(1,n);
  lb(5)=(max(cfg.swingLower,.8*cfg.swingReference)-lo(5))/width(5);
  ub(5)=((cfg.swingReference+cfg.swingUpper)/2-lo(5))/width(5);
  problem=createOptimProblem('fmincon','x0',starts(trial,:),'objective',@objective,...
   'nonlcon',@constraints,'Aeq',A.*width,'beq',[0;1]-A*lo','lb',lb,'ub',ub,'options',opts);
  recovery=[];
  if mode==4
   cfg.startTorqueScreen=false;
   stream=RandStream('mt19937ar','Seed',cfg.seed+trial);
   generation=tic;
   problem.x0=grf_start_points(stream,1,cfg,problem,true,false,[]);
   fprintf('generation trial %d elapsed %.3f s\n',trial,toc(generation));
  end
  if mode>=3
   recovered=solve_recovered_grf_start(problem,cfg);
   x=recovered.X; flag=recovered.exitflag; out.funcCount=recovered.evaluations;
   recovery=recovered.recovery;
  else
   [x,~,flag,out]=fmincon(problem);
  end
  r=evaluate(x);
  if isfield(r,'constraintChannels'), channel=max(r.constraintChannels,[],1); else, channel=r.constraintEnvelope; end
  [worst,index]=max(channel);
  record=struct('mode',mode,'trial',trial,'violation',r.maxViolation,'worstChannel',index,...
   'worst',worst,'elapsed',toc(timer),'flag',flag,'evaluations',out.funcCount,'recovery',recovery,'x',x);
  records{end+1}=record;
  fprintf('mode %d trial %d violation %.6g channel %d elapsed %.2f flag %d\n',mode,trial,r.maxViolation,index,record.elapsed,flag);
  save(fullfile(fileparts(mfilename('fullpath')),sprintf('comparison_modes_%s.mat',sprintf('%d',modes))),'records','cfg','p');
 end
end
 function r=evaluate(x)
  x=x(:)'; if isequal(last,x), r=cached; return; end
  try
   r=sim_cycle_stage1_point_mass(lo+x.*width,p,tab,cfg,cfg.nodes);
  catch failure
   if ~startsWith(failure.identifier,'EFLM:'), rethrow(failure); end
   r=struct('success',false,'objective',cfg.penalty+sum(x.^2),'maxViolation',Inf,...
    'constraintEnvelope',ones(cfg.constraintChannelCount+cfg.shapeConstraintCount+4,1));
  end
  last=x; cached=r;
 end
 function f=objective(x), r=evaluate(x); f=r.objective; end
 function [c,e]=constraints(x), r=evaluate(x); c=r.constraintEnvelope; e=[]; end
end
