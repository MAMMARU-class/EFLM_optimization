function [result,folder]=run_stage4_optimization(sourceFolder,maxIterations)
% Recover multibody feasibility before optimizing gait performance.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(sourceFolder)
 sourceFolder=fullfile(root,'_logs','stage1_point_mass','20261122_170947_000');
end
if nargin<2, maxIterations=50; end
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'),fullfile(root,'stage4_1_multi_body_stance'));
saved=load(fullfile(sourceFolder,'result.mat'),'result'); seed=saved.result;
p=robot_parameters('multi_body_merged_spring'); cfg=seed.settings;
assert(cfg.layoutVersion==4 && seed.valid,'A feasible layout-4 seed is required.');
cfg.objectiveKind='speed_cot_tradeoff'; cfg.targetSpeed=6; cfg.targetCoT=.5;
cfg.w1=5; cfg.w2=1;
folder=fullfile(root,'_logs','stage4_multi_body_stance',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
x0=seed.bestVariables; lo=cfg.lower; width=cfg.upper-lo;
x0(cfg.index.fx)=x0(cfg.index.fx)*(p.m/seed.parameters.m);
y0=min(1,max(0,(x0-lo)./width));
basis=spline_operators(cfg.controlCount,1);
A=zeros(2,numel(lo)); A(1,cfg.index.fx)=basis.I(2:end-1)/(p.m*p.g);
A(2,cfg.index.fz)=1;
Aeq=A.*width; beq=[0;1]-A*lo';
last=[]; cached=[];
tol=1e-5;
options=optimoptions('fmincon','Algorithm','sqp','Display','iter','MaxIterations',maxIterations,...
 'MaxFunctionEvaluations',3000,'ConstraintTolerance',tol,'FiniteDifferenceStepSize',1e-5);
initial=evaluate(y0);
save(fullfile(folder,'initial.mat'),'initial','p','cfg','x0','y0');
[y,~,flag,output]=fmincon(@recoveryCost,y0,[],[],Aeq,beq,zeros(size(lo)),ones(size(lo)),@gaitConstraints,options);
recovered=verify(y);
recovery=struct('exitflag',flag,'output',output,'final',recovered);
save(fullfile(folder,'recovery.mat'),'recovery','y');
final=recovered; performance=[];
if isFeasible(recovered)
 [candidate,~,flag,output]=fmincon(@performanceCost,y,[],[],Aeq,beq,zeros(size(lo)),ones(size(lo)),@allConstraints,options);
 checked=verify(candidate);
 performance=struct('exitflag',flag,'output',output,'final',checked);
 if isFeasible(checked) && checked.objective<=final.objective
  y=candidate; final=checked;
 end
end
result=struct('bestVariables',lo+y.*width,'initial',initial,'final',final,'recovery',recovery,...
 'performance',performance,'parameters',p,'settings',cfg,'sourceFolder',sourceFolder,...
 'valid',isFeasible(final),'cost',final.objective,'exitflag',flag,'output',output);
save(fullfile(folder,'result.mat'),'result');
fid=fopen(fullfile(folder,'report.txt'),'w'); guard=onCleanup(@()fclose(fid));
fprintf(fid,'Stage4 multibody stance\nSource: %s\nValid: %d\nRecovery exit flag: %d\nPerformance attempted: %d\n',...
 char(sourceFolder),result.valid,recovery.exitflag,~isempty(performance));
if ~isempty(performance), fprintf(fid,'Performance exit flag: %d\n',performance.exitflag); end
fprintf(fid,'Initial maximum violation: %.9g\nFinal maximum violation: %.9g\nCost: %.9g\n%s\n',...
 initial.maxViolation,final.maxViolation,result.cost,final.error);
for i=1:numel(final.c)
 fprintf(fid,'%s: initial %.9g, final %.9g\n',final.constraintNames{i},initial.c(i),final.c(i));
end
 function r=evaluate(y)
  if isequal(last,y), r=cached; return; end
  r=sim_cycle_stage4(lo+y.*width,p,cfg,seed.final.angles(1,:)); last=y; cached=r;
 end
 function r=verify(y)
  r=sim_cycle_stage4(lo+y.*width,p,cfg,seed.final.angles(1,:),max(61,cfg.finalNodes));
  c=gaitConstraints(y);
  r.maxViolation=max([r.maxViolation;c;abs(Aeq*y(:)-beq)]);
 end
 function yes=isFeasible(r)
  yes=r.completed && r.maxViolation<=tol && isfinite(r.objective);
 end
 function value=recoveryCost(y)
  r=evaluate(y);
  violation=[max(r.c,0);r.ceq];
  % Compress extreme dynamics errors while preserving each violation's direction.
  value=sum(log1p(abs(violation)).^2);
 end
 function value=performanceCost(y)
  r=evaluate(y); value=r.objective;
  if ~isfinite(value), value=100+recoveryCost(y); end
 end
 function [c,e]=gaitConstraints(y)
  b=prescribed_grf_motion(lo+y.*width,p,3,cfg);
  c=[b.horizontalGRF.shapeConstraints(:);cfg.minGaitDuration/b.T-1]; e=[];
 end
 function [c,e]=allConstraints(y)
  r=evaluate(y); c=[gaitConstraints(y);r.c]; e=r.ceq;
 end
end
