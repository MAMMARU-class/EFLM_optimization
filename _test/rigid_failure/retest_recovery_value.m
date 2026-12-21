function retest_recovery_value
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
folder=fullfile(root,'_logs','stage1_point_mass_rigid_adaptive_swing','20261217_192646_108');
saved=load(fullfile(folder,'settings.mat')); cfg=saved.cfg; p=saved.p; cfg.flightEndpointsOnly=true;
tab=build_exact_geometry_cache(p,false); op=spline_operators(cfg.controlCount,1);
lo=cfg.lower; width=cfg.upper-lo; nv=numel(lo);
A=zeros(2,nv); A(1,cfg.index.fx)=op.I(2:end-1)/(p.m*p.g); A(2,cfg.index.fz)=1;
Aeq=A.*width; beq=[0;1]-A*lo';
s=load(fullfile(folder,'checkpoints','broad_points_00001.mat')); starts=s.points;
count=min(60,size(starts,1));
lb=zeros(1,nv); ub=ones(1,nv);
lb(5)=(max(cfg.swingLower,.8*cfg.swingReference)-lo(5))/width(5);
ub(5)=((cfg.swingReference+cfg.swingUpper)/2-lo(5))/width(5);
opts=optimoptions('fmincon','Algorithm',cfg.algorithm,'Display','off','MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,'ConstraintTolerance',cfg.constraintTolerance,'StepTolerance',cfg.stepTolerance,'FiniteDifferenceStepSize',1e-6);
extended=optimoptions(opts,'MaxIterations',3*cfg.maxIterations,'MaxFunctionEvaluations',3*cfg.maxEvaluations);
initial=nan(count,1); after=nan(count,1); flags=zeros(count,1); elapsed=zeros(count,1); xFinal=cell(count,1); xRecovery=cell(count,1); errorCounts=zeros(count,1);
for i=1:count
 lastX=[];lastR=[]; errors=0;t=tic;
 [x,~,flags(i)]=fmincon(@objective,starts(i,:),[],[],Aeq,beq,lb,ub,@constraints,opts);
 r=evaluate(x);initial(i)=r.maxViolation;elapsed(i)=toc(t);xFinal{i}=x;errorCounts(i)=errors;
 if mod(i,10)==0, fprintf('replayed %d/%d; feasible %d; elapsed %.1f s\n',i,count,sum(initial(1:i)<=cfg.constraintTolerance),sum(elapsed(1:i)));end
end
finite=find(isfinite(initial) & initial>cfg.constraintTolerance);[~,order]=sort(initial(finite)); chosen=finite(order(1:min(10,numel(order))));
for j=1:numel(chosen)
 i=chosen(j);lastX=[];lastR=[];errors=0;t=tic;
 [x,~,flag]=fmincon(@objective,xFinal{i},[],[],Aeq,beq,lb,ub,@constraints,extended);
 r=evaluate(x);after(i)=r.maxViolation;xRecovery{i}=x;
 fprintf('recovery %d/%d trial=%d before=%.9g after=%.9g flag=%d elapsed=%.2f s\n',j,numel(chosen),i,initial(i),after(i),flag,toc(t));
end
save(fullfile(fileparts(mfilename('fullpath')),'recovery_value.mat'),'initial','after','flags','elapsed','chosen','errorCounts','cfg','xRecovery');
fprintf('summary count=%d finite=%d feasible=%d <=1e-3=%d <=1e-2=%d <=0.1=%d extendedFeasible=%d\n',count,sum(isfinite(initial)),sum(initial<=cfg.constraintTolerance),sum(initial<=1e-3),sum(initial<=1e-2),sum(initial<=.1),sum(after(chosen)<=cfg.constraintTolerance));
 function r=evaluate(x)
  if isequal(lastX,x),r=lastR;return;end
  try,r=sim_cycle_stage1_point_mass(lo+x.*width,p,tab,cfg,cfg.nodes);
  catch,errors=errors+1;r=struct('success',false,'objective',cfg.penalty+sum(x.^2),'maxViolation',Inf,'constraintEnvelope',ones(36,1));end
  lastX=x;lastR=r;
 end
 function f=objective(x),r=evaluate(x);f=r.objective;end
 function [c,e]=constraints(x),r=evaluate(x);c=r.constraintEnvelope;e=[];end
end
