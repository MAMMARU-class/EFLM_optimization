function diagnose_spring_same_starts
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
folder=fullfile(root,'_logs','stage1_point_mass_rigid_adaptive_swing','20261217_173706_491');
saved=load(fullfile(folder,'settings.mat')); cfg=saved.cfg; p=saved.p; cfg.flightEndpointsOnly=true;
cfg.springEnabled=true; tab=build_exact_geometry_cache(p,true); op=spline_operators(cfg.controlCount,1);
lo=cfg.lower; width=cfg.upper-lo; nv=numel(lo);
A=zeros(2,nv); A(1,cfg.index.fx)=op.I(2:end-1)/(p.m*p.g); A(2,cfg.index.fz)=1;
Aeq=A.*width; beq=[0;1]-A*lo';
s=load(fullfile(folder,'checkpoints','broad_points_00001.mat')); starts=s.points;
names={'tauUpperH','tauUpperK','tauLowerH','tauLowerK','angleUpperH','angleUpperK','angleLowerH','angleLowerK','springUpper','springLower','rpmH','rpmK','height','toeAngle'};
options=optimoptions('fmincon','Algorithm',cfg.algorithm,'Display','off','MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,'ConstraintTolerance',cfg.constraintTolerance,'StepTolerance',cfg.stepTolerance,'FiniteDifferenceStepSize',1e-6);
lb=zeros(1,nv); ub=ones(1,nv); lb(5)=(max(cfg.swingLower,.8*cfg.swingReference)-lo(5))/width(5); ub(5)=((cfg.swingReference+cfg.swingUpper)/2-lo(5))/width(5);
records=cell(20,1);
for i=1:min(20,size(starts,1))
 errors=strings(0,1); lastX=[]; lastR=[]; t=tic;
 [x,~,flag,out]=fmincon(@objective,starts(i,:),[],[],Aeq,beq,lb,ub,@constraints,options);
 r=evaluate(x); fprintf('TRIAL %d flag=%d evaluations=%d elapsed=%.3g violation=%.9g errors=%d\n',i,flag,out.funcCount,toc(t),r.maxViolation,numel(errors));
 if r.success
  v=max(r.constraintChannels,[],1); for j=find(v>cfg.constraintTolerance),fprintf('  %s %.9g\n',names{j},v(j));end
 end
 records{i}=struct('x',x,'flag',flag,'output',out,'result',r,'errors',errors);
 save(fullfile(fileparts(mfilename('fullpath')),'diagnostics_spring.mat'),'records','cfg','p');
end
 function r=evaluate(x)
 if isequal(lastX,x),r=lastR;return;end
 try
 r=sim_cycle_stage1_point_mass(lo+x.*width,p,tab,cfg,cfg.nodes);
 catch e
 errors(end+1)=string(e.identifier);
 r=struct('success',false,'objective',cfg.penalty+sum(x.^2),'maxViolation',Inf,'constraintEnvelope',ones(36,1));
 end
 lastX=x;lastR=r;
 end
 function f=objective(x),r=evaluate(x);f=r.objective;end
 function [c,e]=constraints(x),r=evaluate(x);c=r.constraintEnvelope;e=[];end
end