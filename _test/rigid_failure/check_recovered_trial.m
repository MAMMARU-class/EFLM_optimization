function check_recovered_trial
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
folder=fullfile(root,'_logs','stage1_point_mass_rigid_adaptive_swing','20261217_192646_108');
saved=load(fullfile(folder,'settings.mat')); cfg=saved.cfg; p=saved.p; cfg.flightEndpointsOnly=true;
tab=build_exact_geometry_cache(p,false);op=spline_operators(cfg.controlCount,1);
lo=cfg.lower;width=cfg.upper-lo;nv=numel(lo);
A=zeros(2,nv);A(1,cfg.index.fx)=op.I(2:end-1)/(p.m*p.g);A(2,cfg.index.fz)=1;
Aeq=A.*width;beq=[0;1]-A*lo';
s=load(fullfile(folder,'checkpoints','broad_points_00001.mat'));
lb=zeros(1,nv);ub=ones(1,nv);
lb(5)=(max(cfg.swingLower,.8*cfg.swingReference)-lo(5))/width(5);
ub(5)=((cfg.swingReference+cfg.swingUpper)/2-lo(5))/width(5);
opts=optimoptions('fmincon','Algorithm',cfg.algorithm,'Display','off','MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,'ConstraintTolerance',cfg.constraintTolerance,'StepTolerance',cfg.stepTolerance,'FiniteDifferenceStepSize',1e-6);
x=s.points(19,:);
for pass=1:2
 if pass==2,opts=optimoptions(opts,'MaxIterations',3*cfg.maxIterations,'MaxFunctionEvaluations',3*cfg.maxEvaluations);end
 [x,~,flag]=fmincon(@obj,x,[],[],Aeq,beq,lb,ub,@con,opts);
 r=sim_cycle_stage1_point_mass(lo+x.*width,p,tab,cfg,cfg.nodes);
 fprintf('pass=%d flag=%d broadViolation=%.12g\n',pass,flag,r.maxViolation);
end
r=sim_cycle_stage1_point_mass(lo+x.*width,p,tab,cfg,cfg.finalNodes);
fprintf('finalNodes=%d finalViolation=%.12g speed=%.9g\n',cfg.finalNodes,r.maxViolation,r.body.speed);
function f=obj(x)
 try,r=sim_cycle_stage1_point_mass(lo+x.*width,p,tab,cfg,cfg.nodes);f=r.objective;
 catch,f=cfg.penalty+sum(x.^2);end
end
function [c,e]=con(x)
 try,r=sim_cycle_stage1_point_mass(lo+x.*width,p,tab,cfg,cfg.nodes);c=r.constraintEnvelope;
 catch,c=ones(36,1);end
 e=[];
end
end
