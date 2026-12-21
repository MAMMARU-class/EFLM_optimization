function validate_recovered_driver
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
s=load(fullfile(root,'_test','rigid_failure','comparison_current.mat'));
cfg=s.cfg; p=s.p; cfg.springEnabled=false; cfg.useParallel=true; cfg.parallelWorkers=2;
tab=build_exact_geometry_cache(p,false); cfg.startRecoveryIterations=20;
lo=cfg.lower; width=cfg.upper-lo; n=numel(lo); op=spline_operators(cfg.controlCount,1);
A=zeros(2,n); A(1,cfg.index.fx)=op.I(2:end-1)/(p.m*p.g); A(2,cfg.index.fz)=1;
folder=fullfile(root,'_logs','stage1_point_mass_rigid_adaptive_swing','20261219_004724_475');
z=load(fullfile(folder,'checkpoints','broad_points_00001.mat'));
lb=zeros(1,n); ub=ones(1,n);
lb(5)=(max(cfg.swingLower,.8*cfg.swingReference)-lo(5))/width(5);
ub(5)=((cfg.swingReference+cfg.swingUpper)/2-lo(5))/width(5);
opts=optimoptions('fmincon','Algorithm',cfg.algorithm,'Display','off',...
 'MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,...
 'ConstraintTolerance',cfg.constraintTolerance,'StepTolerance',cfg.stepTolerance,'FiniteDifferenceStepSize',1e-6);
problem=createOptimProblem('fmincon','x0',z.points(1,:),'objective',@objective,...
 'nonlcon',@constraints,'Aeq',A.*width,'beq',[0;1]-A*lo','lb',lb,'ub',ub,'options',opts);
prepare_optimization_pool(cfg); q=parallel.pool.DataQueue;
afterEach(q,@(message)fprintf('completed feasible %d\n',message(1)));
[winner,out,solutions,records]=run_recovered_grf_starts(problem,z.points(1:2,:),cfg,q);
assert(out.localSolverTotal==2 && out.localSolverSuccess==2 && numel(solutions)==2 && ~isempty(winner));
save(fullfile(root,'_test','rigid_failure','driver_validation.mat'),'out','records');
fprintf('Parallel recovery driver passed: %d/%d\n',out.localSolverSuccess,out.localSolverTotal);
for mode=1:3
 rows=s.records(cellfun(@(r)r.mode==mode,s.records));
 fprintf('SUMMARY mode %d count %d feasible %d meanSeconds %.5g budgetStops %d\n',mode,numel(rows),...
 sum(cellfun(@(r)r.violation<=cfg.constraintTolerance,rows)),mean(cellfun(@(r)r.elapsed,rows)),...
 sum(cellfun(@(r)r.flag==0,rows)));
end
for i=1:2
 r=sim_cycle_stage1_point_mass(lo+records{i}.X.*width,p,tab,cfg,1201);
 fprintf('DENSE %d violation %.8g speed %.8g cot %.8g\n',i,r.maxViolation,r.body.speed,r.cot);
end
 function r=evaluate(x)
  x=x(:)';
  try, r=sim_cycle_stage1_point_mass(lo+x.*width,p,tab,cfg,cfg.nodes);
  catch failure
   if ~startsWith(failure.identifier,'EFLM:'), rethrow(failure); end
   r=struct('objective',cfg.penalty+sum(x.^2),'constraintEnvelope',ones(cfg.constraintChannelCount+cfg.shapeConstraintCount+4,1));
  end
 end
 function value=objective(x), r=evaluate(x); value=r.objective; end
 function [c,e]=constraints(x), r=evaluate(x); c=r.constraintEnvelope; e=[]; end
end
