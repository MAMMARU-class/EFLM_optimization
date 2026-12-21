function [x,record]=recover_grf_start(problem,cfg)
% Recover a start without changing its physical bounds or final constraints.
x=problem.x0; timer=tic;
[c,e]=problem.nonlcon(x); initial=max([0;c(:);abs(e(:))]);
record=struct('before',initial,'after',initial,'elapsed',0);
if initial<=cfg.constraintTolerance, return; end
ls=optimoptions('lsqnonlin','Display','off','UseParallel',false,...
 'MaxIterations',cfg.startRecoveryIterations,'MaxFunctionEvaluations',cfg.maxEvaluations);
candidate=lsqnonlin(@residual,x,problem.lb,problem.ub,ls);
if violation(candidate)<violation(x), x=candidate; end
opts=optimoptions(problem.options,'OutputFcn',[],'UseParallel',false,...
 'MaxIterations',cfg.startRecoveryIterations,'Display','off');
A=[]; b=[];
if isfield(problem,'Aineq') && ~isempty(problem.Aineq)
 A=[problem.Aineq,zeros(size(problem.Aineq,1),1)]; b=problem.bineq;
end
[z,~,flag]=fmincon(@(z)z(end),[x(:);violation(x)],A,b,...
 [problem.Aeq,zeros(size(problem.Aeq,1),1)],problem.beq,...
 [problem.lb(:);0],[problem.ub(:);Inf],@relaxed,opts);
candidate=reshape(z(1:end-1),size(x));
if violation(candidate)<violation(x), x=candidate; end
record.after=violation(x); record.elapsed=toc(timer); record.exitflag=flag;
 function v=violation(y)
  [ci,eq]=problem.nonlcon(y(:)');
  v=max([0;ci(:);abs(eq(:));abs(problem.Aeq*y(:)-problem.beq(:))]);
 end
 function r=residual(y)
  [ci,eq]=problem.nonlcon(y(:)');
  r=[max(0,ci(:));eq(:);problem.Aeq*y(:)-problem.beq(:)];
  if isfield(problem,'Aineq') && ~isempty(problem.Aineq)
   r=[r;max(0,problem.Aineq*y(:)-problem.bineq(:))];
  end
 end
 function [ci,eq]=relaxed(z)
  [ci,eq]=problem.nonlcon(z(1:end-1)');
  ci=[ci(:);eq(:);-eq(:)]-z(end); eq=[];
 end
end
