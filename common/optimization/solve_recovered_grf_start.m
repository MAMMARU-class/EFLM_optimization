function record=solve_recovered_grf_start(problem,cfg)
% Preserve feasible recovery/iteration points even if the final SQP point fails.
timer=tic; [seed,recovery]=recover_grf_start(problem,cfg);
best=[]; bestCost=Inf; consider(seed);
problem.x0=seed;
problem.options=optimoptions(problem.options,'OutputFcn',@track,'UseParallel',false);
[terminal,~,flag,out]=fmincon(problem);
terminalViolation=violation(terminal); consider(terminal);
if isempty(best), selected=terminal; else, selected=best; end
record=struct('X',selected(:)','Fval',problem.objective(selected),...
 'feasible',~isempty(best),'terminalViolation',terminalViolation,...
 'selectedViolation',violation(selected),'exitflag',flag,'iterations',out.iterations,...
 'evaluations',out.funcCount,'recovery',recovery,'elapsed',toc(timer));
 function v=violation(x)
  [c,e]=problem.nonlcon(x(:)');
  v=max([0;c(:);abs(e(:));abs(problem.Aeq*x(:)-problem.beq(:));...
   problem.lb(:)-x(:);x(:)-problem.ub(:)]);
  if isfield(problem,'Aineq') && ~isempty(problem.Aineq)
   v=max(v,max(problem.Aineq*x(:)-problem.bineq(:)));
  end
 end
 function consider(x)
  if violation(x)>cfg.constraintTolerance, return; end
  cost=problem.objective(x(:)');
  if isfinite(cost) && cost<bestCost, best=x(:)'; bestCost=cost; end
 end
 function stop=track(x,~,~), stop=false; consider(x); end
end
