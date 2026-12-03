function x=balance_grf_within_bounds(trial,lower,upper,weights,target)
% Move all controls by the same fraction of their remaining room.
if weights*lower'>target+1e-10 || weights*upper'<target-1e-10
 error('EFLM:StartGeneration','Inconsistent equality and box bounds.');
end
residual=weights*trial'-target;
x=trial;
if residual==0, return; end
if residual>0, limit=lower; else, limit=upper; end
limitResidual=weights*limit'-target;
if residual==limitResidual, return; end % Degenerate box within feasibility tolerance.
fraction=min(1,residual/(residual-limitResidual));
x=(1-fraction)*trial+fraction*limit;
end
