function [winner,out,solutions,records]=run_recovered_grf_starts(problem,points,cfg,queue)
count=size(points,1); records=cell(count,1);
workers=0; if cfg.useParallel, workers=cfg.parallelWorkers; end
parfor (i=1:count,workers)
 local=problem; local.x0=points(i,:);
 record=solve_recovered_grf_start(local,cfg); records{i}=record;
 if ~isempty(queue), send(queue,[double(record.feasible),record.X]); end
end
ok=cellfun(@(r)r.feasible,records);
out=struct('localSolverTotal',count,'localSolverSuccess',sum(ok));
solutions=struct('X',{},'Fval',{}); winner=[];
for i=find(ok(:))'
 solutions(end+1)=struct('X',records{i}.X,'Fval',records{i}.Fval); %#ok<AGROW>
end
if ~isempty(solutions)
 [~,best]=min([solutions.Fval]); winner=solutions(best).X;
end
end
