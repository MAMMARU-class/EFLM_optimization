function cfg=prepare_optional_optimization_pool(cfg,label)
% Later pipeline stages can continue without a process pool.
if nargin<2, label='MultiStart'; end
try
 prepare_optimization_pool(cfg,label);
catch failure
 cfg.useParallel=false;
 fprintf('%s | parallel unavailable; continuing serially (%s).\n',label,failure.message);
end
end
