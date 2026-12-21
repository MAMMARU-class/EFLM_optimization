root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'),fileparts(mfilename('fullpath')));
% Reuse the current entry-point defaults without starting optimization.
source=fileread(fullfile(root,'run_stage1_optimization.m'));
first=strfind(source,'    overrides=struct;'); last=strfind(source,'    for name=fieldnames(requested)');
eval(source(first(1):last(1)-1));
overrides=rmfield(overrides,'resumeFolder'); [cfg,p]=grf_optimization_settings(overrides);
t=tic; cfg.toeAngleStartTable=build_toe_angle_start_table(p,cfg.springEnabled); tableSeconds=toc(t);
lo=cfg.lower; width=cfg.upper-lo;
problem=struct('lb',zeros(size(lo)),'ub',ones(size(lo)),'x0',(cfg.initial-lo)./width);
problem.lb(5)=(max(cfg.swingLower,.8*cfg.swingReference)-lo(5))/width(5);
problem.ub(5)=(cfg.swingReference+(cfg.swingUpper-cfg.swingReference)/2-lo(5))/width(5);
profile on;
[points,diagnostic]=timed_grf_start_points(RandStream('mt19937ar','Seed',cfg.seed),5,cfg,problem,true,false,[]);
profile off; stats=profile('info');
save(fullfile(fileparts(mfilename('fullpath')),'timing.mat'),'diagnostic','stats','points','cfg','tableSeconds');
fprintf('TABLE %.6g s\n',tableSeconds); disp(diagnostic);
[~,order]=sort([stats.FunctionTable.TotalTime],'descend');
for k=order(1:min(15,numel(order))), f=stats.FunctionTable(k); fprintf('%s calls=%d selfSeconds=%.6g\n',f.FunctionName,f.NumCalls,f.TotalTime); end