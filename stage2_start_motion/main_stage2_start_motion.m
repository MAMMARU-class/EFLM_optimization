function [result,folder]=main_stage2_start_motion(overrides,root)
validateattributes(overrides,{'struct'},{'scalar'});
if isfield(overrides,'resumeFolder') && ~isempty(overrides.resumeFolder)
 allowed={'resumeFolder','finishBroadEarly','broadStarts','localStarts'};
 assert(all(ismember(fieldnames(overrides),allowed)),...
  'Only resumeFolder, finishBroadEarly, broadStarts and localStarts are accepted when resuming.');
 folder=char(overrides.resumeFolder); s=load(fullfile(folder,'settings.mat'),'cfg','p'); cfg=s.cfg; p=s.p;
 if isfield(overrides,'finishBroadEarly')
  validateattributes(overrides.finishBroadEarly,{'logical','numeric'},{'scalar'});
  cfg.finishBroadEarly=logical(overrides.finishBroadEarly);
 end
 if isfield(overrides,'broadStarts')
  validateattributes(overrides.broadStarts,{'numeric'},{'scalar','integer','positive'});
  cfg.requestedBroadStarts=overrides.broadStarts;
 end
 if isfield(overrides,'localStarts')
  validateattributes(overrides.localStarts,{'numeric'},{'scalar','integer','positive'});
  cfg.requestedLocalStarts=overrides.localStarts;
 end
else
 if isfield(overrides,'resumeFolder'), overrides=rmfield(overrides,'resumeFolder'); end
 if isfield(overrides,'finishBroadEarly'), overrides=rmfield(overrides,'finishBroadEarly'); end
 [cfg,p]=start_motion_settings(overrides,root);
 folder=fullfile(root,'_logs','stage2_start_motion',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
 mkdir(folder); save(fullfile(folder,'settings.mat'),'cfg','p');
 for source={'common','stage1_point_mass','stage2_start_motion'}
  copyfile(fullfile(root,source{1}),fullfile(folder,'source',source{1}));
 end
 copyfile(fullfile(root,'run_stage2_start_motion.m'),fullfile(folder,'source','run_stage2_start_motion.m'));
end
fprintf('Run folder: %s\n',folder); result=[];
if isfield(cfg,'jumpCount')
 result=run_start_jump_sequence(p,cfg,folder); return;
end
try
 tab=build_exact_geometry_cache(p);
 initialStatic=initial_start_equilibrium(p,tab,cfg);
 save(fullfile(folder,'initial_static.mat'),'initialStatic');
 if cfg.stanceTime(2)/cfg.duty(1)<cfg.minimumNecessaryTime
  error('EFLM:InfeasibleTiming',...
   'Time bounds cannot supply the target impulse: T <= %.6g s, but friction requires T >= %.6g s. Change stanceTime/duty.',...
   cfg.stanceTime(2)/cfg.duty(1),cfg.minimumNecessaryTime);
 end
 prepare_optimization_pool(cfg);
 guard=onCleanup(@()optimization_warning_mode('restore',cfg)); %#ok<NASGU>
 optimization_warning_mode('disable',cfg);
 result=optimize_start_motion(p,tab,cfg,folder);
 save(fullfile(folder,'result.mat'),'result','-v7');
 export=result; export.final.body=rmfield(export.final.body,{'horizontalGRF','verticalGRF'});
 save_run_outputs(export,folder);
 for axis={'x','z'}
  c=result.final.body.grf.(['c' axis{1}]);
  writetable(table((0:numel(c)-1)',c,'VariableNames',{'controlIndex','forceN'}),...
   fullfile(folder,['grf_' axis{1} '_controls.csv']));
 end
 fid=fopen(fullfile(folder,'report.txt'),'w'); clean=onCleanup(@()fclose(fid)); %#ok<NASGU>
 fprintf(fid,'One-step B-spline start motion\nTarget: %s\nStatus: %s\nWork: %.12g J\nMax violation: %.12g\n',...
  cfg.targetFolder,result.status,result.final.energy,result.final.maxViolation);
 fprintf(fid,'Landing residual [z vx vz]: %.12g %.12g %.12g\n',result.final.terminalResidual);
 fprintf(fid,'Broad: %d starts, %d feasible; narrow: %d starts, %d feasible\n',...
  result.stageStats.broad.starts,result.stageStats.broad.feasibleStarts,...
  result.stageStats.narrow.starts,result.stageStats.narrow.feasibleStarts);
 fprintf(fid,'Initial spring displacement: %.12g m\nInitial torque [hip knee]: %.12g %.12g Nm\n',...
  result.final.s(1),result.final.tau(1,:));
 if cfg.video, render_cycle_dashboard_video(result,folder); end
catch ME
 fid=fopen(fullfile(folder,'error.txt'),'w'); fprintf(fid,'%s\n',getReport(ME,'extended')); fclose(fid);
 fprintf('Stage2 stopped: %s\nDetails: %s\n',ME.message,fullfile(folder,'error.txt'));
end
end
