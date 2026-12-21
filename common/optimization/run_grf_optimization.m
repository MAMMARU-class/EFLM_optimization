function [result,folder]=run_grf_optimization(overrides,root)
% Shared execution, atomic checkpoints and outputs for stage1.
validateattributes(overrides,{'struct'},{'scalar'});
resumeFolder=''; finishBroadEarly=false;
if isfield(overrides,'resumeFolder')
 resumeFolder=char(overrides.resumeFolder); overrides=rmfield(overrides,'resumeFolder');
end
if isfield(overrides,'finishBroadEarly')
 finishBroadEarly=overrides.finishBroadEarly; overrides=rmfield(overrides,'finishBroadEarly');
 validateattributes(finishBroadEarly,{'logical'},{'scalar'});
end
if isempty(resumeFolder)
 if finishBroadEarly, error('EFLM:ResumeSettings','finishBroadEarly requires resumeFolder.'); end
 [cfg,p]=grf_optimization_settings(overrides);
 folder=fullfile(root,'_logs',cfg.model,char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
 mkdir(folder); save(fullfile(folder,'settings.mat'),'cfg','p');
 copyfile(fullfile(root,'common'),fullfile(folder,'source','common'));
 copyfile(fullfile(root,'stage1_point_mass'),fullfile(folder,'source','stage1_point_mass'));
 if cfg.adaptiveSwing
  for directory={'stage3_swing_motion','stage4_1_multi_body_stance'}
   copyfile(fullfile(root,directory{1}),fullfile(folder,'source',directory{1}));
  end
 end
 copyfile(fullfile(root,'run_stage1_optimization.m'),fullfile(folder,'source','run_stage1_optimization.m'));
 if isfield(cfg,'startRecovery') && cfg.startRecovery
  copyfile(fullfile(root,'run_stage1_rigid_optimization.m'),fullfile(folder,'source','run_stage1_rigid_optimization.m'));
 end
 for asset={'info/link_mass_properties.csv','mujoco/parameters.json'}
  relative=fullfile('model','leg_model',asset{1});
  destination=fullfile(folder,'source',relative);
  if ~isfolder(fileparts(destination)), mkdir(fileparts(destination)); end
  copyfile(fullfile(root,relative),destination);
 end
else
 saved=load(fullfile(resumeFolder,'settings.mat'),'cfg','p'); cfg=saved.cfg; p=saved.p;
 if isfield(cfg,'adaptiveSwing') && cfg.adaptiveSwing
  cfg.simplifiedSwingStarts=500;
 end
 checkpointFolder=fullfile(resumeFolder,'checkpoints');
 narrowPlan=fullfile(checkpointFolder,'narrow_plan.mat');
 narrowStarted=isfile(narrowPlan) || ~isempty(dir(fullfile(checkpointFolder,'narrow_*.mat')));
 updateSettings=false;
 for item={'startRecovery','startTorqueScreen','startRecoveryIterations'}
  key=item{1};
  if isfield(overrides,key)
   if strcmp(key,'startRecoveryIterations')
    validateattributes(overrides.(key),{'numeric'},{'scalar','integer','positive','finite'});
   else
    validateattributes(overrides.(key),{'logical'},{'scalar'});
   end
   cfg.(key)=overrides.(key); overrides=rmfield(overrides,key); updateSettings=true;
  end
 end
 if ~isfield(cfg,'startRecoveryIterations'), cfg.startRecoveryIterations=20; end
 if ~isfield(cfg,'diagnosticLogging'), cfg.diagnosticLogging=false; end
 if isfield(overrides,'diagnosticLogging')
  validateattributes(overrides.diagnosticLogging,{'logical'},{'scalar'});
  cfg.diagnosticLogging=overrides.diagnosticLogging;
  overrides=rmfield(overrides,'diagnosticLogging'); updateSettings=true;
 end
 if ~isfield(cfg,'swingCheckInterval'), cfg.swingCheckInterval=cfg.save_interval; end
 if isfield(overrides,'swingCheckInterval')
  interval=overrides.swingCheckInterval;
  validateattributes(interval,{'numeric'},{'scalar','integer','positive','finite'});
  if interval~=cfg.swingCheckInterval
   assert(~narrowStarted,'Change swingCheckInterval before narrow search starts.');
   keep=0;
   records=dir(fullfile(checkpointFolder,'broad_*.mat')); endpoints=[];
   for recordFile=records'
    if isempty(regexp(recordFile.name,'^broad_\d+\.mat$','once')), continue; end
    prior=load(fullfile(recordFile.folder,recordFile.name),'record');
    endpoints(end+1)=prior.record.last; %#ok<AGROW>
   end
   if ~isempty(endpoints)
    boundary=floor(max(0,max(endpoints)-interval)/interval)*interval;
    keep=max([0 endpoints(endpoints<=boundary)]);
   end
   if isfield(overrides,'swingKeepThrough'), keep=overrides.swingKeepThrough; end
   validateattributes(keep,{'numeric'},{'scalar','integer','nonnegative','finite'});
   assert(keep==0 || ismember(keep,endpoints),'swingKeepThrough must be a saved checkpoint boundary.');
   cfg.swingKeepThrough=keep;
   cfg.swingCheckInterval=interval; updateSettings=true;
  end
  overrides=rmfield(overrides,'swingCheckInterval');
 end
 if isfield(overrides,'swingKeepThrough'), overrides=rmfield(overrides,'swingKeepThrough'); end
 if isfile(narrowPlan)
  saved=load(narrowPlan,'plan'); cfg.narrowCenterCount=saved.plan.requested;
 end
 if isfield(overrides,'narrowCenterCount')
  count=overrides.narrowCenterCount;
  validateattributes(count,{'numeric'},{'scalar','finite','integer','positive'});
  previous=1;
  if isfield(cfg,'narrowCenterCount'), previous=cfg.narrowCenterCount; end
  if count~=previous && narrowStarted
   error('EFLM:ResumeSettings','narrowCenterCount can only change before narrow search starts.');
  end
  cfg.narrowCenterCount=count;
  updateSettings=updateSettings || count~=previous;
  overrides=rmfield(overrides,'narrowCenterCount');
 end
 if isfield(overrides,'broadStarts')
  requestedBroadStarts=overrides.broadStarts;
  validateattributes(requestedBroadStarts,{'numeric'},{'scalar','integer','positive'});
  if requestedBroadStarts~=cfg.broadStarts
   if narrowStarted || isfile(fullfile(checkpointFolder,'broad_early_stop.mat'))
    error('EFLM:ResumeSettings','broadStarts cannot change after the broad-to-narrow transition.');
   end
   if mod(requestedBroadStarts,cfg.save_interval)~=0
    error('EFLM:ResumeSettings','broadStarts must be divisible by save_interval.');
   end
   % A saved partial chunk cannot be resized without repeating its starts.
   if requestedBroadStarts>cfg.broadStarts && mod(cfg.broadStarts,cfg.save_interval)~=0
    chunk=ceil(cfg.broadStarts/cfg.save_interval);
    if isfile(fullfile(checkpointFolder,sprintf('broad_%05d.mat',chunk))) || ...
       isfile(fullfile(checkpointFolder,sprintf('broad_points_%05d.mat',chunk)))
     error('EFLM:ResumeSettings','The saved final broad chunk is partial and cannot be extended.');
    end
   end
   if requestedBroadStarts>cfg.broadStarts && ...
      any(cellfun(@(name)isfile(fullfile(checkpointFolder,name)),{'broad_starts.mat','broad_starts_stream.mat'}))
    error('EFLM:ResumeSettings','Legacy pre-generated broad start sets cannot be extended.');
   end
   pastTotals=cfg.broadStarts;
   if isfield(cfg,'checkpointBroadTotal'), pastTotals=[pastTotals cfg.checkpointBroadTotal]; end
   cfg.checkpointBroadTotal=unique(pastTotals);
   cfg.broadStarts=requestedBroadStarts;
   updateSettings=true;
  end
  overrides=rmfield(overrides,'broadStarts');
 end
 if isfield(overrides,'localStarts')
  requestedLocalStarts=overrides.localStarts;
  validateattributes(requestedLocalStarts,{'numeric'},{'scalar','finite','integer','positive'});
  updateSettings=updateSettings || requestedLocalStarts~=cfg.localStarts;
  cfg.localStarts=requestedLocalStarts;
  overrides=rmfield(overrides,'localStarts');
 end
 if ~isempty(fieldnames(overrides))
  error('EFLM:ResumeSettings','Unsupported resume options: %s.',strjoin(fieldnames(overrides),', '));
 end
 if cfg.layoutVersion~=3 && (cfg.layoutVersion~=4 || ~strcmp(cfg.curveType,'bspline'))
  error('EFLM:ResumeSettings',...
   'This checkpoint uses another formulation. Resume old runs using the source snapshot in that log folder.');
 end
 folder=resumeFolder;
 if updateSettings
  settingsPath=fullfile(folder,'settings.mat');
  temporary=[settingsPath '.tmp'];
  save(temporary,'cfg','p','-v7');
  movefile(temporary,settingsPath,'f');
 end
end
fprintf('Run folder: %s\n',folder);
if isfield(cfg,'startRecovery') && cfg.startRecovery
 fprintf('Stage1 | start recovery: lsq + slack fmincon (%d iterations each) | keep feasible iterates\n',cfg.startRecoveryIterations);
end
if cfg.layoutVersion==4
 cfg.constraintChannelCount=14;
 fprintf('Stage1 | independent stance time | %d controls | mu=%.3g\n',cfg.controlCount,p.frictionCoefficient);
else
 fprintf('Resuming legacy stage1 with saved settings.\n');
end
springEnabled=~isfield(cfg,'springEnabled') || cfg.springEnabled;
tab=build_exact_geometry_cache(p,cfg.layoutVersion==4 && springEnabled); prepare_optimization_pool(cfg);
warningGuard=onCleanup(@()optimization_warning_mode('restore',cfg)); %#ok<NASGU>
try
 optimization_warning_mode('disable',cfg);
 result=optimize_grf_two_stage(p,tab,cfg,folder,finishBroadEarly);
catch ME
 fid=fopen(fullfile(folder,'report.txt'),'w');
 fprintf(fid,'Optimization stopped\n%s\n',getReport(ME,'extended')); fclose(fid);
 fprintf('Optimization stopped. Details: %s\n',fullfile(folder,'report.txt'));
 entry='run_stage1_optimization';
 fprintf('Resume: %s(struct(''resumeFolder'',''%s''))\n',entry,strrep(folder,'''',''''''));
 result=[]; return;
end
if cfg.layoutVersion==3
 old=result.final.body.bspline;
 result.final.body.bspline.absoluteImpulse=result.final.body.Ts*spline_absolute_area(old.cx,old.knotsX);
end
save(fullfile(folder,'result.mat'),'result','-v7');
export=result; export.final.body=rmfield(export.final.body,{'horizontalGRF','verticalGRF'});
save_run_outputs(export,folder);
if cfg.layoutVersion==4, g=result.final.body.grf; else, g=result.final.body.bspline; end
for axis={'x','z'}
 label=axis{1}; c=g.(['c' label]); amplitude=g.(['A' label]);
 writetable(table((0:numel(c)-1)',c,amplitude*c,...
  'VariableNames',{'controlIndex','coefficient','forceCoefficientN'}),...
  fullfile(folder,['grf_' label '_controls.csv']));
end
fid=fopen(fullfile(folder,'report.txt'),'w');
fprintf(fid,'Stage1, layout %d\n',cfg.layoutVersion);
if springEnabled
 fprintf(fid,'Spring link: elastic\n');
else
 fprintf(fid,'Spring link: rigid at reference length\n');
end
if isfield(cfg,'objectiveKind'), fprintf(fid,'Objective: %s\n',cfg.objectiveKind); end
fprintf(fid,'Variables: %d; equalities: 2; effective dimension: %d\n',numel(cfg.initial),numel(cfg.initial)-2);
fprintf(fid,'Broad: %d/%d starts at %d nodes; narrow: %d at %d nodes; checkpoint: %d starts\n',...
 result.stageStats.global.starts,cfg.broadStarts,cfg.nodes,result.stageStats.local.starts,cfg.narrowNodes,cfg.save_interval);
fprintf(fid,'Narrow boxes: %d/%d; planned starts per box: %d\n',...
 size(result.stageStats.local.centers,1),result.settings.narrowCenterCount,cfg.localStarts);
fprintf(fid,'Narrow starts skipped by screening: %d\n',result.stageStats.local.skippedStarts);
fprintf(fid,'Status: %s\nCost: %.12g\nSpeed: %.12g\nCoT: %.12g\nMax violation: %.12g\n',...
 result.status,result.final.objective,result.final.body.speed,result.final.cot,result.final.maxViolation);
fprintf(fid,'Broad seconds: %.9g\nNarrow seconds: %.9g\n',result.stageStats.global.elapsed,result.stageStats.local.elapsed);
if cfg.layoutVersion==4
 a=result.bestVariables;
 ix=cfg.index;
 duty=result.final.body.Ts/result.final.body.T;
 fprintf(fid,'\nSelected parameters\n');
 fprintf(fid,'T_st [s]: %.15g\nDuty [-]: %.15g\nv_x(0) [m/s]: %.15g\ntheta_L [rad]: %.15g\nr(0) [m]: %.15g\n',...
  a(ix.stanceTime),duty,a(1),a(2),a(ix.r0));
 if isfield(result,'swing')
  fprintf(fid,'T_sw [s]: %.15g\nFlight per step [s]: %.15g\n',...
   result.final.body.Ts+2*result.final.body.Tf,result.final.body.Tf);
 end
 for axis={'x','z'}
  label=axis{1}; c=g.(['c' label]); amplitude=g.(['A' label]);
  fprintf(fid,'\n%s GRF control points (index, coefficient, force [N])\n',upper(label));
  for j=1:numel(c)
   fprintf(fid,'%d, %.15g, %.15g\n',j-1,c(j),amplitude*c(j));
  end
 end
end
fclose(fid);
if cfg.video
 render_eflm_video(result,folder);
 render_cycle_dashboard_video(result,folder);
end
fprintf('Saved: %s\n',folder);
end
