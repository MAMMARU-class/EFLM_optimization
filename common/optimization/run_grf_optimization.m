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
else
 assert(~isfile(fullfile(fileparts(resumeFolder),'both.mat')),...
  'Resume both using the parent folder containing both.mat.');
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
   'This checkpoint uses another formulation. Restore compatible code from Git history to resume old runs.');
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
result=finish_grf_run(result,folder,cfg,p);
end
