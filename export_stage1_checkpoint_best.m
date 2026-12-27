function [result,outputFolder]=export_stage1_checkpoint_best(logFolder,destination,sharedCheckpoints)
% Export the best completed Stage 1 checkpoint without resuming optimization.
arguments
 logFolder (1,1) string
 destination (1,1) string = ""
 sharedCheckpoints string = strings(0,1)
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
logFolder=string(logFolder);
if ~isfolder(logFolder), error('Stage 1 log folder was not found: %s',logFolder); end
if isfile(fullfile(logFolder,'both.mat'))
 a=stage1_completed_checkpoint_files(fullfile(logFolder,'spring','checkpoints'));
 b=stage1_completed_checkpoint_files(fullfile(logFolder,'rigid','checkpoints'));
 sharedCheckpoints=intersect(string({a.name}),string({b.name}));
 broadDone=0; narrowDone=0; keep=strings(0,1);
 for name=sharedCheckpoints(:)'
  left=load(fullfile(logFolder,'spring','checkpoints',name),'record');
  right=load(fullfile(logFolder,'rigid','checkpoints',name),'record');
  assert(left.record.first==right.record.first && left.record.last==right.record.last,...
   'Spring/rigid checkpoint positions differ: %s',name);
  % Include only contiguous chunks from the beginning of each search box.
  prefix=regexprep(name,'\d+\.mat$','');
  index=str2double(regexp(name,'\d+(?=\.mat$)','match','once'));
  if index>1 && ~ismember(prefix+sprintf('%05d.mat',index-1),keep), continue; end
  keep(end+1)=name;
  n=left.record.last-left.record.first+1;
  if startsWith(name,'broad_'), broadDone=broadDone+n; else, narrowDone=narrowDone+n; end
 end
 sharedCheckpoints=keep;
 assert(broadDone>0,'No common completed broad checkpoints.');
 if strlength(destination)==0
  [parent,base]=fileparts(logFolder);
  destination=fullfile(parent,sprintf('%s_%d_%d',base,broadDone,narrowDone));
 end
 outputFolder=char(destination); result=struct;
 for key={'spring','rigid'}
  model=key{1};
  result.(model)=export_stage1_checkpoint_best(fullfile(logFolder,model),fullfile(destination,model),sharedCheckpoints);
 end
 return
end
[~,logName]=fileparts(char(logFolder));
settingsFile=fullfile(logFolder,'settings.mat');
assert(isfile(settingsFile),'Stage 1 settings.mat was not found: %s',settingsFile);
saved=load(settingsFile,'cfg','p'); cfg=saved.cfg; p=saved.p;
paired=isfile(fullfile(fileparts(logFolder),'both.mat'));
sourceMass=p.m;
if paired
 p=apply_hip_motor_mass(robot_parameters(),cfg.legCount);
 % Scale the physical Fx box so the same normalized rows preserve Fx/m.
 for field={'lower','upper','initial'}
  k=field{1}; cfg.(k)(cfg.index.fx)=cfg.(k)(cfg.index.fx)*(p.m/sourceMass);
 end
 cfg.startMass=p.m;
end
checkpoints=fullfile(logFolder,'checkpoints');
assert(isfolder(checkpoints),'Checkpoint folder was not found: %s',checkpoints);
adaptive=isfield(cfg,'adaptiveSwing') && cfg.adaptiveSwing;
springEnabled=~isfield(cfg,'springEnabled') || cfg.springEnabled;
tab=build_exact_geometry_cache(p,cfg.layoutVersion==4 && springEnabled);
if cfg.layoutVersion==4
 cfg.constraintChannelCount=14;
 cfg.toeAngleStartTable=build_toe_angle_start_table(p,springEnabled);
 cfg.flightEndpointsOnly=true;
end
bestBroad=[]; bestNarrow=[]; broadDone=0; narrowDone=0;
files=dir(fullfile(checkpoints,'*.mat'));
for file=files'
 name=file.name;
 broadToken=regexp(name,'^broad_(\d+)\.mat$','tokens','once');
 narrowToken=regexp(name,'^narrow(?:_near)?(?:_box_\d+)?_(\d+)\.mat$','tokens','once');
 if isempty(broadToken) && isempty(narrowToken), continue; end
 if ~isempty(sharedCheckpoints) && ~ismember(string(name),sharedCheckpoints), continue; end
 savedRecord=load(fullfile(file.folder,name),'record'); record=savedRecord.record;
 if ~isfield(record,'last'), continue; end
 if paired
  if isempty(broadToken)
   narrowDone=narrowDone+record.last-record.first+1;
  else
   broadDone=max(broadDone,record.last);
  end
  auditPath=fullfile(checkpoints,regexprep(name,'_(\d+)\.mat$','_swing_$1.mat'));
  if ~isfile(auditPath), continue; end
  audit=load(auditPath,'accepted');
  if isempty(audit.accepted), continue; end
  if isempty(broadToken)
   bestNarrow=consider(bestNarrow,audit.accepted.x(:)','narrow',name,cfg.finalNodes);
  else
   bestBroad=consider(bestBroad,audit.accepted.x(:)','broad',name,cfg.finalNodes);
  end
  continue
 end
 if ~isempty(broadToken)
  broadDone=max(broadDone,record.last);
  if adaptive
   auditPath=fullfile(checkpoints,sprintf('broad_swing_%05d.mat',str2double(broadToken{1})));
   if isfile(auditPath)
    audit=load(auditPath,'accepted');
    if ~isempty(audit.accepted)
     bestBroad=choose(bestBroad,audit.accepted.x,audit.accepted.stance,'broad',name);
     if strcmp(bestBroad.source,name) && isequal(bestBroad.x,audit.accepted.x)
      bestBroad.swing=audit.accepted.swing;
     end
    end
   end
  elseif isfield(record,'narrowCandidates') && ~isempty(record.narrowCandidates)
   for j=1:size(record.narrowCandidates,1)
    bestBroad=consider(bestBroad,record.narrowCandidates(j,:),'broad',name,cfg.nodes);
   end
  elseif isfield(record,'x') && ~isempty(record.x)
   bestBroad=consider(bestBroad,record.x,'broad',name,cfg.nodes);
  end
 else
  narrowDone=narrowDone+record.last-record.first+1;
  if ~adaptive && isfield(record,'x') && ~isempty(record.x)
   bestNarrow=consider(bestNarrow,record.x,'narrow',name,cfg.narrowNodes);
  elseif adaptive
    % Adaptive runs save the verified swing separately from the stance checkpoint.
    auditPath=fullfile(checkpoints,regexprep(name,'_(\d+)\.mat$','_swing_$1.mat'));
    if isfile(auditPath)
     audit=load(auditPath,'accepted');
     if ~isempty(audit.accepted)
      bestNarrow=choose(bestNarrow,audit.accepted.x,audit.accepted.stance,'narrow',name);
      if ~isempty(bestNarrow) && strcmp(bestNarrow.source,name) && isequal(bestNarrow.x,audit.accepted.x)
       bestNarrow.swing=audit.accepted.swing;
      end
     end
    end
  end
 end
end

if paired && isempty(bestNarrow) && isempty(bestBroad)
 warning('No verified checkpoint passed current stance constraints in %s.',logFolder);
 result=[]; outputFolder=''; return
end
if narrowDone>0 && (~(paired || adaptive) || ~isempty(bestNarrow))
 best=bestNarrow;
 assert(~isempty(best),'Completed narrow checkpoints contain no feasible candidate.');
else
 best=bestBroad;
 assert(~isempty(best),'Completed broad checkpoints contain no feasible candidate.');
end
cfg.nodes=cfg.finalNodes;
final=sim_cycle_stage1_point_mass(cfg.lower+best.x.*(cfg.upper-cfg.lower),p,tab,cfg,cfg.finalNodes);
assert(final.success && final.maxViolation<=cfg.constraintTolerance,...
 'Selected checkpoint candidate fails the final %d-node feasibility check.',cfg.finalNodes);
if isfield(cfg,'flightEndpointsOnly') && cfg.flightEndpointsOnly
 final.body=sample_grf_flight(final.body,p);
end
if isfield(cfg,'flightEndpointsOnly'), cfg=rmfield(cfg,'flightEndpointsOnly'); end
if isfield(cfg,'toeAngleStartTable'), cfg=rmfield(cfg,'toeAngleStartTable'); end
result=struct('parameters',p,'settings',cfg,...
 'bestVariables',cfg.lower+best.x.*(cfg.upper-cfg.lower),'final',final,...
 'valid',true,'status','feasible_within_sampled_constraints');
result.broadCompletedStarts=broadDone;
result.stageStats=struct('global',struct('starts',broadDone),...
 'local',struct('starts',narrowDone),'polish',struct('starts',0));
if isfield(best,'swing'), result.swing=best.swing; end
if paired
 result.sourceMass=sourceMass;
 result.checkpointSource=best.source;
 audit=load(fullfile(checkpoints,regexprep(best.source,'_(\d+)\.mat$','_swing_$1.mat')),'accepted');
 if isfield(saved.p,'hipMotorCount') && abs(sourceMass-p.m)<1e-12
  result.swing=audit.accepted.swing;
 else
  % Retain the original inverse dynamics only as an unverified Stage 8 seed.
  result.swingSeed=audit.accepted.swing.multibody;
 end
end
outputFolder=fullfile(fileparts(logFolder),sprintf('%s_%d_%d',...
 logName,broadDone,narrowDone));
if strlength(destination)>0, outputFolder=char(destination); end
if ~isfolder(outputFolder), mkdir(outputFolder); end
save(fullfile(outputFolder,'result.mat'),'result','-v7');
if paired
 settingsName='settings.mat';
 if isfolder(fullfile(outputFolder,'checkpoints')), settingsName='export_settings.mat'; end
 save(fullfile(outputFolder,settingsName),'cfg','p');
else
 copyfile(settingsFile,fullfile(outputFolder,'settings.mat'));
end
export=result;
legacyFields=intersect(fieldnames(export.final.body),{'horizontalGRF','verticalGRF'});
if ~isempty(legacyFields), export.final.body=rmfield(export.final.body,legacyFields); end
save_run_outputs(export,outputFolder);
g=final.body.grf;
for axis={'x','z'}
 label=axis{1}; c=g.(['c' label]); amplitude=g.(['A' label]);
 writetable(table((0:numel(c)-1)',c,amplitude*c,...
  'VariableNames',{'controlIndex','coefficient','forceCoefficientN'}),...
  fullfile(outputFolder,['grf_' label '_controls.csv']));
end
render_eflm_video(result,outputFolder);
render_cycle_dashboard_video(result,outputFolder);
reportPath=fullfile(outputFolder,'report.txt');
fid=fopen(fullfile(outputFolder,'result.txt'),'w');
assert(fid>0,'Could not write result.txt');
fprintf(fid,'Source log: %s\nSource checkpoint: %s\nSelected stage: %s\n',logFolder,best.source,best.stage);
fprintf(fid,'Completed broad starts: %d\nCompleted narrow starts: %d\n',broadDone,narrowDone);
if paired
 fprintf(fid,'Source mass [kg]: %.12g\nReevaluated mass [kg]: %.12g\n',sourceMass,p.m);
 if ~isfield(result,'swing'), fprintf(fid,'Swing seed verified on source model only. Revalidate in Stage 8.\n'); end
end
fprintf(fid,'Objective: %.15g\nSpeed [m/s]: %.15g\nCoT: %.15g\nMax violation: %.15g\n',...
 final.objective,final.body.speed,final.cot,final.maxViolation);
fprintf(fid,'T_st [s]: %.15g\nT_fl [s]: %.15g\nT_sw [s]: %.15g\n',...
 final.body.Ts,final.body.Tf,final.body.Ts+2*final.body.Tf);
fprintf(fid,'v_x(0) [m/s]: %.15g\ntheta_L [rad]: %.15g\nr(0) [m]: %.15g\n',result.bestVariables(1:3));
fprintf(fid,'Result file: result.mat\n');
fclose(fid);
copyfile(fullfile(outputFolder,'result.txt'),reportPath);
fprintf('Saved checkpoint result: %s\n',outputFolder);

 function candidate=consider(current,x,stage,source,nodes)
  candidate=current;
  try
   trial=sim_cycle_stage1_point_mass(cfg.lower+x.*(cfg.upper-cfg.lower),p,tab,cfg,nodes);
   candidate=choose(current,x,trial,stage,source);
  catch failure
   if ~startsWith(failure.identifier,'EFLM:'), rethrow(failure); end
  end
 end
 function candidate=choose(current,x,trial,stage,source)
  candidate=current;
  if trial.success && trial.maxViolation<=cfg.constraintTolerance && ...
    trial.body.distance>0 && (isempty(current) || trial.objective<current.objective)
   candidate=struct('x',x,'objective',trial.objective,'stage',stage,'source',source);
  end
 end
end
