function [pipeline,folder]=run_stage1_to_stage6(model,options,lastStage)
% Export the latest checkpoint winner, then generate stance and swing.
% run_stage1_to_stage6('spring') or run_stage1_to_stage6('rigid')
if nargin<1, model='spring'; end
if nargin<2, options=struct; end
if nargin<3, lastStage=6; end
model=validatestring(model,{'spring','rigid'});
defaults=struct('stage1Folder','','stage4Iterations',200,'stage4Controls',21,...
 'stage5Options',struct('feasibilityFirst',true),...
 'stage6Options',struct('feasibilityFirst',true,'matchFootAcceleration',false,...
 'matchTorqueRate',false),'stage7Iterations',500,'logRoot','');
for key=fieldnames(options)'
 assert(isfield(defaults,key{1}),'Unknown pipeline option: %s',key{1});
 defaults.(key{1})=options.(key{1});
end
root=fileparts(mfilename('fullpath'));
source=char(defaults.stage1Folder);
if isempty(source), source=latestSource(); end
settings=load(fullfile(source,'settings.mat'),'cfg');
elastic=~isfield(settings.cfg,'springEnabled') || settings.cfg.springEnabled;
assert(elastic==strcmp(model,'spring'),'Stage 1 source does not match the requested model.');
assert(isfield(settings.cfg,'legCount') && settings.cfg.legCount==2,...
 'The current Stage 5/6 alternating-swing pipeline requires a two-leg Stage 1 run.');
folder=fullfile(root,'_logs',['pipeline_' model],char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
if lastStage==7
 logRoot=defaults.logRoot;
 if isempty(logRoot), logRoot=fullfile(root,'_logs'); end
 folder=fullfile(char(logRoot),'stage1_to_stage7',[model '_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
end
mkdir(folder);
pipeline=struct('model',model,'sourceFolder',source,'status','started','stage1Folder','',...
 'stage4Folder','','stage5Folder','','stage6Folder','');
if lastStage==7, pipeline.stage7Folder=''; end
saveState();
try
 fprintf('Pipeline %s | exporting Stage 1: %s\n',model,source);
 if lastStage==7
  pipeline.stage1Folder=fullfile(folder,'stage1'); saveState();
  [~,pipeline.stage1Folder]=export_stage1_checkpoint_best(source,pipeline.stage1Folder); saveState();
  pipeline.stage4Folder=fullfile(folder,'stage4'); saveState();
  [r4,pipeline.stage4Folder]=run_stage4_torque_optimization(pipeline.stage1Folder,...
   defaults.stage4Iterations,'',true,defaults.stage4Controls,false,true,0,'stage1_tradeoff',1e-6,[],pipeline.stage4Folder);
 else
  [~,pipeline.stage1Folder]=export_stage1_checkpoint_best(source); saveState();
  [r4,pipeline.stage4Folder]=run_stage4_torque_optimization(pipeline.stage1Folder,...
   defaults.stage4Iterations,'',true,defaults.stage4Controls);
 end
 saveState(); assert(r4.valid,'Stage 4 failed final feasibility; see %s',pipeline.stage4Folder);
 if lastStage==7
  pipeline.stage5Folder=fullfile(folder,'stage5');
  defaults.stage5Options.outputFolder=pipeline.stage5Folder; saveState();
 end
 [r5,pipeline.stage5Folder]=run_stage5_swing_motion(pipeline.stage4Folder,defaults.stage5Options);
 saveState(); assert(r5.simplified.valid,'Stage 5 failed final feasibility; see %s',pipeline.stage5Folder);
 if lastStage==7
  pipeline.stage6Folder=fullfile(folder,'stage6');
  defaults.stage6Options.outputFolder=pipeline.stage6Folder; saveState();
 end
 [r6,pipeline.stage6Folder]=run_stage6_swing_optimization(pipeline.stage5Folder,defaults.stage6Options);
 saveState(); assert(r6.swingConstraintsSatisfied,'Stage 6 failed final feasibility; see %s',pipeline.stage6Folder);
 if lastStage==7
  pipeline.stage7Folder=fullfile(folder,'stage7'); saveState();
  [r7,pipeline.stage7Folder]=run_stage7_joint_optimization(pipeline.stage6Folder,defaults.stage7Iterations,pipeline.stage7Folder);
  saveState(); assert(r7.swingConstraintsSatisfied,'Stage 7 failed final feasibility; see %s',pipeline.stage7Folder);
 end
 pipeline.status='completed'; saveState();
 fprintf('Pipeline %s | complete: %s\n',model,folder);
catch failure
 pipeline.status='failed'; pipeline.error=getReport(failure,'extended'); saveState();
 rethrow(failure);
end
 function saveState()
  save(fullfile(folder,'pipeline.mat'),'pipeline','defaults');
  fid=fopen(fullfile(folder,'report.txt'),'w'); cleanup=onCleanup(@()fclose(fid));
  fprintf(fid,'Model: %s\nStatus: %s\nSource: %s\nStage 1: %s\nStage 4: %s\nStage 5: %s\nStage 6: %s\n',...
   model,pipeline.status,source,pipeline.stage1Folder,pipeline.stage4Folder,pipeline.stage5Folder,pipeline.stage6Folder);
  if lastStage==7, fprintf(fid,'Stage 7: %s\n',pipeline.stage7Folder); end
  if isfield(pipeline,'error'), fprintf(fid,'%s\n',pipeline.error); end
 end
 function selected=latestSource()
  candidates=dir(fullfile(root,'_logs','stage1_point_mass*','*'));
  candidates=candidates([candidates.isdir]);
  [~,order]=sort(string({candidates.name}),'descend'); selected='';
  for index=order(:)'
   item=candidates(index);
   if isempty(regexp(item.name,'^\d{8}_\d{6}_\d+$','once')), continue; end
   path=fullfile(item.folder,item.name);
   if ~isfile(fullfile(path,'settings.mat')) || ~isfolder(fullfile(path,'checkpoints')), continue; end
   s=load(fullfile(path,'settings.mat'),'cfg');
   spring=~isfield(s.cfg,'springEnabled') || s.cfg.springEnabled;
   if spring~=strcmp(model,'spring'), continue; end
   files=dir(fullfile(path,'checkpoints','broad_*.mat'));
   if ~any(~cellfun(@isempty,regexp({files.name},'^broad_\d+\.mat$','once'))), continue; end
   selected=path; break;
  end
  assert(~isempty(selected),'No checkpointed Stage 1 %s run was found.',model);
 end
end
