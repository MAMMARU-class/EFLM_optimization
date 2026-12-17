function [result,folder]=run_stage5_swing_motion(stanceFolder,controlCount,maxIterations,search)
% Generate the simplified swing and render it behind the Stage 4 stance.
% run_stage5_swing_motion(stanceFolder)
% run_stage5_swing_motion(stanceFolder,struct('useParallel',false))
% Numeric second arguments retain the earlier controlCount API.
defaults=struct('controlCount',21,'maxIterations',100,...
 'broadStarts',3000,'localStarts',2000,'localRadius',.15,...
 'nodes',121,'narrowNodes',1201,'seed',20261127,...
 'useParallel',true,'parallelWorkers',20,'initialSwingFolder','',...
 'save_interval',100,'resumeCheckpoint','');
% Optional saved swing seed. Empty generates an initial guess from stance.
% Set this path here to reuse a known feasible swing for repeated runs.
% defaults.initialSwingFolder=fullfile('_logs','stage5_swing','20261215_182954_142');
if nargin<1, stanceFolder=[]; end
if nargin<2 || isempty(controlCount), controlCount=struct; end
if isstruct(controlCount)
 options=controlCount;
 for name=fieldnames(options)'
  assert(isfield(defaults,name{1}),'Unknown Stage 5 option: %s',name{1});
  defaults.(name{1})=options.(name{1});
 end
 controlCount=defaults.controlCount;
 maxIterations=defaults.maxIterations;
 search=rmfield(defaults,{'controlCount','maxIterations'});
else
 if nargin<3 || isempty(maxIterations), maxIterations=defaults.maxIterations; end
 if nargin<4 || isempty(search), search=struct; end
 baseSearch=rmfield(defaults,{'controlCount','maxIterations'});
 for name=fieldnames(search)'
  assert(isfield(baseSearch,name{1}),'Unknown Stage 5 search option: %s',name{1});
  baseSearch.(name{1})=search.(name{1});
 end
 search=baseSearch;
end
fprintf('Stage 5 starting | controls %d | broad %d | narrow %d | workers %d\n',...
 controlCount,search.broadStarts,search.localStarts,search.parallelWorkers*double(search.useParallel));
fprintf('Stage 4 source: %s\n',stanceFolder);
drawnow;
[result,folder]=run_stage4_simplified_swing(stanceFolder,controlCount,maxIterations,search);
fprintf('Stage 5 rendering video: %s\n',folder);
render_stage5_swing_motion(folder);
fprintf('Stage 5 complete: %s\n',folder);
end
