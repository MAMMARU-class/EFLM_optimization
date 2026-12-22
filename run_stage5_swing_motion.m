function [result,folder]=run_stage5_swing_motion(stanceFolder,controlCount,maxIterations,search)
% Generate the simplified swing and render it behind the Stage 4 stance.
% run_stage5_swing_motion(stanceFolder)
% run_stage5_swing_motion(stanceFolder,struct('useParallel',false))
% Edit the defaults below for ordinary runs. A struct in the second argument
% overrides individual values; numeric arguments retain the older API.
defaults=struct;

% Swing trajectory and per-start optimization.
defaults.controlCount = 21;          % B-spline control points per trajectory
defaults.maxIterations = 100;        % fmincon iterations for each start
defaults.feasibilityFirst = false;    % restore constraints before minimizing inertia
defaults.matchAcceleration = false; % match endpoint position/velocity; leave acceleration free

% MultiStart: broad search, then search around its best candidate.
defaults.broadStarts = 1000;         % number of broad initial guesses
defaults.localStarts = 200;         % number of narrow initial guesses
defaults.localRadius = 0.15;         % narrow perturbation relative to variable scale
defaults.seed = 20261127;            % random seed for repeatable starts

% Evaluation points along one swing.
defaults.nodes = 121;                % broad-search evaluation points
defaults.narrowNodes = 1201;         % narrow-search and final evaluation points

% Parallel execution and checkpointing.
defaults.useParallel = true;
defaults.parallelWorkers = 20;       % process workers when useParallel is true
defaults.save_interval = 100;        % completed starts between checkpoints
defaults.resumeCheckpoint = '';      % path to a saved search_checkpoint.mat

% Optional saved Stage 5 swing used as the initial trajectory.
% Empty starts from the Stage 4 stance boundary conditions.
defaults.initialSwingFolder = '';
defaults.outputFolder = '';           % optional destination for pipeline execution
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
