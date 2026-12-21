function [result,folder]=run_stage6_position_only(stage5Folder,maxIterations,warmFile)
% Stage 6 trial: match endpoint foot position, release velocity/acceleration.
if nargin<1, stage5Folder=[]; end
% Editable defaults. A struct in the second argument overrides these values.
options=struct;
options.maxIterations = 100;          % maximum iterations per solver phase
options.feasibilityFirst = true;     % recovery -> cost -> dense validation
options.matchFootVelocity = false;   % endpoint foot velocity matching
options.matchFootAcceleration = false; % endpoint foot acceleration matching
options.matchTorqueRate = false;     % torque derivative matching
options.allowLegacySource = true;    % permit the saved original mass model
options.warmFile = '';               % optional Stage 6 result.mat to resume
if nargin>=2 && ~isempty(maxIterations)
 if isstruct(maxIterations)
  for name=fieldnames(maxIterations)'
   assert(isfield(options,name{1}),'Unknown Stage 6 option: %s',name{1});
   options.(name{1})=maxIterations.(name{1});
  end
 else
  options.maxIterations=maxIterations;
 end
end
if nargin>=3, options.warmFile=warmFile; end
[result,folder]=run_stage6_swing_optimization(stage5Folder,options);
end
