function [result,folder]=run_stage6_swing_optimization(stage5Folder,maxIterations,warmFile,matchFootAcceleration,allowLegacySource)
% Optimize multibody swing from a saved Stage 5 foot trajectory.
% run_stage6_swing_optimization(stage5Folder,struct('allowLegacySource',true))
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'));
if nargin<1 || isempty(stage5Folder)
 candidates=dir(fullfile(root,'_logs','stage5_swing','20*'));
 candidates=candidates([candidates.isdir]);
 [~,order]=sort([candidates.datenum],'descend');
 stage5Folder='';
 for i=order
  candidate=fullfile(candidates(i).folder,candidates(i).name);
  if ~isfile(fullfile(candidate,'result.mat')), continue; end
  saved=load(fullfile(candidate,'result.mat'),'result');
  if isfield(saved.result,'simplified') && saved.result.simplified.valid
   stage5Folder=candidate; break
  end
 end
 assert(~isempty(stage5Folder),'No valid Stage 5 result was found.');
end
if nargin<2 || isempty(maxIterations), maxIterations=100; end
outputFolder='';
recoveryRounds=10;
matchEndpointTorque=false;
if isstruct(maxIterations)
 options=maxIterations;
 defaults=struct;
 defaults.maxIterations = 100;          % maximum iterations per solver phase
 defaults.warmFile = '';               % saved Stage 6 result.mat; empty uses Stage 5
 defaults.feasibilityFirst = true;     % recovery -> cost -> dense validation
 defaults.recoveryRounds = 10;         % maximum rounds of feasibility recovery and mesh refinement
 defaults.matchFootVelocity = true;    % match endpoint foot velocity
 defaults.matchFootAcceleration = false; % match endpoint foot acceleration
 defaults.matchTorqueRate = false;      % match torque time derivatives
 defaults.matchEndpointTorque = false; % optionally restore hard stance/swing torque matching
 defaults.allowLegacySource = false;   % allow the original spring mass model
 defaults.outputFolder = '';           % optional pipeline output destination
 for name=fieldnames(options)'
  assert(isfield(defaults,name{1}),'Unknown Stage 6 option: %s',name{1});
  defaults.(name{1})=options.(name{1});
 end
 maxIterations=defaults.maxIterations;
 warmFile=defaults.warmFile;
 matchFootAcceleration=defaults.matchFootAcceleration;
 matchFootVelocity=defaults.matchFootVelocity;
 allowLegacySource=defaults.allowLegacySource;
 matchTorqueRate=defaults.matchTorqueRate;
 matchEndpointTorque=defaults.matchEndpointTorque;
 feasibilityFirst=defaults.feasibilityFirst;
 recoveryRounds=defaults.recoveryRounds;
 outputFolder=defaults.outputFolder;
else
 if nargin<3, warmFile=''; end
 if nargin<4, matchFootAcceleration=false; end
 if nargin<5, allowLegacySource=false; end
 matchTorqueRate=false;
 matchFootVelocity=true;
 feasibilityFirst=true;
end
validateattributes(maxIterations,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(recoveryRounds,{'numeric'},{'scalar','integer','positive','finite'});
seed=load(fullfile(stage5Folder,'result.mat'),'result');
assert(seed.result.simplified.valid,'Stage 6 requires a geometrically valid Stage 5 swing.');
assert(seed.result.controlCount==size(seed.result.simplified.controls,1),...
 'Stage 5 control count does not match the saved spline.');
source=load(fullfile(seed.result.stanceFolder,'result.mat'),'result');
merged=isfield(source.result.parameters,'splitSpring') || isfield(source.result.parameters,'springMassMergedIntoL2') && ...
 source.result.parameters.springMassMergedIntoL2;
assert(merged || allowLegacySource,...
 'This Stage 5 result uses the original spring mass model. Set allowLegacySource=true to match it.');
warm=seed.result;
if ~isempty(warmFile)
 prior=load(warmFile,'result');
 warm=prior.result;
 assert(isfield(warm,'footControls') && ~warm.jointOptimization && ...
  isequal(warm.simplified.controls,seed.result.simplified.controls),...
  'Resume from a foot-based Stage 6 result produced from the same Stage 5 spline.');
end
modelName='merged spring mass';
if ~merged, modelName='original spring mass'; end
fprintf('Stage 6 starting | Stage 5: %s | source model: %s | iterations: %d\n',...
 stage5Folder,modelName,maxIterations);
fprintf('Stage 6 settings | foot controls %d | inverse dynamics | recovery rounds %d\n',...
 seed.result.controlCount,recoveryRounds);
[result,folder]=run_stage4_swing_optimization(seed.result.stanceFolder,maxIterations,false,warm,[],...
 matchFootAcceleration,struct('allowLegacySource',allowLegacySource,...
 'matchEndpointTorque',matchEndpointTorque,'matchTorqueRate',matchTorqueRate,'matchFootVelocity',matchFootVelocity,...
 'feasibilityFirst',feasibilityFirst,'recoveryRounds',recoveryRounds,'outputFolder',outputFolder));
result.forwardDynamics=false;
result.stage=6;
result.stage5Folder=stage5Folder;
result.stanceSpringDisplacementAtBoundary=source.result.final.spring([1,end],1);
save(fullfile(folder,'result.mat'),'result');
fprintf('Stage 6 complete | valid %d | max violation %.9g | %s\n',...
 result.swingConstraintsSatisfied,result.maxViolation,folder);
if result.swingConstraintsSatisfied
 fprintf('Stage 6 | rendering plots and four-step STL animation\n');
 render_stage6_swing_motion(folder);
end
end
