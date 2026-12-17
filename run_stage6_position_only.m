function [result,folder]=run_stage6_position_only(stage5Folder,maxIterations,warmFile)
% Stage 6 trial: match endpoint foot position, release velocity/acceleration.
if nargin<1, stage5Folder=[]; end
if nargin<2 || isempty(maxIterations), maxIterations=100; end
if nargin<3, warmFile=''; end
options=struct('maxIterations',maxIterations,'matchFootVelocity',false,...
 'matchFootAcceleration',false,'matchTorqueRate',false,...
 'feasibilityFirst',true,'allowLegacySource',true,'warmFile',warmFile);
[result,folder]=run_stage6_swing_optimization(stage5Folder,options);
end
