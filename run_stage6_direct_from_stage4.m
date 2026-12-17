function [result,folder]=run_stage6_direct_from_stage4(stanceFolder,maxIterations,allowLegacySource)
% Seed the multibody swing directly from Stage 4 boundary data.
if nargin<1 || isempty(stanceFolder)
 stanceFolder='_logs/stage4_torque/20261215_144217_039';
end
if nargin<2 || isempty(maxIterations), maxIterations=100; end
if nargin<3, allowLegacySource=false; end
validateattributes(maxIterations,{'numeric'},{'scalar','integer','nonnegative','finite'});
fprintf('Stage 6 direct from Stage 4 | %s | iterations %d\n',stanceFolder,maxIterations);
[result,folder]=run_stage4_swing_optimization(stanceFolder,maxIterations,false,[],[],true,...
 struct('directFromStance',true,'allowLegacySource',allowLegacySource));
result.stage=6;
result.stage5Folder='';
result.initialization='Stage 4 endpoint interpolation';
save(fullfile(folder,'result.mat'),'result');
fprintf('Stage 6 direct complete | valid %d | max violation %.9g | %s\n',...
 result.swingConstraintsSatisfied,result.maxViolation,folder);
if result.swingConstraintsSatisfied
 render_stage6_swing_motion(folder);
end
end
