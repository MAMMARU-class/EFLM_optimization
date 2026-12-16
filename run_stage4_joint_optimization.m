function [result,folder]=run_stage4_joint_optimization(stanceFolder,maxIterations,warmFile)
% Start with a verified stance, build a swing guess, then optimize both phases.
if nargin<1, stanceFolder=[]; end
if nargin<2, maxIterations=100; end
if nargin<3 || isempty(warmFile)
 [swingSeed,swingFolder]=run_stage4_swing_optimization(stanceFolder,maxIterations);
else
 saved=load(warmFile,'result');
 swingSeed=saved.result;
 stanceFolder=swingSeed.stanceFolder;
 if swingSeed.jointOptimization
  swingFolder=swingSeed.swingFolder;
 else
  swingFolder=fileparts(warmFile);
 end
end
[result,folder]=run_stage4_swing_optimization(stanceFolder,maxIterations,true,swingSeed);
result.swingFolder=swingFolder;
save(fullfile(folder,'result.mat'),'result');
end
