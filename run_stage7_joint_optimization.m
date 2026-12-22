function [result,folder]=run_stage7_joint_optimization(stage6Folder,maxIterations,outputFolder)
% Joint stance/swing inverse dynamics, seeded by an existing Stage 6 motion.
if nargin<2 || isempty(maxIterations), maxIterations=500; end
if nargin<3, outputFolder=''; end
validateattributes(maxIterations,{'numeric'},{'scalar','integer','nonnegative','finite'});
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(stage6Folder)
 folders=dir(fullfile(root,'_logs','stage6_swing','20*'));
 [~,order]=sort(string({folders.name}),'descend'); stage6Folder='';
 for index=order(:)'
  path=fullfile(folders(index).folder,folders(index).name);
  if ~isfile(fullfile(path,'result.mat')), continue; end
  saved=load(fullfile(path,'result.mat'),'result');
  if saved.result.swingConstraintsSatisfied, stage6Folder=path; break; end
 end
 assert(~isempty(stage6Folder),'No valid Stage 6 result found.');
end
saved=load(fullfile(stage6Folder,'result.mat'),'result'); seed=saved.result;
assert(seed.swingConstraintsSatisfied,'Stage 7 requires a verified Stage 6 trajectory.');
search=struct('stage7',true,'feasibilityFirst',true,'matchTorqueRate',seed.matchTorqueRate,...
 'matchFootVelocity',seed.matchFootVelocity,'outputFolder',outputFolder);
[result,folder]=run_stage4_swing_optimization(seed.stanceFolder,maxIterations,true,seed,[],seed.matchFootAcceleration,search);
result.stage6Folder=stage6Folder;
save(fullfile(folder,'result.mat'),'result');
fid=fopen(fullfile(folder,'report.txt'),'w');
cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'Stage 7 joint optimization\nStage 6: %s\nValid: %d\nMax violation: %.12g\n',...
 stage6Folder,result.swingConstraintsSatisfied,result.maxViolation);
fprintf(fid,'Stage 1 target speed [m/s]: %.12g\nSpeed [m/s]: %.12g\nCoT: %.12g\n',...
 result.targetStage1Speed,result.speed,result.cot);
fprintf(fid,'Peak body constraint moment [Nm]: %.12g\nNormalized moment cost: %.12g\nObjective: %.12g\n',...
 result.peakBodyMoment,result.normalizedMomentCost,result.cost);
end
