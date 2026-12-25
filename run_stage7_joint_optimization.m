function [result,folder]=run_stage7_joint_optimization(stage6Folder,maxIterations,outputFolder,allowRecoverySeed)
if nargin<4, allowRecoverySeed=false; end
% Joint stance/swing forward dynamics, seeded by an existing Stage 6 motion.
if nargin<2 || isempty(maxIterations), maxIterations=500; end
if nargin<3, outputFolder=''; end
validateattributes(maxIterations,{'numeric'},{'scalar','integer','nonnegative','finite'});
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'));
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
if ~seed.swingConstraintsSatisfied
 assert(allowRecoverySeed && isfield(seed,'trajectory') && ...
  (~isfield(seed,'swingTorqueControls') || all(isfinite(seed.swingTorqueControls),'all')) && ...
  all(isfinite(seed.trajectory.torque),'all') && all(isfinite(seed.trajectory.state),'all') && ...
  all(any(seed.trajectory.state~=0,2)) && abs(seed.trajectory.time(end)-seed.swingTime)<1e-10,...
  'Stage 7 recovery requires a complete, finite Stage 6 trajectory.');
end
[result,folder]=optimize_forward_gait(seed,7,maxIterations,outputFolder,10);
result.stage6Folder=stage6Folder;
result.stage6Valid=seed.swingConstraintsSatisfied;
save(fullfile(folder,'result.mat'),'result');
fid=fopen(fullfile(folder,'report.txt'),'w');
cleanup=onCleanup(@()fclose(fid));
fprintf(fid,'Stage 6 seed valid: %d\n',result.stage6Valid);
fprintf(fid,'Stage 7 joint optimization\nStage 6: %s\nValid: %d\n',...
 stage6Folder,result.swingConstraintsSatisfied);
fprintf(fid,'Stage 1 target speed [m/s]: %.12g\n',result.targetStage1Speed);
write_gait_summary(fid,result.speed,result.cot,result.maxViolation,result.stanceTime,...
 result.flightTime,result.vx0,result.thetaL,result.r0);
fprintf(fid,'Peak body constraint moment [Nm]: %.12g\nNormalized moment cost: %.12g\nObjective: %.12g\n',...
 result.peakBodyMoment,result.normalizedMomentCost,result.cost);
fprintf(fid,'Swing minus stance [Nm] (hip, knee) at liftoff: %.9g %.9g, touchdown: %.9g %.9g\n',result.endpointTorqueJump.');
fprintf(fid,'Normalized torque jump cost: %.12g (weight %.9g)\n',result.torqueJumpCost,result.torqueJumpWeight);
end
