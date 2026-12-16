function comparison=compare_stage4_integration(folder)
% Compare two time-integration checks against the same saved stance solution.
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'),...
 fullfile(root,'stage4_1_multi_body_stance'));
file=fullfile(folder,'result.mat'); saved=load(file,'result'); r=saved.result;
clock=tic;
prescribed=sim_cycle_stage4(r.bestVariables,r.parameters,r.settings,r.dense.state(1,4:6));
prescribedSeconds=toc(clock);
clock=tic;
replay=[]; replayError='';
try
 replay=verify_stage4_forward(file);
catch exception
 replayError=exception.message;
end
replaySeconds=toc(clock);
comparison=struct('prescribed',prescribed,'prescribedSeconds',prescribedSeconds,...
 'replay',replay,'replaySeconds',replaySeconds,'replayError',replayError);
save(fullfile(folder,'integration_comparison.mat'),'comparison');
fid=fopen(fullfile(folder,'integration_report.txt'),'w');
guard=onCleanup(@()fclose(fid));
fprintf(fid,'Prescribed-GRF integration\nCompleted: %d\nElapsed [s]: %.9g\n',prescribed.completed,prescribedSeconds);
if isfield(prescribed,'time'), fprintf(fid,'Final integration time [s]: %.9g\n',prescribed.time(end)); end
fprintf(fid,'Planned stance [s]: %.9g\n%s\n',r.dense.body.Ts,prescribed.error);
fprintf(fid,'\nTorque-driven forward replay\nElapsed [s]: %.9g\n',replaySeconds);
if isempty(replay)
 fprintf(fid,'Replay failed: %s\n',replayError);
 return;
end
fprintf(fid,'Final time [s]: %.9g\n',replay.time(end));
fprintf(fid,'Hip error [m]: %.9g\nJoint error [rad]: %.9g\nGRF error [N]: %.9g\nMaximum friction excess [N]: %.9g\n',...
 replay.maxHipError,replay.maxJointError,replay.maxForceError,replay.maximumFrictionExcess);
end
