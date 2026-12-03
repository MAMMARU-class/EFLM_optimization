function [result,folder]=run_stage3_swing_motion(overrides)
% Generate swing initial guesses from a completed stage2 sequence.
% Example:
% run_stage3_swing_motion(struct('sourceFolder',stage2Folder,'controlCount',16))
% controlCount is the number of cubic B-spline control points for each of
% leg length and leg angle. It must be an integer >= 6; the default is 12.
if nargin<1
    overrides=struct;
    overrides.sourceFolder='';               % completed stage2 run folder
    overrides.controlCount=12;               % B-spline points per coordinate
    overrides.nodes=121;                     % broad evaluation points
    overrides.narrowNodes=1201;              % narrow evaluation points
    overrides.broadStarts=5000;
    overrides.localStarts=1000;
    overrides.weights=[0 0 1];               % joint acceleration, torque, foot angular momentum
    overrides.useParallel=true;
    overrides.parallelWorkers=20;
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'),fullfile(root,'stage3_swing_motion'));
[result,folder]=main_stage3_swing_motion(overrides,root);
end
