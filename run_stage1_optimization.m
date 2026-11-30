function [result,folder]=run_stage1_optimization(overrides)
% Stage1: independent stance time, shared x/z controls and zero net Fx impulse.
% Resume with struct('resumeFolder',folder); optionally 'finishBroadEarly',true.
if nargin<1
    overrides=struct;
    % Each basic parameter is [lower, upper, initial].
    overrides.vx0 = [3.0, 10.0, 1.0];         % initial horizontal speed [m/s]
    overrides.thetaL = deg2rad([35,65,50]);   % initial leg angle [rad]
    overrides.r0 = [0.24,0.33,0.30];          % initial leg length [m]
    overrides.stanceTime = [0.05,0.25,0.15];  % independent stance time [s]
    overrides.duty = [0.3,0.6,0.5];           % D = T_st / T
    overrides.minGaitDuration = 0.25;        % minimum T_st + T_fl [s]
    overrides.minimumInteriorSpringDisplacement = 1e-4; % 0.1 mm, central 90% of stance

    % Both axes use the same basis and zero endpoint forces.
    overrides.controlCount = 11;
    % mu=0.4 in robot_parameters; Fx limits follow the vertical controls.

    overrides.broadStarts = 500000;
    overrides.localStarts = 20000;
    overrides.save_interval = 2000;          % completed starts per checkpoint
    overrides.resumeFolder = '';
    overrides.nodes = 121;                   % broad stance evaluation nodes
    overrides.narrowNodes = 1201;
    overrides.finalNodes = 1201;
    overrides.useParallel = true;
    overrides.parallelWorkers = 20;
    overrides.localRadius = 0.15;            % normalized narrow-box radius
    overrides.seed = 20261103;

    % Cost function (objectiveKind):
    %   'maximize_speed': J = -(distance / period)^2 = -meanSpeed^2.
    %     Minimizing J maximizes the cycle-average speed. CoT is not penalized.
    %   'speed_cot_targets':
    %     J = w1*((meanSpeed-targetSpeed)/targetSpeed)^2 ...
    %       + w2*((CoT-targetCoT)/targetCoT)^2.
    %     Minimizing J approaches both targets with their relative weights.
    %   'speed_cot_tradeoff': J = -w1*meanSpeed/speedRef + w2*CoT/cotRef.
    %     Larger speed and smaller CoT reduce J; reference values only set scale.
    %   'speed_target_min_cot': J = w1*(meanSpeed-targetSpeed)^2 + w2*CoT.
    %     Approaches targetSpeed while minimizing CoT; it does not enforce a speed floor.
    overrides.objectiveKind = 'maximize_speed';
    overrides.targetSpeed = 4;               % speed normalization reference [m/s]
    overrides.targetCoT = 0.3;               % CoT normalization reference
    overrides.w1 = 5;
    overrides.w2 = 1;
    overrides.video = true;
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
[result,folder]=run_grf_optimization(overrides,root);
end
