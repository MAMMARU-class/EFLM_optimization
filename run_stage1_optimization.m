function [result,folder]=run_stage1_optimization(overrides)
% Stage1: independent stance time, shared x/z controls and zero net Fx impulse.
% Resume with struct('resumeFolder',folder). Before narrow search begins,
% broadStarts, localStarts and narrowCenterCount can be changed.
% Use finishBroadEarly=true to continue from completed broad chunks.
% run_stage1_optimization('both') shares every start between spring and rigid.
if nargin>0 && (ischar(overrides) || isstring(overrides))
    overrides=struct('mode',char(overrides));
end
both=nargin>0 && isfield(overrides,'mode');
if both
    assert(strcmpi(overrides.mode,'both'),'Expected mode ''both''.');
    overrides=rmfield(overrides,'mode');
elseif nargin>0 && isfield(overrides,'resumeFolder') && ~isempty(overrides.resumeFolder)
    both=isfile(fullfile(overrides.resumeFolder,'both.mat'));
end
if nargin<1 || (isstruct(overrides) && isscalar(overrides) && ...
        (both || isfield(overrides,'springEnabled') || isfield(overrides,'legCount') || ...
         isfield(overrides,'adaptiveSwing') || isfield(overrides,'flightTime') || ...
         isfield(overrides,'diagnosticLogging')) && ...
        (~isfield(overrides,'resumeFolder') || isempty(overrides.resumeFolder)))
    requested=struct;
    if nargin>0, requested=overrides; end
    overrides=struct;
    % Each basic parameter is [lower, upper, initial].
    overrides.vx0 = [3.5, 7.0, 4.0];          % initial horizontal speed [m/s]
    overrides.thetaL = deg2rad([25,50,30]);   % initial leg angle [rad]
    overrides.r0 = [0.22,0.30,0.26];          % initial leg length [m]
    overrides.stanceTime = [0.001,0.15,0.10];  % independent stance time [s]
    overrides.flightTime = [0.001,0.15,0.05]; % ballistic T_fl [lower, upper, reference], s

    % Both axes use the same basis and zero endpoint forces.
    overrides.controlCount = 11;
    overrides.simplifiedSwingStarts = 500;
    % mu=0.4 in robot_parameters; Fx limits follow the vertical controls.

    overrides.broadStarts = 500000;
    overrides.localStarts = 10000;           % starts per narrow search box
    overrides.narrowCenterCount = 3;         % maximum number of disjoint narrow boxes
    overrides.save_interval = 2000;          % completed starts per checkpoint
    overrides.swingCheckInterval = 5000;    % completed starts per swing check
    overrides.initialSwingCheckInterval = 1000; % single-model runs only, until first verified swing
    overrides.resumeFolder = '';
    overrides.nodes = 121;                   % broad stance evaluation nodes
    overrides.narrowNodes = 1201;
    overrides.finalNodes = 1201;
    overrides.useParallel = true;
    overrides.parallelWorkers = 20;
    overrides.localRadius = 0.15;            % normalized narrow-box radius
    overrides.narrowStartRadius = 0.03;      % normalized radius for narrow starts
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
    overrides.objectiveKind = 'speed_target_min_cot';
    overrides.targetSpeed = 18.6;               % target mean speed [m/s]
    overrides.targetCoT = 0.5;               % CoT normalization reference
    overrides.w1 = 100;
    overrides.w2 = 1;
    overrides.video = true;
    overrides.springEnabled = true;         % false fixes the spring link at its reference length
    overrides.startRecovery = true;         % LSQ -> slack recovery -> performance
    overrides.startRecoveryIterations = 20;
    overrides.startTorqueScreen = false;    % repair torque violations instead of redrawing
    overrides.legCount = 2;                  % 1 or 2; two legs double the model mass
    overrides.adaptiveSwing = true;         % enable with legCount=2
    for name=fieldnames(requested)'
        overrides.(name{1})=requested.(name{1});
    end
end
if isfield(overrides,'adaptiveSwing') && isequal(overrides.adaptiveSwing,true) && ...
        (~isfield(overrides,'resumeFolder') || isempty(overrides.resumeFolder))
    if ~isfield(requested,'save_interval'), overrides.save_interval=2000; end
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
if both
    [result,folder]=run_grf_both(overrides,root);
else
    [result,folder]=run_grf_optimization(overrides,root);
end
end
