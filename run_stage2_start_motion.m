function [result,folder]=run_stage2_start_motion(overrides)
% Sequential jumps from rest to the touchdown state of a saved B-spline gait.
if nargin<1, overrides=struct; end
validateattributes(overrides,{'struct'},{'scalar'});
if ~isfield(overrides,'resumeFolder') || isempty(overrides.resumeFolder)
    defaults=struct;
    defaults.targetFolder=fullfile(fileparts(mfilename('fullpath')),...
    '_logs','stage1_bspline','20261121_192626_715');
    defaults.duty=[0.4 0.7 0.5];
    defaults.jumpCount=4; % run broad and narrow optimization for each jump
    defaults.r_ref=0.27; % reference initial leg length [m], not a fixed posture
    defaults.controlCount=11; % total per axis (>=4); first two and last fixed
    defaults.broadStarts=20000; % broad starts per jump
    defaults.localStarts=2000;  % narrow starts per jump
    defaults.nodes=1201; % broad-stage evaluation points
    defaults.narrowNodes=1201; % narrow-stage evaluation points
    defaults.save_interval=1000;
    defaults.useParallel=true;
    defaults.parallelWorkers=20;
    defaults.video=true;
    for name=fieldnames(overrides)'
        defaults.(name{1})=overrides.(name{1});
    end
    overrides=defaults;
end

root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'),fullfile(root,'stage2_start_motion'));
[result,folder]=main_stage2_start_motion(overrides,root);
end
