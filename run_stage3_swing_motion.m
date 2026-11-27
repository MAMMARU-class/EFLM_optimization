function [result,folder]=run_stage3_swing_motion(overrides)
% Generate swing initial guesses from a completed stage2 sequence.
if nargin<1, overrides=struct; end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'),fullfile(root,'stage3_swing_motion'));
[result,folder]=main_stage3_swing_motion(overrides,root);
end
