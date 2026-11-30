function [result,folder] = main_stage1_point_mass(overrides)
if nargin<1, overrides=struct; end
root=fileparts(fileparts(mfilename('fullpath')));
addpath(root);
[result,folder]=run_stage1_optimization(overrides);
end
