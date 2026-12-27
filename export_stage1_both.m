function [result,folder]=export_stage1_both(folder)
% Export both models into the selected run, defaulting to the latest run.
if nargin==0 || strlength(string(folder))==0
 root=fullfile(fileparts(mfilename('fullpath')),'_logs','stage1_point_mass_both');
 runs=dir(fullfile(root,'20*','both.mat'));
 assert(~isempty(runs),'No Stage 1 both run found in %s.',root);
 paths=sort(string({runs.folder}),'descend');
 folder=paths(1);
end
assert(isfile(fullfile(folder,'both.mat')),'Select the run folder containing both.mat.');
[result,folder]=export_stage1_checkpoint_best(folder);
end
