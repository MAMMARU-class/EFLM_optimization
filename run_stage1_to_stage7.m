function [pipeline,folder]=run_stage1_to_stage7(model,options)
% Export the latest Stage 1 winner and run Stages 4, 5, 6 and 7.
if nargin<1, model='spring'; end
if nargin<2, options=struct; end
[pipeline,folder]=run_stage1_to_stage6(model,options,7);
end
