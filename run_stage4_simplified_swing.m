function [result,folder]=run_stage4_simplified_swing(stanceFolder,controlCount,maxIterations,search)
% Find a geometric swing with the stance endpoint derivatives prescribed.
if nargin<1, stanceFolder=[]; end
if nargin<2, controlCount=21; end
if nargin<3, maxIterations=100; end
if nargin<4, search=[]; end
validateattributes(controlCount,{'numeric'},{'scalar','integer','>=',7});
[result,folder]=run_stage4_swing_optimization(stanceFolder,maxIterations,false,[],controlCount,true,search);
end
