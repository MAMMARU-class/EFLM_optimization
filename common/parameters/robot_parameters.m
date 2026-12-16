function p = robot_parameters(model)
% Numeric values from sim_env_EFLM_old/parameters (SI, joint-side motors).
if nargin<1, model='point_mass'; end
model=validatestring(model,{'point_mass','multi_body','multi_body_merged_spring'});
p.g=9.81; 


p.L1=.130; 
p.L2=.140; 
p.L3=.135; 
p.L4=.110; 
p.LB=.030; 
p.LD=.023;

p.ks=17430; 
p.preload=3.4; 
p.smax=.015; 
p.damping=0;
p.springStopCoefficient=5e4; % Lower spring stop, N/m^exponent.
p.jointStopCoefficient=100; % Joint stop, Nm/rad^exponent.
p.stopExponent=1.2;
p.frictionCoefficient=0.4; % Static foot-ground friction coefficient.

% Hip limits preserve the 100 deg span of sim_env_EFLM_old (55..155 deg).
p.jointLower = deg2rad([10 16]);
p.jointUpper = deg2rad([110 144]);

p.tauMax=9; 
p.rpmConstant=155; 
p.rpmZero=285;
p.rpmLimit=415;
p.tnSlope=.0692308; 

p.leg=.290;
p.lengthScale=(.25+.34)/2; % Fixed numerical normalization, not optimized r0.
p=multibody_parameters(p,~strcmp(model,'point_mass'),strcmp(model,'multi_body_merged_spring'));
end
