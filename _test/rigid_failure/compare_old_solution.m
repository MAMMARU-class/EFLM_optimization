root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
old=load(fullfile(root,'_logs','stage1_point_mass_rigid','20261214_115320_967','result.mat'));
current=load(fullfile(root,'_logs','stage1_point_mass_rigid_adaptive_swing','20261217_173706_491','settings.mat'));
cfg=current.cfg; cfg.flightEndpointsOnly=true; p=current.p;
a=old.result.bestVariables; oldMass=old.result.parameters.m; oldFlight=old.result.final.body.Tf;
names={'hipUpper','kneeUpper','hipLower','kneeLower','hipAngleUpper','kneeAngleUpper','hipAngleLower','kneeAngleLower','springUpper','springLower','hipRPM','kneeRPM','height','toe'};
for massFactor=[1 2]
 p.m=oldMass*massFactor; tab=build_exact_geometry_cache(p,false);
 for flight=[oldFlight .08 .10 .115 .15]
  x=a; x(5)=flight; x(cfg.index.fx)=a(cfg.index.fx)*massFactor;
  try
   r=sim_cycle_stage1_point_mass(x,p,tab,cfg,1201);
   fprintf('massFactor=%g flight=%.9g speed=%.9g violation=%.9g\n',massFactor,flight,r.body.speed,r.maxViolation);
   v=max(r.constraintChannels,[],1); for j=find(v>cfg.constraintTolerance), fprintf(' %s=%.9g',names{j},v(j));end;fprintf('\n');
  catch e, fprintf('ERROR %s\n',e.message);end
 end
end