root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
oldFolder=fullfile(root,'_logs','stage1_point_mass_rigid','20261214_115320_967');
old=load(fullfile(oldFolder,'result.mat'));
oldSettings=load(fullfile(oldFolder,'settings.mat'));
newSettings=load(fullfile(root,'_logs','stage1_point_mass_rigid_adaptive_swing','20261217_173706_491','settings.mat'));
a=old.result.bestVariables;
fprintf('stored: valid=%d maxViolation=%.12g speed=%.12g\n',old.result.valid,old.result.final.maxViolation,old.result.final.body.speed);
for mode=1:2
 if mode==1
  cfg=oldSettings.cfg; p=oldSettings.p; x=a; label='old settings';
 else
  cfg=newSettings.cfg; p=newSettings.p; x=a;
  x(5)=old.result.final.body.Tf;
  x(cfg.index.fx)=x(cfg.index.fx)*(p.m/oldSettings.p.m);
  label='current settings, old kinematics, Fx scaled with mass';
 end
 cfg.flightEndpointsOnly=true;
 try
  r=sim_cycle_stage1_point_mass(x,p,build_exact_geometry_cache(p,false),cfg,cfg.finalNodes);
  fprintf('%s: feasible=%d maxViolation=%.12g speed=%.12g Ts=%.12g Tfl=%.12g\n',label,r.maxViolation<=cfg.constraintTolerance,r.maxViolation,r.body.speed,x(4),r.body.Tf);
  fprintf('duration residuals: '); fprintf('%.9g ',r.durationConstraints); fprintf('\n');
  fprintf('max channels: '); fprintf('%.9g ',max(r.constraintChannels,[],1)); fprintf('\n');
 catch e
  fprintf('%s: ERROR %s: %s\n',label,e.identifier,e.message);
 end
end
