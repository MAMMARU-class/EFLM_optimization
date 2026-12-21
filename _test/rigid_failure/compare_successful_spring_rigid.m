root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
runFolder=fullfile(root,'_logs','stage1_point_mass_adaptive_swing','20261216_200932_173');
saved=load(fullfile(runFolder,'checkpoints','broad_swing_00027.mat'),'accepted');
settings=load(fullfile(runFolder,'settings.mat'));
cfg=settings.cfg; p=settings.p;
a=cfg.lower+saved.accepted.x.*(cfg.upper-cfg.lower);
fprintf('original spring: speed=%.9g, CoT=%.9g, maxViolation=%.9g\n',...
 saved.accepted.stance.body.speed,saved.accepted.stance.cot,saved.accepted.stance.maxViolation);
for enabled=[true false]
 cfg.springEnabled=enabled;
 try
  r=sim_cycle_stage1_point_mass(a,p,build_exact_geometry_cache(p,enabled),cfg,cfg.finalNodes);
  v=max(r.constraintChannels,[],1);
  fprintf('spring=%d maxViolation=%.9g speed=%.9g CoT=%.9g\n',enabled,r.maxViolation,r.body.speed,r.cot);
  fprintf('torque residuals hipUpper kneeUpper hipLower kneeLower: %.9g %.9g %.9g %.9g\n',v(1:4));
  fprintf('max abs torque hip knee: %.9g %.9g\n',max(abs(r.tau),[],1));
 catch e
  fprintf('spring=%d ERROR %s: %s\n',enabled,e.identifier,e.message);
 end
end
