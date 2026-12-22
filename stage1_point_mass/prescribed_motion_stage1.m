function b = prescribed_motion_stage1(a,p,n,cfg)
if isfield(cfg,'motionFunction')
 b=feval(cfg.motionFunction,a,p,n,cfg); return;
end
if isfield(cfg,'layoutVersion') && cfg.layoutVersion==4
 b=prescribed_grf_motion(a,p,n,cfg); return;
end
if isfield(cfg,'layoutVersion') && cfg.layoutVersion==3
 b=prescribed_legacy_grf_motion(a,p,n,cfg); return;
end
error('EFLM:UnsupportedLayout','Restore compatible code from Git history for this layout.');
end
