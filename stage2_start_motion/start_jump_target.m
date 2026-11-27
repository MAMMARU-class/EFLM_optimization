function target=start_jump_target(cfg,step)
% Intermediate landing angle follows the schedule; reverse stage2 replaces
% its length with the next optimized jump's derived initial length.
validateattributes(step,{'numeric'},{'scalar','integer','>=',1,'<=',cfg.jumpCount});
target=cfg.target;
target.vx=cfg.target.vx*step/cfg.jumpCount;
finalAngle=atan2(-cfg.target.xRelative,cfg.target.z);
if step<cfg.jumpCount
 nextAngle=finalAngle*step/cfg.jumpCount;
 target.xRelative=-cfg.initialLegLength*sin(nextAngle);
 target.z=cfg.initialLegLength*cos(nextAngle);
 target.legAngle=nextAngle;
 target.legLength=cfg.initialLegLength;
 target.jointAngles=[]; % Intermediate joint pose is solved from exact geometry.
else
 target.legAngle=finalAngle;
 target.legLength=hypot(cfg.target.xRelative,cfg.target.z);
end
end
