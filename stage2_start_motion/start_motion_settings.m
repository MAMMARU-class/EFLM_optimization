function [cfg,p]=start_motion_settings(overrides,root)
[cfg,p]=grf_optimization_settings(struct);
cfg.targetFolder=fullfile(root,'_logs','stage1_bspline','20261121_192626_715');
cfg.initialLegLength=.27; cfg.velocityScale=1;
cfg.deriveInitialHeight=true; cfg.r_ref=.27;
cfg.maximumTakeoffLegLength=.30; % [m], applied to the first two jumps
cfg.automaticTiming=true;
cfg.jumpCount=2;
cfg.stanceTime=[]; cfg.duty=[.3 .6 .5];
cfg.broadStarts=300000; cfg.model='stage2_start_motion';
cfg.motionFunction='prescribed_start_motion'; cfg.objectiveKind='cot_initial_leg_length';
cfg.improvedStartGeneration=true;
allowed={'r_ref','maximumTakeoffLegLength','targetFolder','duty','jumpCount','controlCount','broadStarts','localStarts','save_interval',...
 'nodes','narrowNodes','finalNodes','useParallel','parallelWorkers','seed','localRadius',...
 'maxIterations','maxEvaluations','constraintTolerance','stepTolerance','video','evaluationSeconds','startMaxAttempts'};
for name=fieldnames(overrides)'
 if ~ismember(name{1},allowed), error('EFLM:Setting','Unknown stage2 option: %s',name{1}); end
 cfg.(name{1})=overrides.(name{1});
end
for name={'duty'}
 v=cfg.(name{1}); validateattributes(v,{'numeric'},{'row','numel',3,'finite','positive'});
 assert(v(1)<v(2) && v(3)>=v(1) && v(3)<=v(2),'Invalid timing bounds.');
end
assert(cfg.duty(2)<1,'Duty must be below 1.');
validateattributes(cfg.r_ref,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.maximumTakeoffLegLength,{'numeric'},{'scalar','real','finite','positive'});
validateattributes(cfg.controlCount,{'numeric'},{'scalar','real','finite','integer','>=',4});
validateattributes(cfg.jumpCount,{'numeric'},{'scalar','real','finite','integer','positive'});
for name={'broadStarts','localStarts','save_interval','nodes','narrowNodes','finalNodes','parallelWorkers','startMaxAttempts'}
 validateattributes(cfg.(name{1}),{'numeric'},{'scalar','integer','positive'});
end
s=load(fullfile(cfg.targetFolder,'result.mat'),'result'); targetResult=s.result;
assert(targetResult.valid,'Target gait must be feasible.');
assert(isfield(targetResult.final.body,'grf') && strcmp(targetResult.final.body.grf.kind,'bspline'),...
 'Target must be a B-spline result.');
p=targetResult.parameters; b=targetResult.final.body;
cfg.target=struct('z',b.z(1),'vx',b.vx(1),'vz',b.vz(1),'xRelative',b.x(1),...
 'jointAngles',targetResult.final.angles(1,:));
% Build only an internal union of the per-jump ranges for force-control
% scaling. No manually selected stance-time envelope is imposed.
finalAngle=atan2(-cfg.target.xRelative,cfg.target.z);
reachCeiling=p.L1+p.L2+p.L4-p.LB;
previewRanges=zeros(cfg.jumpCount,3);
for step=1:cfg.jumpCount
 vx0=cfg.target.vx*(step-1)/cfg.jumpCount;
 vz0=cfg.target.vz; if step==1, vz0=0; end
 targetZ=cfg.target.z;
 if step<cfg.jumpCount
  targetZ=reachCeiling*cos(finalAngle*step/cfg.jumpCount);
 end
 timing=start_jump_timing_bounds(p,cfg,vx0,vz0,...
  cfg.target.vx*step/cfg.jumpCount,cfg.target.vz,targetZ);
 previewRanges(step,:)=timing.stance;
end
cfg.stanceTime=[min(previewRanges(:,1)),max(previewRanges(:,2)),...
 previewRanges(end,3)];
nv=cfg.controlCount-3;
cfg.index=struct('fx',3:2+nv,'fz',3+nv:2+2*nv);
op=spline_operators(cfg.controlCount,1);
maxT=cfg.stanceTime(2)/cfg.duty(1);
bound=p.frictionCoefficient*p.m*(p.g*maxT+abs(cfg.target.vz))/...
 (cfg.stanceTime(1)*min(op.I(3:end-1)));
cfg.lower=[cfg.stanceTime(1),cfg.duty(1),-bound*ones(1,nv),zeros(1,nv)];
cfg.upper=[cfg.stanceTime(2),cfg.duty(2),bound*ones(1,nv),ones(1,nv)];
cfg.initial=[cfg.stanceTime(3),cfg.duty(3),zeros(1,nv),ones(1,nv)/nv];
cfg.variableNames={'T_st','duty'};
for i=2:cfg.controlCount-2, cfg.variableNames{end+1}=sprintf('FxControl%d',i); end
for i=2:cfg.controlCount-2, cfg.variableNames{end+1}=sprintf('FzShapeControl%d',i); end
cfg.minimumNecessaryTime=(abs(cfg.target.vx)/p.frictionCoefficient-cfg.target.vz)/p.g;
cfg.shapeConstraintCount=3*cfg.controlCount; cfg.constraintChannelCount=14;
end
