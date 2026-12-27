function [cfg,p]=grf_optimization_settings(overrides)
% Periodic gait optimization settings.
cfg=optimization_settings(); p=robot_parameters();
cfg=rmfield(cfg,{'startsPerK','minimumStance','minimumFlight',...
 'grfXN','grfZN','grfXBetaStart','grfXBetaEnd','grfZBetaStart','grfZBetaEnd',...
 'restrictGrfK','grfKSelection'});
cfg.layoutVersion=4; cfg.curveType='bspline'; cfg.controlCount=11;
cfg.lower=[1 deg2rad(40) .26 .05 .3];
cfg.upper=[3.5 deg2rad(65) .33 .25 .6];
cfg.initial=[1 deg2rad(50) .30 .15 .5];
cfg.minGaitDuration=.25; cfg.broadStarts=200000; cfg.localStarts=10000;
cfg.narrowCenterCount=3;
cfg.springEnabled=true;
cfg.diagnosticLogging=false; % Compact evaluation and iteration diagnostics per trial.
cfg.diagnosticFullResults=false; % Opt in to large per-evaluation trajectory records.
cfg.startRecovery=true;
cfg.startTorqueScreen=false;
cfg.startRecoveryIterations=20;
cfg.legCount=1;
cfg.adaptiveSwing=false;
cfg.swingReference=.08; cfg.swingLower=.001;
cfg.adaptiveFlightTime=true;
cfg.initialSwingCheckInterval=1000;
cfg.swingUpper=.2;
cfg.simplifiedSwingStarts=500;
cfg.multibodySwingStarts=1000;
cfg.narrowStartRadius=0.03; % Fraction of the full scaled range used for starts.
cfg.minimumInteriorSpringDisplacement=0; % m; allow the preload stop throughout stance
cfg.save_interval=2000; cfg.narrowNodes=1201; cfg.parallelWorkers=20;
cfg.swingCheckInterval=5000;
cfg.startMaxAttempts=10000;
cfg.w1=100; cfg.w2=1; cfg.targetSpeed=6; cfg.targetCoT=.5;
cfg.objectiveKind='speed_target_min_cot';
cfg.model='stage1_point_mass';
cfg.method='independent_stance_time_bspline';
basic={'vx0','thetaL','r0','stanceTime','duty'};
if isfield(overrides,'flightTime')
 flight=overrides.flightTime;
 validateattributes(flight,{'numeric'},{'row','numel',3,'real','finite','positive'});
 assert(flight(1)<flight(3) && flight(3)<flight(2),...
  'flightTime must contain [lower, upper, initial] with lower < initial < upper.');
 assert(isfield(overrides,'adaptiveSwing') && overrides.adaptiveSwing,...
  'flightTime requires adaptiveSwing=true.');
 overrides.swingLower=flight(1); overrides.swingUpper=flight(2);
 overrides.swingReference=flight(3);
 overrides=rmfield(overrides,'flightTime');
end
for j=1:numel(basic)
 name=basic{j};
 if ~isfield(overrides,name), continue; end
 v=overrides.(name); validateattributes(v,{'numeric'},{'row','numel',3,'real','finite'});
 cfg.lower(j)=v(1); cfg.upper(j)=v(2); cfg.initial(j)=v(3);
 overrides=rmfield(overrides,name);
end
protected={'lower','upper','initial','index','layoutVersion','curveType','model','method',...
 'stanceScale','minimumStance','minimumFlight','grfXN','grfZN','grfKSelection',...
 'restrictGrfK','grfXBetaStart','grfXBetaEnd','grfZBetaStart','grfZBetaEnd','startsPerK'};
for name=fieldnames(overrides)'
 if ~isfield(cfg,name{1}) || ismember(name{1},protected)
  error('EFLM:UnknownSetting','Unsupported setting for layout 4: %s',name{1});
 end
 cfg.(name{1})=overrides.(name{1});
end
if ~(ischar(cfg.objectiveKind) || (isstring(cfg.objectiveKind) && isscalar(cfg.objectiveKind)))
 error('EFLM:ObjectiveKind','objectiveKind must be a scalar string or character vector.');
end
cfg.objectiveKind=char(cfg.objectiveKind);
if ~ismember(cfg.objectiveKind,{'speed_cot_targets','speed_cot_tradeoff','speed_target_min_cot','maximize_speed'})
 error('EFLM:ObjectiveKind','Unknown objectiveKind: %s',cfg.objectiveKind);
end
for name={'controlCount','broadStarts','localStarts','narrowCenterCount','save_interval','swingCheckInterval','initialSwingCheckInterval','nodes','narrowNodes','finalNodes','parallelWorkers','startMaxAttempts'}
 validateattributes(cfg.(name{1}),{'numeric'},{'scalar','finite','integer','positive'});
end
assert(cfg.controlCount>=4 && min([cfg.nodes cfg.narrowNodes cfg.finalNodes])>=3,'Invalid discretization.');
validateattributes(cfg.narrowStartRadius,{'numeric'},{'scalar','real','finite','positive','<=',cfg.localRadius});
if cfg.adaptiveSwing && cfg.adaptiveFlightTime
 cfg.minGaitDuration=0; % no minimum cycle duration for direct flight-time search
else
 validateattributes(cfg.minGaitDuration,{'numeric'},{'scalar','finite','positive'});
end
validateattributes(cfg.springEnabled,{'logical'},{'scalar'});
validateattributes(cfg.startRecovery,{'logical'},{'scalar'});
validateattributes(cfg.startTorqueScreen,{'logical'},{'scalar'});
validateattributes(cfg.diagnosticFullResults,{'logical'},{'scalar'});
validateattributes(cfg.startRecoveryIterations,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(cfg.diagnosticLogging,{'logical'},{'scalar'});
validateattributes(cfg.legCount,{'numeric'},{'scalar','integer','>=',1,'<=',2});
p=apply_hip_motor_mass(p,cfg.legCount);
if ~cfg.springEnabled, cfg.model='stage1_point_mass_rigid'; end
validateattributes(cfg.minimumInteriorSpringDisplacement,{'numeric'},{'scalar','real','finite','>=',0,'<=',p.smax});
if any(cfg.lower>=cfg.upper) || any(cfg.initial<cfg.lower | cfg.initial>cfg.upper) || ...
 cfg.lower(1)<=0 || cfg.lower(3)<=0 || cfg.lower(4)<=0 || ...
 (~cfg.adaptiveSwing && (cfg.lower(5)<=0 || cfg.upper(5)>=1)) || ...
 (~cfg.adaptiveSwing && cfg.upper(4)/cfg.lower(5)<cfg.minGaitDuration)
 error('EFLM:Bounds','Invalid basic/timing bounds.');
end
if ~cfg.adaptiveSwing && cfg.initial(4)/cfg.initial(5)<cfg.minGaitDuration
 error('EFLM:Bounds','Initial stanceTime/duty must meet minGaitDuration.');
end
n=cfg.controlCount-2;
validateattributes(cfg.adaptiveSwing,{'logical'},{'scalar'});
if cfg.adaptiveSwing
 assert(cfg.legCount==2,'Adaptive swing requires alternating two-leg timing.');
 validateattributes(cfg.swingReference,{'numeric'},{'scalar','finite','positive'});
 validateattributes(cfg.swingUpper,{'numeric'},{'scalar','finite','>',cfg.swingReference});
 for name={'simplifiedSwingStarts','multibodySwingStarts'}
  validateattributes(cfg.(name{1}),{'numeric'},{'scalar','finite','integer','positive'});
 end
 cfg.lower(5)=cfg.swingLower; cfg.upper(5)=cfg.swingUpper; cfg.initial(5)=cfg.swingReference;
 cfg.model=[cfg.model '_adaptive_swing'];
end
cfg.index=struct('r0',3,'stanceTime',4,'fx',6:5+n,'fz',6+n:5+2*n);
cfg.variableNames=basic;
cfg.variableNames{4}='T_st';
if cfg.adaptiveSwing, cfg.variableNames{5}='flightTime'; end
for j=1:n, cfg.variableNames{end+1}=sprintf('FxControl%d',j); end
for j=1:n, cfg.variableNames{end+1}=sprintf('FzShapeControl%d',j); end
op=spline_operators(cfg.controlCount,1); w=op.I(2:end-1);
assert(all(w>0),'Interior basis integrals must be positive.');
% Redundant finite box for normalized fmincon coordinates. The actual limit
% is ALWAYS |Fx_i|<=mu*Az*fz_i, and is not an independent force restriction.
minimumDuty=cfg.lower(5);
if cfg.adaptiveSwing, minimumDuty=2*cfg.lower(4)/(cfg.lower(4)+cfg.swingUpper); end
if cfg.adaptiveSwing && cfg.adaptiveFlightTime
 minimumDuty=cfg.lower(4)/(cfg.lower(4)+cfg.swingUpper);
end
bound=p.frictionCoefficient*p.m*p.g./(minimumDuty*w);
cfg.lower=[cfg.lower,-bound,zeros(1,n)];
cfg.upper=[cfg.upper,bound,ones(1,n)];
cfg.initial=[cfg.initial,zeros(1,n),ones(1,n)/n];
cfg.constraintChannelCount=14;
cfg.shapeConstraintCount=2*n;
end
