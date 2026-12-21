function [result,folder]=run_stage1_rigid_optimization(overrides)
% Use the same Stage 1 ranges, mass, start counts and objective as spring.
% Optional recovery precedes each local optimization; no trajectory traces.
if nargin<1, overrides=struct; end
if isfield(overrides,'referenceFolder')
 reference=char(overrides.referenceFolder); overrides=rmfield(overrides,'referenceFolder');
 assert(~isfield(overrides,'resumeFolder') || isempty(overrides.resumeFolder),...
  'referenceFolder is for new runs; resumeFolder keeps saved settings.');
 saved=load(fullfile(reference,'settings.mat'),'cfg'); source=saved.cfg;
 inherited=struct;
 names={'vx0','thetaL','r0','stanceTime'};
 for i=1:4, inherited.(names{i})=[source.lower(i),source.upper(i),source.initial(i)]; end
 if source.adaptiveSwing && source.adaptiveFlightTime
  inherited.flightTime=[source.swingLower,source.swingUpper,source.swingReference];
 elseif ~source.adaptiveSwing
  inherited.duty=[source.lower(5),source.upper(5),source.initial(5)];
 else
  error('Legacy swing-time sources must be converted to flight-time settings first.');
 end
 keys={'legCount','adaptiveSwing','adaptiveFlightTime','controlCount','broadStarts','localStarts',...
  'narrowCenterCount','save_interval','swingCheckInterval','initialSwingCheckInterval',...
  'nodes','narrowNodes','finalNodes','parallelWorkers','useParallel','localRadius','narrowStartRadius',...
  'seed','objectiveKind','targetSpeed','targetCoT','w1','w2','maxIterations','maxEvaluations',...
  'constraintTolerance','stepTolerance','algorithm','minGaitDuration','simplifiedSwingStarts',...
  'multibodySwingStarts','startMaxAttempts'};
 for i=1:numel(keys)
  if isfield(source,keys{i}), inherited.(keys{i})=source.(keys{i}); end
 end
 for key=fieldnames(overrides)', inherited.(key{1})=overrides.(key{1}); end
 overrides=inherited;
end
if ~isfield(overrides,'resumeFolder') || isempty(overrides.resumeFolder)
 overrides.springEnabled=false;
 if ~isfield(overrides,'startRecovery'), overrides.startRecovery=true; end
 % Recover torque-violating starts instead of repeatedly discarding them.
 if ~isfield(overrides,'startTorqueScreen'), overrides.startTorqueScreen=~overrides.startRecovery; end
 if ~isfield(overrides,'startRecoveryIterations'), overrides.startRecoveryIterations=20; end
 if ~isfield(overrides,'diagnosticLogging'), overrides.diagnosticLogging=false; end
else
 saved=load(fullfile(overrides.resumeFolder,'settings.mat'),'cfg');
 assert(~saved.cfg.springEnabled,'The resume folder must contain a rigid run.');
end
[result,folder]=run_stage1_optimization(overrides);
end
