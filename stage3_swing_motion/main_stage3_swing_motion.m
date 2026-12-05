function [result,folder]=main_stage3_swing_motion(overrides,root)
cfg=struct('sourceFolder','','controlCount',12,'nodes',121,'narrowNodes',1201,'finalNodes',1201,...
 'broadStarts',5000,'localStarts',1000,'localRadius',.15,'seed',20261127,...
 'useParallel',true,'parallelWorkers',20,...
 'footMass',1,'weights',[0 0 1],'minimumHeight',0,'maxIterations',300,...
 'maxEvaluations',20000,'constraintTolerance',1e-5);
for f=fieldnames(overrides)'
 assert(isfield(cfg,f{1}),'Unknown stage3 option: %s',f{1}); cfg.(f{1})=overrides.(f{1});
end
assert(~isempty(cfg.sourceFolder),'Specify sourceFolder: a completed stage2 run folder.');
validateattributes(cfg.controlCount,{'numeric'},{'scalar','integer','>=',6});
validateattributes(cfg.footMass,{'numeric'},{'scalar','positive','finite'});
validateattributes(cfg.weights,{'numeric'},{'row','numel',3,'nonnegative','finite'});
for name={'nodes','narrowNodes','finalNodes'}, validateattributes(cfg.(name{1}),{'numeric'},{'scalar','integer','>=',7}); end
for name={'broadStarts','localStarts'}, validateattributes(cfg.(name{1}),{'numeric'},{'scalar','integer','positive','finite'}); end
s=load(fullfile(cfg.sourceFolder,'result.mat'),'result'); sequence=s.result;
assert(sequence.valid,'Stage2 sequence must be feasible and complete.');
t=load(fullfile(sequence.settings.targetFolder,'result.mat'),'result'); gait=t.result;
assert(gait.valid,'Target periodic gait must be feasible.');
jumps=sequence.jumps; p=gait.parameters;
prepare_optimization_pool(cfg);
folder=fullfile(root,'_logs','stage3_swing_motion',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder); save(fullfile(folder,'settings.mat'),'cfg','p');
result=struct('settings',cfg,'parameters',p,'sourceFolder',cfg.sourceFolder,'swings',{{}},'valid',true);
% Last entry is the periodic gait's own flight, returning to its initial stance.
motions=[jumps(:);{gait}];
for i=1:numel(motions)
 current=motions{i}; next=gait;
 if i<numel(jumps), next=jumps{i+1}; end
 fprintf('Swing %d/%d: optimizing %d controls per coordinate\n',i,numel(motions),cfg.controlCount);
 one=optimize_swing_guess(current.final,next.final,p,cfg);
 result.swings{i}=one; result.valid=result.valid && one.valid;
 save(fullfile(folder,'result.mat'),'result');
 label=sprintf('Start jump %d',i);
 if i>numel(jumps), label='Periodic gait'; end
 save_swing_outputs(one,current,next,p,fullfile(folder,sprintf('jump_%03d',i)),label);
 fprintf('  max violation %.4g; valid %d\n',one.maxViolation,one.valid);
end
if result.valid, render_swing_sequence(folder); end
end
