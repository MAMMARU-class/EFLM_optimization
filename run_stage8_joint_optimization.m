function [results,folders]=run_stage8_joint_optimization(snapshot,model,options)
% Direct Stage 1 -> coupled, torque-driven biped. No Stage 4-7 files required.
arguments
 snapshot (1,1) string
 model (1,1) string {mustBeMember(model,["spring","rigid","both"])}
 options (1,1) struct = struct()
end
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'));
if ~isfolder(snapshot), snapshot=fullfile(root,'_logs','stage1_point_mass_both',snapshot); end
assert(isfolder(snapshot),'Stage 1 snapshot missing: %s',snapshot);
[~,info]=fileattrib(snapshot); snapshot=info.Name;
if ~isfield(options,'logRoot'), options.logRoot=fullfile(root,'_logs'); end
if ~isfield(options,'maxIterations'), options.maxIterations=500; end
if ~isfield(options,'directPerformance'), options.directPerformance=false; end
if ~isfield(options,'resumeStage8'), options.resumeStage8=""; end
validateattributes(options.maxIterations,{'numeric'},{'scalar','integer','nonnegative','finite'});
models=model;
if model=="both", models=["spring","rigid"]; end
results=struct(); folders=struct();
for name=models
 src=fullfile(snapshot,char(name));
 if ~isfile(fullfile(src,'result.mat')), src=snapshot; end
 saved=load(fullfile(src,'result.mat'),'result'); s=saved.result;
 assert(s.valid && s.settings.springEnabled==(name=="spring"),'Invalid or mismatched Stage 1 result: %s',src);
 [sw,origin]=readSwing(s,src);
 a=s.final; b=a.body; T=b.Ts+2*b.Tf;
 assert(abs(sw.t(end)-T)<1e-7 && abs(sw.t(1))<1e-9 && all(isfinite(sw.tau),'all'),...
  'Swing does not match the selected stance.');
 z=zeros(size(b.t));
 stance=struct('time',b.t,'stanceTime',b.Ts,'flightTime',b.Tf,'speed',b.speed,...
  'tau',a.tau,'state',[b.x,b.z,z,a.angles,b.vx,b.vz,z,a.angularVelocity]);
 % Opposite leg has already swung for one flight at stance onset.
 q=interp1(sw.t,[sw.q,sw.qd,sw.springDisplacement,gradient(sw.springDisplacement,sw.t)],b.Tf,'pchip');
 [~,ankle]=eflm_geometry(q(1),q(2),q(5),s.parameters);
 [~,perturbed]=eflm_geometry(q(1),q(2)+1i*1e-20*q(4),q(5)+1i*1e-20*q(6),s.parameters);
 other=[b.x(1);b.z(1);0;q(1:2)';ankle;b.vx(1);b.vz(1);0;q(3:4)';imag(perturbed)/1e-20];
 seed=struct('stanceFolder',src,'springEnabled',s.settings.springEnabled,'stance',stance,...
  'simplified',[],'trajectory',struct('time',sw.t,'torque',sw.tau),...
  'otherInitialState',other,'swingSource',origin);
 folder=fullfile(options.logRoot,'stage1_to_stage8',sprintf('%s_%s',name,...
  char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))));
 mkdir(folder);
 copyfile(src,fullfile(folder,'stage1'));
 if ~isfield(s,'swingSeed') && ~isfield(s,'swing')
  result=s;
  result.swingSeed=sw;
  save(fullfile(folder,'stage1','result.mat'),'result');
 end
 seed.stanceFolder=fullfile(folder,'stage1');
 if ~options.directPerformance && strlength(string(options.resumeStage8))>0
  prior=load(fullfile(string(options.resumeStage8),'best','result.mat'),'result');
  assert(prior.result.stage==8 && prior.result.settings.springEnabled==s.settings.springEnabled,...
   'The saved Stage 8 result belongs to a different model.');
  seed.resumeVariables=prior.result.variables;
  seed.resumeRecovery=true;
 end
 if options.directPerformance
  assert(strlength(string(options.resumeStage8))>0,'Specify resumeStage8 to reuse the previous result.');
  prior=load(fullfile(string(options.resumeStage8),'result.mat'),'result');
  assert(prior.result.stage==8 && prior.result.settings.springEnabled==s.settings.springEnabled,...
   'The saved Stage 8 result belongs to a different model.');
  seed.resumeVariables=prior.result.variables;
  seed.directPerformance=true;
 end
 fprintf('Stage 8 | %s | %s\n',name,folder);
 [r,out]=optimize_forward_gait(seed,8,options.maxIterations,fullfile(folder,'stage8'),1);
 fid=fopen(fullfile(out,'report.txt'),'a');
 fprintf(fid,'Model: %s\nStage 1: %s\nSwing seed: %s\nMass [kg]: %.12g\nObjective: %s\nCost: %.12g\n',...
  name,src,origin,r.modelMass,s.settings.objectiveKind,r.cost);
 fprintf(fid,'Stage 1 objective contribution: %.12g\nBody moment weight: %.12g\nNormalized mean squared body moment: %.12g\nPeak body constraint moment [Nm]: %.12g\n',...
  r.stage1Cost,r.bodyMomentWeight,r.normalizedMomentCost,r.peakBodyMoment);
 fclose(fid);
 fprintf('Stage 8 | %s | valid %d | violation %.6g | speed %.6g | CoT %.6g\n',name,r.valid,r.maxViolation,r.speed,r.cot);
 results.(name)=r; folders.(name)=folder;
end
end

function [sw,origin]=readSwing(s,src)
origin=fullfile(src,'result.mat');
if isfield(s,'swing') && ~isempty(s.swing)
 sw=s.swing.multibody;
elseif isfield(s,'swingSeed')
 sw=s.swingSeed;
else
 % Older paired exports omit the swing after a mass change.
 token=regexp(fileread(fullfile(src,'report.txt')),'(?m)^Source log: ([^\r\n]+)','tokens','once');
 assert(~isempty(token) && isfield(s,'checkpointSource'),'No matching Stage 1 swing source.');
 origin=fullfile(token{1},'checkpoints',regexprep(s.checkpointSource,'_(\d+)\.mat$','_swing_$1.mat'));
 audit=load(origin,'accepted');
 b=audit.accepted.stance.body;
 assert(max(abs([b.Ts,b.Tf,b.speed]-[s.final.body.Ts,s.final.body.Tf,s.final.body.speed]))<1e-6,...
  'Swing checkpoint does not match the exported Stage 1 motion.');
 sw=audit.accepted.swing.multibody;
end
assert(sw.valid,'Invalid Stage 1 multibody swing: %s',origin);
end
