function [result,folder]=run_stage4_collocation(sourceFolder,n,maxIter,warmFile,refinementGrid,variableMode,springDegree,massModel,objectiveMode)
% Solve inverse stance dynamics on a grid, then verify between grid points.
root=fileparts(mfilename('fullpath'));
if nargin<1 || isempty(sourceFolder), sourceFolder=fullfile(root,'_logs','stage1_point_mass','20261122_170947_000'); end
if nargin<2, n=33; end
if nargin<3, maxIter=150; end
if nargin<6, variableMode='all'; end
variableMode=validatestring(variableMode,{'controls','all','start_locked','start_motion_locked'});
if nargin<7, springDegree=3; end
springDegree=validatestring(num2str(springDegree),{'3','4'});
springDegree=str2double(springDegree);
if nargin<8, massModel='multi_body'; end
massModel=validatestring(massModel,{'multi_body','multi_body_merged_spring'});
validateattributes(n,{'numeric'},{'scalar','integer','>=',5});
validateattributes(maxIter,{'numeric'},{'scalar','integer','positive'});
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'),fullfile(root,'stage4_1_multi_body_stance'));
data=load(fullfile(sourceFolder,'result.mat'),'result'); seed=data.result;
p=robot_parameters(massModel); cfg=seed.settings;
assert(seed.valid && cfg.layoutVersion==4,'A feasible layout-4 seed is required.');
if nargin<9, objectiveMode='tradeoff'; end
objectiveMode=validatestring(objectiveMode,{'tradeoff','stage1'});
if strcmp(objectiveMode,'tradeoff')
 cfg.objectiveKind='speed_cot_tradeoff'; cfg.targetSpeed=6; cfg.targetCoT=.5; cfg.w1=5; cfg.w2=1;
elseif ~isfield(cfg,'objectiveKind')
 cfg.objectiveKind='speed_cot_targets'; % Legacy Stage 1 settings use this cost implicitly.
end
a=seed.bestVariables(:)'; a(cfg.index.fx)=a(cfg.index.fx)*p.m/seed.parameters.m;
lo=cfg.lower; width=cfg.upper-lo; nVar=numel(lo);
nk=n+2;
x=[(a-lo)./width,repmat(.03,1,nk-4)];
if nargin>=4 && ~isempty(warmFile)
 previous=load(warmFile);
 if isfield(previous,'result'), oldX=previous.result.x; else, oldX=previous.x; end
 oldDegree=3;
 if isfield(previous,'result') && isfield(previous.result,'springDegree'), oldDegree=previous.result.springDegree; end
 if isfield(previous,'springDegree'), oldDegree=previous.springDegree; end
 if numel(oldX)-nVar+4==nk && oldDegree==springDegree
  x=oldX;
 else
  sample=linspace(0,1,201)';
  oldMesh=stage4_spring_mesh(numel(oldX)-nVar+4,sample,oldDegree);
  newMesh=stage4_spring_mesh(nk,sample,springDegree);
  oldShape=oldMesh.B(:,3:end-2)*oldX(nVar+1:end)';
  newControls=lsqnonneg(newMesh.B(:,3:end-2),oldShape);
  x=[oldX(1:nVar),newControls'];
 end
end
x=min(1,max(0,x));
active=[cfg.index.fx,cfg.index.fz,nVar+1:numel(x)];
if strcmp(variableMode,'all'), active=1:numel(x); end
lockStart=ismember(variableMode,{'start_locked','start_motion_locked'});
if lockStart, active=4:numel(x); end
initialVerticalSpeed=seed.final.body.vz(1);
initialStateTarget=[];
if strcmp(variableMode,'start_motion_locked')
 lockStart=true; active=4:numel(x);
 body=seed.final.body;
 pose=[body.x(1);body.z(1);0;seed.final.angles(1,:)'];
 velocity=[body.vx(1);body.vz(1);0;seed.final.angularVelocity(1,:)'];
 [geometry,jacobian]=kinematics_stage4(pose,p);
 assert(norm([geometry(13:14);geometry(15)-p.L3],inf)<=1e-8 && ...
  norm(jacobian(13:15,:)*velocity,inf)<=1e-7,'Stage 1 endpoint violates the Stage 4 contact or spring conditions.');
 comJacobian=[p.linkMass'*jacobian([1:2:12,17:2:2*numel(p.linkMass)+4],:);p.linkMass'*jacobian([2:2:12,18:2:2*numel(p.linkMass)+4],:)]/p.m;
 targetVelocity=comJacobian*velocity;
 assert(targetVelocity(1)>=lo(1) && targetVelocity(1)<=lo(1)+width(1),...
  'Mapped COM speed is outside the saved Stage 1 bounds.');
 a(1)=targetVelocity(1); initialVerticalSpeed=targetVelocity(2);
 initialStateTarget=[pose;velocity]';
end
fixed=setdiff(1:nVar,active);
template=zeros(size(x));
template(fixed)=(a(fixed)-lo(fixed))./width(fixed);
x(fixed)=template(fixed);
lowerActive=zeros(1,numel(active)); upperActive=ones(size(lowerActive));
breaks=linspace(0,1,nk-springDegree+1)';
grid=sort([breaks;(breaks(1:end-1)+breaks(2:end))/2]);
if nargin>=5 && ~isempty(refinementGrid), grid=unique([grid;refinementGrid(:)]); end
mesh=stage4_spring_mesh(nk,grid,springDegree);
last=[]; cached=[];
passiveTolerance=1e-3; % 0.009 Nm at the passive ankle; checked on the dense grid.
meshTolerance=repmat(0.75*passiveTolerance,numel(mesh.u),1);
if lockStart, meshTolerance([1,end])=passiveTolerance; end
motorMargin=.003;
op=spline_operators(cfg.controlCount,1);
A=zeros(2,numel(x)); A(1,cfg.index.fx)=op.I(2:end-1)/(p.m*p.g); A(2,cfg.index.fz)=1;
rhs=[0;1]-A(:,1:nVar)*lo'; A(:,1:nVar)=A(:,1:nVar).*width;
activeA=A(:,active); activeRhs=rhs-A*template';
options=optimoptions('fmincon','Algorithm','sqp','Display','final','MaxIterations',maxIter,...
 'MaxFunctionEvaluations',20000,'ConstraintTolerance',1e-6,'StepTolerance',1e-9,'FiniteDifferenceStepSize',2e-6);
folder=fullfile(root,'_logs','stage4_collocation',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(folder);
checkpointFolder=fullfile(folder,'checkpoints'); mkdir(checkpointFolder);
save(fullfile(folder,'settings.mat'),'p','cfg','sourceFolder','n','maxIter','grid','passiveTolerance','active','fixed','template','variableMode','springDegree','massModel','objectiveMode','initialVerticalSpeed','initialStateTarget');
phase='recovery';
recoveryClock=tic;
options.OutputFcn=@recordCheckpoint;
x=projectStartVelocity(x);
x=projectHorizontalForce(x);
if lockStart
 reference=seed.final.body;
 u=reference.t/reference.Ts;
 basis=stage4_spring_mesh(nk,u,springDegree);
 springControls=lsqnonneg(basis.B(:,3:end-2),max(0,seed.final.s(:))/p.smax);
 baseline=[(a-lo)./width,min(1,springControls')];
 baseline(fixed)=template(fixed);
 baseline=projectHorizontalForce(projectStartVelocity(baseline));
 baselineEval=evaluate(baseline); warmEval=evaluate(x);
 if baselineEval.maxViolation<warmEval.maxViolation
  x=baseline;
 end
end
initialX=x;
initial=evaluate(x);
save(fullfile(folder,'initial.mat'),'initial','x','p','cfg','sourceFolder','springDegree');
% Minimize the largest normalized inequality and equality violation.
[c,ceq]=constraints(x);
z=[x(active),max([0;c;abs(ceq)])];
if nargin>=4 && ~isempty(warmFile) && verified(verify(x),x)
 recovery=[];
else
 [z,~,~,recovery]=fmincon(@(z) z(end),z,[],[],[activeA,zeros(2,1)],activeRhs,...
  [lowerActive,0],[upperActive,Inf],@relaxed,options);
 x=expand(z(1:end-1));
end
recovered=evaluate(x); recoverySeconds=toc(recoveryClock);
save(fullfile(folder,'recovery.mat'),'recovered','x','z','recovery','springDegree');
performance=[]; performanceAccepted=false; performanceSeconds=0;
x=projectHorizontalForce(x);
dense=verify(x);
if ~verified(dense,x) && ~isequal(x,initialX)
 denseInitial=verify(initialX);
 if verified(denseInitial,initialX)
  x=initialX;
  dense=denseInitial;
 end
end
[c,ceq]=constraints(x);
if verified(dense,x) || max([0;c;abs(ceq)-meshTolerance;abs(A*x'-rhs);abs(startResidual(evaluate(x)))])<=1e-5
 phase='performance'; performanceClock=tic;
 [candidate,~,~,performance]=fmincon(@cost,x(active),[],[],activeA,activeRhs,...
  lowerActive,upperActive,@performanceConstraints,options);
 performanceSeconds=toc(performanceClock);
 candidate=expand(candidate);
 for fraction=2.^-(0:10)
  trial=projectHorizontalForce(projectStartVelocity(x+fraction*(candidate-x)));
  checked=verify(trial);
  if verified(checked,trial) && checked.objective<dense.objective
   x=trial; dense=checked; performanceAccepted=true;
   break;
  end
 end
end
final=evaluate(x);
result=struct('initial',initial,'final',final,'dense',dense,'x',x,'bestVariables',lo+x(1:nVar).*width,...
 'recovery',recovery,'performance',performance,'performanceAccepted',performanceAccepted,'valid',verified(dense,x),'passiveToleranceNm',p.tauMax*passiveTolerance,'parameters',p,'settings',cfg);
result.sourceFolder=sourceFolder;
result.variableMode=variableMode;
if lockStart, result.initialVerticalSpeed=initialVerticalSpeed; end
if ~isempty(initialStateTarget), result.initialStateMismatch=dense.state(1,:)-initialStateTarget; end
result.springDegree=springDegree;
result.springControlCount=nk;
result.massModel=massModel;
result.recoverySeconds=recoverySeconds;
result.performanceSeconds=performanceSeconds;
result.activeVariableIndices=active;
result.fixedVariableIndices=fixed;
save(fullfile(folder,'result.mat'),'result');
fprintf('Stage4 collocation %s: seed %.6g, mesh %.6g, dense %.6g, valid %d\n',folder,initial.maxViolation,final.maxViolation,dense.maxViolation,result.valid);
 export_stage4_outputs(folder,sourceFolder,result);
 function stop=recordCheckpoint(y,values,state)
  stop=false;
  checkpointData=struct('x',expand(y(1:numel(active))));
  checkpoint=struct('phase',phase,'state',state,'iteration',values.iteration,...
   'solverVariables',y,'values',values,'sourceFolder',sourceFolder);
  destination=fullfile(checkpointFolder,phase+"_latest.mat");
  temporary=destination+".tmp.mat";
  checkpointData.checkpoint=checkpoint;
  checkpointData.springDegree=springDegree;
  save(temporary,'-struct','checkpointData');
  movefile(temporary,destination,'f');
 end
 function y=expand(variables)
  y=template;
  y(active)=variables;
 end
 function y=projectStartVelocity(y)
  if ~lockStart, return; end
  physical=lo+y(1:nVar).*width;
  time=physical(4);
  period=time/physical(5);
  index=cfg.index.fz;
  moments=op.I(2:end-1)*(initialVerticalSpeed/p.g+period/2)-time*(op.I(2:end-1)-op.J(2:end-1));
  if abs(moments*physical(index)')<1e-12 && abs(sum(physical(index))-1)<1e-12
   return;
  end
  settings=optimoptions('quadprog','Display','off');
  [controls,~,flag]=quadprog(eye(numel(index)),-physical(index)',[],[],...
   [ones(size(moments));moments],[1;0],lo(index)',(lo(index)+width(index))',[],settings);
  if flag>0, y(index)=(controls'-lo(index))./width(index); end
 end
 function y=projectHorizontalForce(y)
  a=lo+y(1:nVar).*width;
  b=prescribed_grf_motion(a,p,3,cfg);
  index=cfg.index.fx;
  cap=p.frictionCoefficient*b.grf.Az*b.grf.cz(2:end-1);
  lower=max(lo(index)',-cap); upper=min((lo(index)+width(index))',cap);
  if any(lower>upper), return; end
  if all(a(index)'>=lower & a(index)'<=upper) && abs(b.horizontalGRF.normalizedImpulse)<1e-10, return; end
  settings=optimoptions('quadprog','Display','off');
  [updated,~,flag]=quadprog(eye(numel(index)),-a(index)',[],[],basisForImpulse(),0,lower,upper,[],settings);
  if flag>0, y(index)=(updated'-lo(index))./width(index); end
 end
 function weights=basisForImpulse()
  integral=spline_operators(cfg.controlCount,1);
  weights=integral.I(2:end-1);
 end
 function r=verify(y)
  checkGrid=unique([linspace(0,1,1201)';mesh.u]);
  r=stage4_collocation_eval(lo+y(1:nVar).*width,y(nVar+1:end),p,cfg,...
   seed.final.angles(1,:),stage4_spring_mesh(nk,checkGrid,springDegree));
 end
 function yes=verified(r,y)
  residual=[r.c;abs(r.ceq)-passiveTolerance;abs(A*y'-rhs);abs(r.body.periodic(:));abs(startResidual(r));-y(:);y(:)-1];
  yes=all(isfinite([residual;r.objective])) && max(residual)<=1e-5;
 end
 function r=evaluate(y)
  if isequal(last,y), r=cached; return; end
  r=stage4_collocation_eval(lo+y(1:nVar).*width,y(nVar+1:end),p,cfg,seed.final.angles(1,:),mesh);
  last=y; cached=r;
 end
 function [c,e]=constraints(y)
  r=evaluate(y); c=r.c; e=r.ceq;
  count=numel(mesh.u);
  c(4*count+1:8*count)=c(4*count+1:8*count)+motorMargin;
  c(8*count+1:10*count)=c(8*count+1:10*count)+motorMargin;
 end
 function [c,e]=relaxed(z)
  full=expand(z(1:end-1));
  [c0,e0]=constraints(full); c=[c0;e0-meshTolerance;-e0-meshTolerance]-z(end);
  e=startResidual(evaluate(full));
 end
 function [c,e]=performanceConstraints(y)
  [c0,e0]=constraints(expand(y));
  limit=passiveTolerance;
  if strcmp(objectiveMode,'stage1'), limit=meshTolerance; end
  c=[c0;e0-limit;-e0-limit]; e=startResidual(evaluate(expand(y)));
 end
 function e=startResidual(r)
  e=[];
  if lockStart, e=r.body.vz0-initialVerticalSpeed; end
 end
 function f=cost(y)
  r=evaluate(expand(y)); f=r.objective;
 end
end
