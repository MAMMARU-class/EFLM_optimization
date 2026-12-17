function out=optimize_swing_guess(from,to,p,cfg)
% Kinematic initial guess: prescribed ballistic body, massless links, point foot.
% Spring displacement is interpolated between stance endpoints, not optimized.
Tf=from.body.Tf; assert(Tf>0,'Positive flight duration required.');
n=cfg.controlCount; u=linspace(0,1,cfg.nodes)';
geometryOnly=isfield(cfg,'geometryOnly') && cfg.geometryOnly;
geometryMultiStart=isfield(cfg,'geometryMultiStart') && cfg.geometryMultiStart;
quiet=isfield(cfg,'quiet') && cfg.quiet;
[B,D,A]=basis(n,u); [E,V,W]=basis(n,[0;1]);
start=boundary(from,numel(from.body.t),p); finish=boundary(to,1,p);
if isfield(cfg,'boundary'), start=cfg.boundary(1:3,:); finish=cfg.boundary(4:6,:); end
H=[E(1,:);V(1,:)/Tf;W(1,:)/Tf^2;E(2,:);V(2,:)/Tf;W(2,:)/Tf^2];
rhs=[start;finish];
matchAcceleration=~isfield(cfg,'matchAcceleration') || cfg.matchAcceleration;
if ~matchAcceleration
 H=H([1 2 4 5],:); rhs=rhs([1 2 4 5],:);
end
C0=H\rhs; Z=null(H); % Boundary constraints hold for every optimization variable.
if geometryMultiStart
 fixedCount=2+double(matchAcceleration);
 Z=zeros(n,n-2*fixedCount);
 Z(fixedCount+1:n-fixedCount,:)=eye(size(Z,2));
end
reference=(1-u)*start(1,:)+u*finish(1,:);
Y0=(B*Z)\(reference-B*C0);
options=optimoptions('fmincon','Display','off','Algorithm','sqp',...
 'MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,...
 'ConstraintTolerance',cfg.constraintTolerance);
rng(cfg.seed);
best=Y0(:); bestViolation=Inf; bestCost=Inf; flag=0; info=struct;
finalists=struct('y',{},'flag',{},'solver',{});
searchCounts=zeros(2,2);
resumeState=[];
phaseStart=1;
if geometryMultiStart && isfield(cfg,'initialControls')
 assert(isequal(size(cfg.initialControls),[n,2]),...
  'The initial swing must have the requested control count.');
 % Preserve the internal shape while applying the current endpoint data.
 % A prior Stage 5 trajectory may have used a different spring convention.
 initialCoordinates=Z'*(cfg.initialControls-C0);
 best=initialCoordinates(:);
 finalists=struct('y',best,'flag',flag,'solver',info);
elseif geometryOnly && ~geometryMultiStart
 fprintf('Swing initialization: fitting reachable leg length...\n');
 drawnow;
 u=linspace(0,1,cfg.narrowNodes)'; [B,D,A]=basis(n,u);
 grid=prepareGrid(u);
 radialMap=B*Z;
 radialBase=B*C0(:,1);
 % Fit the radial seed inside the mechanism's reachable interval first.
 radius=(1-u)*start(1)+u*finish(1);
 best(1:size(Z,2))=lsqlin(radialMap,radius-radialBase,...
  [radialMap;-radialMap],[grid.high-radialBase;radialBase-grid.low],...
  [],[],[],[],best(1:size(Z,2)),optimoptions('lsqlin','Display','off'));
 fprintf('Swing initialization: restoring geometry constraints...\n');
 drawnow;
 initial=evaluate(C0+Z*reshape(best,[],2));
 initializationOptions=optimoptions(options,'Display','iter');
 [restored,~,flag,info]=fmincon(@(y)y(end),[best;max([0;initial.constraints])],...
  [],[],[],[],[-inf(numel(best),1);0],[],@relaxedGeometry,initializationOptions);
 best=restored(1:end-1);
 if max(evaluateGeometry(best))<=cfg.constraintTolerance
  [best,~,flag,info]=fmincon(@geometryCost,best,[],[],[],[],[],[],@geometryConstraints,options);
 end
end
if geometryMultiStart && isfield(cfg,'resumeCheckpoint') && ~isempty(cfg.resumeCheckpoint)
 loaded=load(cfg.resumeCheckpoint,'state'); resumeState=loaded.state;
 assert(isequal(size(resumeState.H),size(H)) && ...
  max(abs(resumeState.H-H),[],'all')<1e-12 && ...
  max(abs(resumeState.rhs-rhs),[],'all')<1e-9 && ...
  resumeState.controlCount==n,'Stage 5 checkpoint boundary conditions do not match.');
 best=resumeState.best; bestViolation=resumeState.bestViolation;
 bestCost=resumeState.bestCost; flag=resumeState.flag; info=resumeState.info;
 finalists=resumeState.finalists; searchCounts=resumeState.searchCounts;
 phaseStart=resumeState.phase;
 fprintf('Resuming Stage 5 phase %d with %d saved starts.\n',phaseStart,...
  sum(~cellfun(@isempty,resumeState.records)));
end
if ~geometryOnly || geometryMultiStart
phaseCount=2;
if cfg.localStarts==0, phaseCount=1; end
for phase=phaseStart:phaseCount
 phaseClock=tic;
 if phase==1, count=cfg.broadStarts; nodes=cfg.nodes;
 else, count=cfg.localStarts; nodes=cfg.narrowNodes; end
 u=linspace(0,1,nodes)'; [B,D,A]=basis(n,u);
 center=best;
 grid=prepareGrid(u);
 lowerVariables=[]; upperVariables=[];
 if geometryMultiStart
  % Common reachable interval across spring motion gives a convex-hull bound.
  lengthLower=max(grid.low); lengthUpper=min(grid.high);
  assert(lengthLower<=lengthUpper,'No common reachable length interval for the prescribed spring motion.');
  fixedRows=find(~any(Z,2));
  assert(all(C0(fixedRows,1)>=lengthLower-1e-10 & C0(fixedRows,1)<=lengthUpper+1e-10),...
   'Endpoint derivatives require length controls outside the common reachable interval.');
  lowerVariables=[repmat(lengthLower,size(Z,2),1);-inf(size(Z,2),1)];
  upperVariables=[repmat(lengthUpper,size(Z,2),1);inf(size(Z,2),1)];
  center=max(lowerVariables,min(upperVariables,center));
  if ~quiet, fprintf('Length control bounds [m]: %.9g .. %.9g\n',lengthLower,lengthUpper); end
 end
 feasibleCount=0; lineLength=0;
 if phase==1, label='broad'; else, label='narrow'; end
 showProgress(0);
 completedCount=0;
 queue=parallel.pool.DataQueue; afterEach(queue,@receiveProgress);
 if ~isempty(resumeState) && resumeState.phase==phase && ~isempty(resumeState.starts)
  starts=resumeState.starts; checkpointRecords=resumeState.records;
  assert(size(starts,2)==count && numel(checkpointRecords)==count,...
   'Stage 5 checkpoint search count does not match the configured count.');
 else
  starts=repmat(center,1,count);
  % Scale leg length in metres and leg angle in radians separately.
  scale=[repmat(max(grid.high-grid.low),size(Z,2),1);repmat(pi,size(Z,2),1)];
  spread=.25;
  if phase==2, spread=cfg.localRadius; end
  starts(:,2:end)=center+spread*scale.*randn(numel(center),count-1);
  if geometryMultiStart
   if phase==1
    starts(1:size(Z,2),2:end)=lengthLower+(lengthUpper-lengthLower)*rand(size(Z,2),count-1);
   end
   starts=max(lowerVariables,min(upperVariables,starts));
  end
  checkpointRecords=cell(count,1);
 end
 pending=find(cellfun(@isempty,checkpointRecords));
 completedCount=count-numel(pending);
 feasibleCount=sum(cellfun(@(r)~isempty(r) && r.feasible,checkpointRecords));
 showProgress(completedCount);
 saveCheckpoint(phase,starts,checkpointRecords);
 workers=0; if cfg.useParallel, workers=cfg.parallelWorkers; end
 solveOne=@solveStart;
 finishedRecords=cell(numel(pending),1);
 parfor (task=1:numel(pending),workers)
  trial=pending(task);
  trialRecord=solveOne(starts(:,trial));
  finishedRecords{task}=trialRecord;
  send(queue,struct('trial',trial,'record',trialRecord));
 end
 for task=1:numel(pending)
  checkpointRecords{pending(task)}=finishedRecords{task};
 end
 records=checkpointRecords;
 saveCheckpoint(phase,starts,records);
 for trial=1:count
  record=records{trial};
  if isempty(record.y), continue; end
  y=record.y; cost=record.cost; violation=record.violation;
  exitflag=record.flag; solver=record.solver;
  if (violation<=cfg.constraintTolerance && bestViolation>cfg.constraintTolerance) || ...
    (violation<=cfg.constraintTolerance && cost<bestCost) || ...
    (bestViolation>cfg.constraintTolerance && violation<bestViolation)
   best=y; bestCost=cost; bestViolation=violation; flag=exitflag; info=solver;
  end
 end
 feasibleCount=sum(cellfun(@(r)r.feasible,records)); showProgress(count);
 if ~quiet, fprintf('\n'); end
 searchCounts(phase,:)=[count,feasibleCount];
 if geometryMultiStart
  validRecords=records(~cellfun(@(r)isempty(r.y),records));
  scores=cellfun(@(r)[~r.feasible,double(~r.feasible)*r.violation,r.cost],validRecords,'UniformOutput',false);
  order=[];
  if ~isempty(scores), [~,order]=sortrows(vertcat(scores{:}),[1,2,3]); end
  for index=order(1:min(16,numel(order)))'
   record=validRecords{index};
   finalists(end+1)=struct('y',record.y,'flag',record.flag,'solver',record.solver); %#ok<AGROW>
  end
 end
 bestViolation=Inf; bestCost=Inf;
 if phase<phaseCount, saveCheckpoint(phase+1,[],cell(0,1)); end
end
end
y=best;
C=C0+Z*reshape(y,[],2);
if numel(u)~=cfg.finalNodes
 u=linspace(0,1,cfg.finalNodes)'; [B,D,A]=basis(n,u);
 grid=prepareGrid(u);
end
out=evaluate(C); out.controls=C; out.exitflag=flag; out.solver=info;
if geometryMultiStart
 bestDenseViolation=Inf; bestDenseCost=Inf;
 for i=1:numel(finalists)
  controls=C0+Z*reshape(finalists(i).y,[],2);
  checked=evaluate(controls);
  violation=max([0;checked.constraints;reshape(abs(H*controls-rhs),[],1)]);
  if (violation<=cfg.constraintTolerance && (bestDenseViolation>cfg.constraintTolerance || checked.cost<bestDenseCost)) || ...
     (bestDenseViolation>cfg.constraintTolerance && violation<bestDenseViolation)
   out=checked; out.controls=controls; out.exitflag=finalists(i).flag; out.solver=finalists(i).solver;
   bestDenseViolation=violation; bestDenseCost=checked.cost;
  end
 end
 C=out.controls;
 out.searchCounts=array2table(searchCounts,'RowNames',{'broad','narrow'},...
  'VariableNames',{'starts','feasibleOnSearchGrid'});
 out.objectiveName='Stage 3 point-foot angular momentum squared';
end
out.boundaryResidual=H*C-rhs;
out.maxViolation=max([0;out.constraints;abs(out.boundaryResidual(:))]);
out.valid=isfinite(out.cost) && out.maxViolation<=cfg.constraintTolerance;
out.touchdownVelocityBefore=out.footVelocity(end,:);
out.touchdownVelocityAfter=[0 0];
out.model='Prescribed ballistic body; 1-point foot inertia; interpolated passive spring displacement';

 function [c,e]=relaxedGeometry(y)
  c=evaluateGeometry(y(1:end-1))-y(end); e=[];
 end
 function [c,e]=geometryConstraints(y)
  c=evaluateGeometry(y); e=[];
 end
 function c=evaluateGeometry(y)
  r=evaluate(C0+Z*reshape(y,[],2)); c=max(r.geometryResidual,[],1)';
 end
 function value=geometryCost(y)
  controls=C0+Z*reshape(y,[],2);
  curvature=A*controls./[p.lengthScale,1];
  value=trapz(u,sum(curvature.^2,2));
 end

 function record=solveStart(candidate)
  lastCandidate=[]; lastEvaluation=[];
  if isempty(candidate)
   solution=candidate; exitValue=0; solverInfo=struct;
   evaluated=evaluate(C0);
  else
   if isfield(cfg,'feasibilityFirst') && cfg.feasibilityFirst
    recoveryOptions=optimoptions('lsqnonlin','Display','off',...
     'MaxIterations',min(cfg.maxIterations,60));
    candidate=lsqnonlin(@recoveryResidual,candidate,lowerVariables,upperVariables,recoveryOptions);
    initialResult=evaluateTrial(candidate);
    rho=max([0;initialResult.constraints]);
    [recovered,~,exitValue,solverInfo]=fmincon(@(z)z(end),[candidate;rho],...
     [],[],[],[],[lowerVariables;0],[upperVariables;Inf],@feasibilityConstraints,options);
    candidate=recovered(1:end-1);
   end
   [solution,~,exitValue,solverInfo]=fmincon(@trialObjective,candidate,[],[],[],[],lowerVariables,upperVariables,@trialConstraints,options);
   if isfield(cfg,'feasibilityFirst') && cfg.feasibilityFirst
    recoveredResult=evaluateTrial(candidate); optimizedResult=evaluateTrial(solution);
    recoveredViolation=max([0;recoveredResult.constraints]);
    optimizedViolation=max([0;optimizedResult.constraints]);
    if optimizedViolation>cfg.constraintTolerance && recoveredViolation<optimizedViolation
     solution=candidate;
    end
   end
   evaluated=evaluateTrial(solution);
  end
  costValue=evaluated.cost; violationValue=max([0;evaluated.constraints]);
  record=struct('y',solution,'cost',costValue,'violation',violationValue,'flag',exitValue,...
   'solver',solverInfo,'feasible',isfinite(costValue)&&violationValue<=cfg.constraintTolerance);

  function value=trialObjective(candidateY)
   result=evaluateTrial(candidateY); value=result.cost;
  end
  function residual=recoveryResidual(candidateY)
   result=evaluateTrial(candidateY); residual=max(0,result.constraints);
  end
  function [c,e]=feasibilityConstraints(augmented)
   [c,e]=trialConstraints(augmented(1:end-1)); c=c-augmented(end);
  end
  function [c,e]=trialConstraints(candidateY)
   result=evaluateTrial(candidateY);
   % Each channel is feasible exactly when its worst sampled node is feasible.
   c=max(reshape(result.constraints,numel(grid.t),[]),[],1)';
   e=[];
  end
  function result=evaluateTrial(candidateY)
   if ~isequal(candidateY,lastCandidate)
    lastEvaluation=evaluate(C0+Z*reshape(candidateY,[],2));
    lastCandidate=candidateY;
   end
   result=lastEvaluation;
  end
 end
 function receiveProgress(message)
  checkpointRecords{message.trial}=message.record;
  completedCount=completedCount+1; feasibleCount=feasibleCount+message.record.feasible;
  if isfield(cfg,'save_interval') && mod(completedCount,cfg.save_interval)==0
   saveCheckpoint(phase,starts,checkpointRecords);
  end
  if completedCount==1 || mod(completedCount,max(1,ceil(count/100)))==0
   showProgress(completedCount);
  end
 end
 function saveCheckpoint(currentPhase,currentStarts,currentRecords)
  if ~isfield(cfg,'checkpointFile') || isempty(cfg.checkpointFile), return; end
  state=struct('phase',currentPhase,'starts',currentStarts,'records',{currentRecords},...
   'best',best,'bestViolation',bestViolation,'bestCost',bestCost,...
   'flag',flag,'info',info,'finalists',finalists,'searchCounts',searchCounts,...
   'H',H,'rhs',rhs,'controlCount',n);
  temporary=[cfg.checkpointFile,'.tmp'];
  save(temporary,'state','-v7.3');
  [moved,message]=movefile(temporary,cfg.checkpointFile,'f');
  assert(moved,'Stage 5 checkpoint save failed: %s',message);
 end
 function showProgress(completed)
  if quiet, return; end
  filled=floor(20*completed/count);
  line=sprintf('%s progress [%s%s] %3.0f%% | feasible %.1f%% (%d/%d) | finished %d/%d | %.0f s',...
   label,repmat('=',1,filled),repmat(' ',1,20-filled),...
   100*completed/count,100*feasibleCount/max(1,completed),feasibleCount,completed,completed,count,toc(phaseClock));
  padding=max(0,lineLength-numel(line));
  fprintf('%s%s%s%s',repmat(char(8),1,lineLength),line,...
   repmat(' ',1,padding),repmat(char(8),1,padding));
  lineLength=numel(line);
 end

 function data=prepareGrid(gridU)
  time=gridU*Tf; body=from.body;
  spring=from.s(end)+(to.s(1)-from.s(end))*(10*gridU.^3-15*gridU.^4+6*gridU.^5);
  data.t=time; data.spring=spring;
  data.hip=[body.x(end)+body.vx(end)*time,body.z(end)+body.vz(end)*time-p.g*time.^2/2];
  data.hipv=[body.vx(end)+zeros(size(time)),body.vz(end)-p.g*time];
  if isfield(cfg,'hipTrajectory')
   [data.hip,data.hipv,data.hipa]=cfg.hipTrajectory(time);
  else
   data.hipa=repmat([0,-p.g],numel(time),1);
  end
  [springValues,~,data.springIndex]=unique(spring);
  knee=linspace(p.jointLower(2),p.jointUpper(2),257);
  geometry=exact_polar_geometry(knee+zeros(size(springValues)),springValues+zeros(size(knee)),p);
  assert(all(isfinite(geometry.R),'all') && all(diff(geometry.R,1,2)<0,'all'),...
   'Swing inverse geometry requires a finite, monotone knee branch.');
  lower=geometry.R(:,end); upper=geometry.R(:,1);
  data.low=lower(data.springIndex); data.high=upper(data.springIndex);
  data.kneeTable=zeros(numel(springValues),numel(knee));
  for row=1:numel(springValues)
   radii=linspace(lower(row),upper(row),numel(knee));
   data.kneeTable(row,:)=interp1(fliplr(geometry.R(row,:)),fliplr(knee),radii,'linear');
  end
 end
 function r=evaluate(C)
  t=grid.t; v=B*C; vd=D*C/Tf; va=A*C/Tf^2;
  l=v(:,1); th=v(:,2); ld=vd(:,1); td=vd(:,2);
  er=[sin(th),-cos(th)]; et=[cos(th),sin(th)];
  rel=l.*er; relv=ld.*er+l.*td.*et;
  rela=(va(:,1)-l.*td.^2).*er+(2*ld.*td+l.*va(:,2)).*et;
  hip=grid.hip; hipv=grid.hipv; spring=grid.spring;
  target=min(grid.high,max(grid.low,l));
  columns=size(grid.kneeTable,2);
  position=(columns-1)*(target-grid.low)./(grid.high-grid.low);
  col=min(columns-1,floor(position)+1);
  fraction=position-(col-1);
  left=sub2ind(size(grid.kneeTable),grid.springIndex,col);
  right=sub2ind(size(grid.kneeTable),grid.springIndex,col+1);
  lowerKnee=grid.kneeTable(left); upperKnee=grid.kneeTable(right);
  k=(1-fraction).*lowerKnee(:)+fraction.*upperKnee(:);
  for it=1:3
   geo=exact_polar_geometry(k,spring,p);
   residual=geo.R-target;
   update=abs(residual)>1e-10;
   if ~any(update), break; end
   nextK=k(update)-residual(update)./geo.Rk(update);
   k(update)=max(p.jointLower(2),min(p.jointUpper(2),nextK));
  end
  geo=exact_polar_geometry(k,spring,p); h=pi/2-th-geo.beta;
  q=[h k]; qd=[gradient(h,t),gradient(k,t)]; qdd=[gradient(qd(:,1),t),gradient(qd(:,2),t)];
  Jh=[rel(:,2),-rel(:,1)]; Jk=geo.Rk.*er-l.*geo.Bk.*et;
  inertial=cfg.footMass*(rela+grid.hipa+[0,p.g]);
  tau=[sum(Jh.*inertial,2),sum(Jk.*inertial,2)];
  L=p.lengthScale; timeRef=sqrt(L/p.g);
  terms=[sum((qdd*timeRef^2).^2,2),sum((tau/(cfg.footMass*p.g*L)).^2,2),...
   (l.^2.*td/(L^2/timeRef)).^2];
  geometry=[q-p.jointUpper,p.jointLower-q,(cfg.minimumHeight-hip(:,2)-rel(:,2))/L,...
   (grid.low-l)/L,(l-grid.high)/L,(abs(geo.R-l)-1e-8)/L,abs(th)/(pi/2)-1];
  speedConstraint=abs(qd)/(p.rpmLimit*2*pi/60)-1;
  if geometryOnly && ~geometryMultiStart
   c=geometry(:);
  else
   c=reshape([geometry(:,1:4),speedConstraint,geometry(:,5:end)],[],1);
  end
  if isfield(cfg,'multibodyLeg')
   leg=cfg.multibodyLeg;
   sd=gradient(spring,t); sdd=gradient(sd,t);
   for j=1:numel(t)
    pose=[hip(j,:),0,q(j,:),geo.qa(j)]';
    velocity=[hipv(j,:),0,0,0,0]';
    [~,~,~,dynamicsTerms]=torque_dynamics_stage4([pose;velocity],[0;0],leg);
    map=[dynamicsTerms.toeJacobian(:,4:6);dynamicsTerms.springJacobian(4:6)];
    velocity(4:6)=map\[relv(j,:)';sd(j)];
    [~,~,~,dynamicsTerms]=torque_dynamics_stage4([pose;velocity],[0;0],leg);
    acceleration=map\([rela(j,:)';sdd(j)]-[dynamicsTerms.toeBias;dynamicsTerms.springBias]);
    generalized=dynamicsTerms.mass*[grid.hipa(j,:)';0;acceleration]+dynamicsTerms.bias-dynamicsTerms.passive;
    springMap=dynamicsTerms.springJacobian(4:6);
    tau(j,:)=generalized(4:5)'-springMap(1:2)*(generalized(6)/springMap(3));
    qd(j,:)=velocity(4:5)';
   end
   [lower,upper,rpm]=motor_envelope(qd,p);
   c=[c;reshape([(tau-upper)/p.tauMax,(lower-tau)/p.tauMax,abs(rpm)/p.rpmLimit-1],[],1)];
  end
  r=struct('t',t,'l',l,'theta',th,'q',q,'qd',qd,'qdd',qdd,'tau',tau,...
   'foot',hip+rel,'footVelocity',hipv+relv,'springDisplacement',spring,...
   'costTerms',trapz(t,terms)/timeRef,'cost',trapz(t,terms*cfg.weights')/timeRef,'constraints',c,...
   'geometryResidual',geometry,'speedResidual',speedConstraint);
 end
end

function b=boundary(r,i,p)
x=-r.body.x(i); z=-r.body.z(i); vx=-r.body.vx(i); vz=-r.body.vz(i);
ax=-r.body.Fx(i)/p.m; az=p.g-r.body.Fz(i)/p.m;
l=hypot(x,z); ld=(x*vx+z*vz)/l;
th=atan2(x,-z); td=(-z*vx+x*vz)/l^2;
la=(vx^2+vz^2+x*ax+z*az-ld^2)/l;
ta=(-z*ax+x*az)/l^2-2*ld*td/l;
b=[l th;ld td;la ta];
end

function [B,D,A]=basis(n,u)
k=[zeros(1,4),(1:n-4)/(n-3),ones(1,4)];
B=spline_basis(u,k,3); Q=spline_basis(u,k,2); R=spline_basis(u,k,1);
dQ=zeros(numel(u),n+1);
for i=1:n+1
 a=k(i+2)-k(i); b=k(i+3)-k(i+1);
 if a>0, dQ(:,i)=dQ(:,i)+2/a*R(:,i); end
 if b>0, dQ(:,i)=dQ(:,i)-2/b*R(:,i+1); end
end
D=zeros(size(B)); A=D;
for i=1:n
 a=k(i+3)-k(i); b=k(i+4)-k(i+1);
 if a>0, D(:,i)=D(:,i)+3/a*Q(:,i); A(:,i)=A(:,i)+3/a*dQ(:,i); end
 if b>0, D(:,i)=D(:,i)-3/b*Q(:,i+1); A(:,i)=A(:,i)-3/b*dQ(:,i+1); end
end
end
