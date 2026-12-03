function out=optimize_swing_guess(from,to,p,cfg)
% Kinematic initial guess: prescribed ballistic body, massless links, point foot.
% Spring displacement is interpolated between stance endpoints, not optimized.
Tf=from.body.Tf; assert(Tf>0,'Positive flight duration required.');
n=cfg.controlCount; u=linspace(0,1,cfg.nodes)';
[B,D,A]=basis(n,u); [E,V,W]=basis(n,[0;1]);
start=boundary(from,numel(from.body.t),p); finish=boundary(to,1,p);
H=[E(1,:);V(1,:)/Tf;W(1,:)/Tf^2;E(2,:);V(2,:)/Tf;W(2,:)/Tf^2];
rhs=[start;finish];
C0=H\rhs; Z=null(H); % Boundary constraints hold for every optimization variable.
reference=(1-u)*start(1,:)+u*finish(1,:);
Y0=(B*Z)\(reference-B*C0);
options=optimoptions('fmincon','Display','off','Algorithm','sqp',...
 'MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,...
 'ConstraintTolerance',cfg.constraintTolerance);
rng(cfg.seed);
best=Y0(:); bestViolation=Inf; bestCost=Inf; flag=0; info=struct;
for phase=1:2
 if phase==1, count=cfg.broadStarts; nodes=cfg.nodes;
 else, count=cfg.localStarts; nodes=cfg.narrowNodes; end
 u=linspace(0,1,nodes)'; [B,D,A]=basis(n,u);
 center=best;
 grid=prepareGrid(u);
 feasibleCount=0; lineLength=0;
 if phase==1, label='broad'; else, label='narrow'; end
 showProgress(0);
 completedCount=0;
 queue=parallel.pool.DataQueue; afterEach(queue,@receiveProgress);
 starts=repmat(center,1,count);
 % Scale leg length in metres and leg angle in radians separately.
 scale=[repmat(max(grid.high-grid.low),size(Z,2),1);repmat(pi,size(Z,2),1)];
 spread=.25;
 if phase==2, spread=cfg.localRadius; end
 starts(:,2:end)=center+spread*scale.*randn(numel(center),count-1);
 records=cell(count,1);
 workers=0; if cfg.useParallel, workers=cfg.parallelWorkers; end
 solveOne=@solveStart;
 parfor (trial=1:count,workers)
  records{trial}=solveOne(starts(:,trial));
  send(queue,records{trial}.feasible);
 end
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
 fprintf('\n');
 bestViolation=Inf; bestCost=Inf;
end
y=best;
C=C0+Z*reshape(y,[],2);
if numel(u)~=cfg.finalNodes
 u=linspace(0,1,cfg.finalNodes)'; [B,D,A]=basis(n,u);
 grid=prepareGrid(u);
end
out=evaluate(C); out.controls=C; out.exitflag=flag; out.solver=info;
out.boundaryResidual=H*C-rhs;
out.maxViolation=max([0;out.constraints;abs(out.boundaryResidual(:))]);
out.valid=isfinite(out.cost) && out.maxViolation<=cfg.constraintTolerance;
out.touchdownVelocityBefore=out.footVelocity(end,:);
out.touchdownVelocityAfter=[0 0];
out.model='Prescribed ballistic body; 1-point foot inertia; interpolated passive spring displacement';

 function record=solveStart(candidate)
  lastCandidate=[]; lastEvaluation=[];
  if isempty(candidate)
   solution=candidate; exitValue=0; solverInfo=struct;
   evaluated=evaluate(C0);
  else
   [solution,~,exitValue,solverInfo]=fmincon(@trialObjective,candidate,[],[],[],[],[],[],@trialConstraints,options);
   evaluated=evaluateTrial(solution);
  end
  costValue=evaluated.cost; violationValue=max([0;evaluated.constraints]);
  record=struct('y',solution,'cost',costValue,'violation',violationValue,'flag',exitValue,...
   'solver',solverInfo,'feasible',isfinite(costValue)&&violationValue<=cfg.constraintTolerance);

  function value=trialObjective(candidateY)
   result=evaluateTrial(candidateY); value=result.cost;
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
 function receiveProgress(value)
  completedCount=completedCount+1; feasibleCount=feasibleCount+value;
  if mod(completedCount,max(1,ceil(count/100)))==0, showProgress(completedCount); end
 end
 function showProgress(completed)
  filled=floor(20*completed/count);
  line=sprintf('%s progress [%s%s] %3.0f%% | feasible %.1f%% (%d/%d)',...
   label,repmat('=',1,filled),repmat(' ',1,20-filled),...
   100*completed/count,100*feasibleCount/max(1,completed),feasibleCount,completed);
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
  inertial=cfg.footMass*rela; % hip acceleration equals gravity, so gravity cancels.
  tau=[sum(Jh.*inertial,2),sum(Jk.*inertial,2)];
  L=p.lengthScale; timeRef=sqrt(L/p.g);
  terms=[sum((qdd*timeRef^2).^2,2),sum((tau/(cfg.footMass*p.g*L)).^2,2),...
   (l.^2.*td/(L^2/timeRef)).^2];
  c=[reshape(q-p.jointUpper,[],1);reshape(p.jointLower-q,[],1);...
   reshape(abs(qd)/(p.rpmLimit*2*pi/60)-1,[],1);...
   (cfg.minimumHeight-hip(:,2)-rel(:,2))/L; (grid.low-l)/L; (l-grid.high)/L;...
   (abs(geo.R-l)-1e-8)/L; abs(th)/(pi/2)-1];
  r=struct('t',t,'l',l,'theta',th,'q',q,'qd',qd,'qdd',qdd,'tau',tau,...
   'foot',hip+rel,'footVelocity',hipv+relv,'springDisplacement',spring,...
   'costTerms',trapz(t,terms)/timeRef,'cost',trapz(t,terms*cfg.weights')/timeRef,'constraints',c);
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
