function diagnose_stage4_force_replay(folder, sensitivityTrial)
% Replay a torque-driven stance with its recorded contact force as input.
if nargin<2, sensitivityTrial=false; end
addpath(genpath('common'),'stage4_1_multi_body_stance');
saved=load(fullfile(folder,'result.mat'),'result');
r=saved.result.final; p=saved.result.parameters;
y0=r.state(1,1:12)';
force=griddedInterpolant(r.time,r.force(:,1:2),'spline');
tau=griddedInterpolant(r.time,r.tau,'spline');
[forward,loads]=torque_dynamics_stage4(y0,r.tau(1,:),p);
[old,~,rc]=motion_equation_stage4(y0(1:6),y0(7:12),loads(1:2)',p);
[inverse,G]=rhs(0,y0);
fprintf('Initial legacy acceleration error %.9g, analytic error %.9g, legacy rcond %.9g, force-map rcond %.9g\n', ...
 norm(old-forward(7:12),inf),norm(inverse-forward,inf),rc,rcond(G));
[~,~,V]=svd(G);
fprintf('Force-map singular values: %.9g %.9g N/(Nm)\n',svd(G));
fprintf('Weakest hip/knee torque direction: %.9g %.9g\n',V(:,end));
if isequal(sensitivityTrial,2)
 runBacktracking();
 return
end
if sensitivityTrial
 sigma=zeros(numel(r.time),2); weak=zeros(numel(r.time),2);
 for k=1:numel(r.time)
  [~,map]=rhs(r.time(k),r.state(k,1:12)');
  [U,S,~]=svd(map);
  sigma(k,:)=diag(S)'; weak(k,:)=U(:,end)';
 end
 budget=.5;
 [~,index]=min(sigma(:,2));
 fprintf('Weakest gain %.9g N/Nm at %.9g s\n',sigma(index,2),r.time(index));
 fprintf('Initial weak force direction [%g %g]; allowable delta %.9g N\n',weak(1,:),budget*sigma(1,2));
 writable=table(r.time,sigma(:,1),sigma(:,2),weak(:,1),weak(:,2),budget*sigma(:,2),...
  'VariableNames',{'t','strongGain','weakGain','weakFx','weakFz','weakForceBudget'});
 writetable(writable,fullfile(folder,'force_sensitivity.csv'));
 requested=[0;0.01];
 clipped=interp1(r.time,limitedChanges(),'linear','pp');
 for duration=[.002,.005]
  for mode=0:2
   sol=ode15s(@trial,[0,duration],y0,odeset('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',1e-4,'Events',@stop));
   target=interp1(r.time,r.state(:,7:12),sol.x(end),'spline');
   fprintf('mode=%d target=%g end=%.9g velocity error=%.9g\n',mode,duration,sol.x(end),norm(sol.y(7:12,end)-target',inf));
  end
 end
 return
end
for legacy=[true,false]
 for perturbation=[0,1e-8]
  start=y0; start(12)=start(12)+perturbation;
  sol=ode15s(@evaluate,[0,r.time(end)],start,odeset('RelTol',1e-9,'AbsTol',1e-11,'MaxStep',1e-4,'Events',@stop));
  target=interp1(r.time,r.state(:,7:12),sol.x,'spline')';
  fprintf('legacy=%d perturbation=%g end=%.9g / %.9g s, final velocity error=%.9g\n', ...
   legacy,perturbation,sol.x(end),r.time(end),norm(sol.y(7:12,end)-target(:,end),inf));
 end
end
 function dy=evaluate(t,y)
  if legacy
   a=motion_equation_stage4(y(1:6),y(7:12),force(t)',p);
   dy=[y(7:12);a];
  else
   dy=rhs(t,y);
  end
 end
 function [dy,map]=rhs(t,y,delta)
  if nargin<3, delta=zeros(2,1); end
  u=tau(t);
  [base,f]=torque_dynamics_stage4(y,u,p);
  [hip,fh]=torque_dynamics_stage4(y,u+[1,0],p);
  [knee,fk]=torque_dynamics_stage4(y,u+[0,1],p);
  map=[fh(1:2)-f(1:2);fk(1:2)-f(1:2)]';
  dy=base+[hip-base,knee-base]*(map\((force(t)-f(1:2))'+delta));
 end
 function change=limitedChanges()
  change=zeros(numel(r.time),2);
  for j=1:numel(r.time)
   [~,map]=rhs(r.time(j),r.state(j,1:12)');
   [U,S,~]=svd(map);
   components=U'*requested;
   limit=budget*diag(S)/sqrt(2);
   change(j,:)=(U*max(-limit,min(limit,components)))';
  end
 end
 function dy=trial(t,y)
  delta=zeros(2,1);
  if mode==1, delta=requested; end
  if mode==2, delta=reshape(ppval(clipped,t),2,1); end
  dy=rhs(t,y,delta);
 end
 function runBacktracking()
  % A small vertical-force tracking problem isolates the update mechanism.
  target=[0;0.01];
  options=optimoptions('fmincon','Display','off','OptimalityTolerance',1e-10);
  proposal=fmincon(@(delta) sum((delta-target).^2),zeros(2,1),[],[],[],[],[],[],[],options);
  path=fullfile(folder,'force_backtracking.txt');
  fid=fopen(path,'w');
  cleanup=onCleanup(@() fclose(fid));
  fprintf(fid,'Constant force proposal [N]: %.9g %.9g\n',proposal);
  % Apply alpha=1 and alpha=0 along the strong and weak force directions.
  projected=zeros(numel(r.time),2);
  for j=1:numel(r.time)
   [~,map]=rhs(r.time(j),r.state(j,1:12)');
   [U,~,~]=svd(map);
   projected(j,:)=(U(:,1)*(U(:,1)'*proposal))';
  end
  directional=griddedInterpolant(r.time,projected,'linear');
  fprintf(fid,'Directional force change at contact [N]: %.9g %.9g\n',projected(1,:));
  fprintf(fid,'Velocity error limit: 0.1 rad/s at 41 samples\n');
  for duration=[.002,r.time(end)]
   baseline=measure(duration,zeros(2,1));
   fprintf(fid,'Window %.9g baseline end %.9g velocity error %.9g\n',duration,baseline);
   outcome=measure(duration,directional);
   fprintf(fid,'Directional update end %.9g velocity error %.9g\n',outcome);
   accepted=false;
   for alpha=2.^-(0:10)
    delta=alpha*proposal;
    outcome=measure(duration,delta);
    accepted=outcome(1)>=duration && outcome(2)<=.1 && norm(delta-target)<norm(target);
    fprintf(fid,'alpha %.9g end %.9g velocity error %.9g accepted %d\n',alpha,outcome,accepted);
    if accepted, break; end
   end
  end
  clear cleanup
  fprintf('%s',fileread(path));
 end
 function outcome=measure(duration,delta)
  if isnumeric(delta)
   input=@(~) delta;
  else
   input=@(t) delta(t)';
  end
  sol=ode15s(@(t,y) rhs(t,y,input(t)),[0,duration],y0,...
   odeset('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',1e-4,'Events',@stop));
  times=linspace(0,sol.x(end),41);
  reference=interp1(r.time,r.state(:,10:12),times,'spline')';
  state=deval(sol,times);
  outcome=[sol.x(end),max(abs(state(10:12,:)-reference),[],'all')];
 end
 function [value,terminal,direction]=stop(~,y)
  value=100-max(abs(y(10:12))); terminal=1; direction=-1;
 end
end
