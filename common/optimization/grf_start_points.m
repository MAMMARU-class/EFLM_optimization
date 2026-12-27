function points=grf_start_points(stream,count,cfg,problem,isBroad,isFirst,onGenerated)
% Feasible time, z-simplex and Fx cone/zero-impulse starts. Physical Fx stays
% a direct optimization variable; this projection is only start generation.
if nargin<7, onGenerated=[]; end
p=robot_parameters(); lo=cfg.lower; width=cfg.upper-lo;
adaptive=isfield(cfg,'adaptiveSwing') && cfg.adaptiveSwing;
flightTiming=adaptive && isfield(cfg,'adaptiveFlightTime') && cfg.adaptiveFlightTime;
if isfield(cfg,'legCount'), p=apply_hip_motor_mass(p,cfg.legCount); end
if isfield(cfg,'startMass'), p.m=cfg.startMass; end
lb=lo+problem.lb.*width; ub=lo+problem.ub.*width;
assert(all(lb<=ub),'EFLM:Bounds','Start-generation bounds are empty.');
op=spline_operators(cfg.controlCount,1); w=op.I(2:end-1);
screenU=(1-cos(linspace(0,pi,cfg.nodes)'))/2;
screenOp=spline_operators(cfg.controlCount,screenU);
points=zeros(count,numel(lo)); seed=lo+problem.x0.*width;
kept=0;
legLengthRange=[0.16,0.345]; % m; upper limit rounded outward from mechanism reach
trajectoryCfg=cfg;
trajectoryCfg.flightEndpointsOnly=true;
maxAttempts=10000;
if isfield(cfg,'startMaxAttempts'), maxAttempts=cfg.startMaxAttempts; end
if isfield(cfg,'toeAngleStartTable')
 toeTable=cfg.toeAngleStartTable;
else
 springEnabled=~isfield(cfg,'springEnabled') || cfg.springEnabled;
 toeTable=build_toe_angle_start_table(p,springEnabled);
end
row=0;
while row<count
 % Give the selected broad center a chance to repair dense-grid violations.
 seedTimingOK=~adaptive || (seed(5)>seed(4) && (seed(4)+seed(5))/2>=cfg.minGaitDuration);
 if flightTiming, seedTimingOK=true; end
 if row==0 && isFirst && seedTimingOK && (~isBroad || reachesStance(seed))
  row=row+1;
  kept=kept+1;
  points(kept,:)=problem.x0;
  if ~isempty(onGenerated), onGenerated(row); end
  continue;
 end
 accepted=false;
 rejected=zeros(1,5); % friction, leg length, toe angle, hip torque, knee torque
 for attempt=1:maxAttempts
  a=lb+rand(stream,1,numel(lo)).*(ub-lb);
  if flightTiming
   % a(4) and a(5) were sampled independently from their physical bounds.
   duty=a(4)/(a(4)+a(5));
  elseif adaptive
   minStance=max(lb(4),2*cfg.minGaitDuration-ub(5));
   maxStance=min(ub(4),ub(5)-1e-8);
   if minStance>maxStance, break; end
   a(4)=minStance+rand(stream)*(maxStance-minStance);
   minSwing=max([lb(5),a(4)+1e-8,2*cfg.minGaitDuration-a(4)]);
   a(5)=minSwing+rand(stream)*(ub(5)-minSwing);
   duty=2*a(4)/(a(4)+a(5));
  else
  minTs=max(lb(4),cfg.minGaitDuration*lb(5));
  if minTs>ub(4), error('EFLM:Bounds','No feasible duration in start box.'); end
  a(4)=minTs+rand(stream)*(ub(4)-minTs);
  maxD=min(ub(5),a(4)/cfg.minGaitDuration);
  a(5)=lb(5)+rand(stream)*(maxD-lb(5));
  duty=a(5);
  end
  iz=cfg.index.fz; ix=cfg.index.fx;
  if isBroad
   z=a(iz)/sum(a(iz));
  else
   z=balance_grf_within_bounds(a(iz),lb(iz),ub(iz),ones(size(w)),1);
  end
  capacity=p.frictionCoefficient*p.m*p.g*z/(duty*(w*z'));
  lowerFx=max(lb(ix),-capacity); upperFx=min(ub(ix),capacity);
  if any(lowerFx>upperFx) || w*lowerFx'>1e-10 || w*upperFx'<-1e-10
   rejected(1)=rejected(1)+1;
   continue;
  end
  trial=lowerFx+rand(stream,1,numel(ix)).*(upperFx-lowerFx);
  fx=balance_grf_within_bounds(trial,lowerFx,upperFx,w,0);
  a(iz)=z; a(ix)=fx;
  [passesScreen,failedCheck]=reachesStance(a);
  if ~passesScreen && isfield(cfg,'alternateStartTable') && attempt>min(100,maxAttempts/2)
   % In a shared narrow box accept geometry reachable by either model.
   toeTable=cfg.alternateStartTable;
   [passesScreen,failedCheck]=reachesStance(a);
   toeTable=cfg.toeAngleStartTable;
  end
  if ~passesScreen
   rejected(failedCheck)=rejected(failedCheck)+1;
   continue;
  end
  accepted=true; break;
 end
 if ~accepted
  if ~isBroad || adaptive
   % Exhausting a retry block does not consume a requested start.
   % Continue drawing until this slot has an accepted candidate.
   drawnow;
   continue;
  end
  % The incumbent is a guaranteed fallback only if it satisfies the new box.
  a=seed; b=prescribed_grf_motion(a,p,3,trajectoryCfg);
  duty=a(5);
  if ~reachesStance(a) || any(a<lb-1e-9 | a>ub+1e-9) || a(4)/duty<cfg.minGaitDuration-1e-9 || ...
    max(b.horizontalGRF.shapeConstraints)>1e-8 || abs(b.horizontalGRF.normalizedImpulse)>1e-8
   error('EFLM:StartGeneration',...
    ['Start %d/%d: no acceptable candidate after %d attempts. ' ...
     'Rejections by first failed check: friction=%d, leg length=%d, toe angle=%d, hip torque=%d, knee torque=%d.'],...
    row,count,maxAttempts,rejected(1),rejected(2),rejected(3),rejected(4),rejected(5));
  end
 end
 kept=kept+1;
 row=row+1;
 points(kept,:)=(a-lo)./width;
 if ~isempty(onGenerated), onGenerated(row); end
end
points=points(1:kept,:);
 function [inside,failedCheck]=reachesStance(a)
  trajectory=stage1_start_screen_trajectory(a,p,cfg,op,screenOp,screenU);
  torqueScreen=true;
  if isfield(cfg,'startTorqueScreen'), torqueScreen=cfg.startTorqueScreen; end
  [inside,failedCheck]=check_grf_start_geometry(trajectory,p,toeTable,legLengthRange,cfg.constraintTolerance,torqueScreen);
 end
end
