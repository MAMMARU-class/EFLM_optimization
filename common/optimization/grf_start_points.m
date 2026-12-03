function points=grf_start_points(stream,count,cfg,problem,isBroad,isFirst,onGenerated)
% Feasible time, z-simplex and Fx cone/zero-impulse starts. Physical Fx stays
% a direct optimization variable; this projection is only start generation.
if nargin<7, onGenerated=[]; end
p=robot_parameters(); lo=cfg.lower; width=cfg.upper-lo;
lb=lo+problem.lb.*width; ub=lo+problem.ub.*width;
op=spline_operators(cfg.controlCount,1); w=op.I(2:end-1);
points=zeros(count,numel(lo)); seed=lo+problem.x0.*width;
legLengthRange=[0.16,0.345]; % m; upper limit rounded outward from mechanism reach
trajectoryCfg=cfg;
trajectoryCfg.flightEndpointsOnly=true;
maxAttempts=10000;
if isfield(cfg,'startMaxAttempts'), maxAttempts=cfg.startMaxAttempts; end
if isfield(cfg,'toeAngleStartTable')
 toeTable=cfg.toeAngleStartTable;
else
 toeTable=build_toe_angle_start_table(p);
end
for row=1:count
 if row==1 && isFirst && reachesStance(seed)
  points(row,:)=problem.x0;
  if ~isempty(onGenerated), onGenerated(row); end
  continue;
 end
 accepted=false;
 rejected=zeros(1,5); % friction, leg length, toe angle, hip torque, knee torque
 for attempt=1:maxAttempts
  a=lb+rand(stream,1,numel(lo)).*(ub-lb);
  minTs=max(lb(4),cfg.minGaitDuration*lb(5));
  if minTs>ub(4), error('EFLM:Bounds','No feasible duration in start box.'); end
  a(4)=minTs+rand(stream)*(ub(4)-minTs);
  maxD=min(ub(5),a(4)/cfg.minGaitDuration);
  a(5)=lb(5)+rand(stream)*(maxD-lb(5));
  iz=cfg.index.fz; ix=cfg.index.fx;
  if isBroad
   z=a(iz)/sum(a(iz));
  else
   z=balanceWithinBounds(a(iz),lb(iz),ub(iz),ones(size(w)),1);
  end
  capacity=p.frictionCoefficient*p.m*p.g*z/(a(5)*(w*z'));
  lowerFx=max(lb(ix),-capacity); upperFx=min(ub(ix),capacity);
  if any(lowerFx>upperFx) || w*lowerFx'>1e-10 || w*upperFx'<-1e-10
   rejected(1)=rejected(1)+1;
   continue;
  end
  trial=lowerFx+rand(stream,1,numel(ix)).*(upperFx-lowerFx);
  fx=balanceWithinBounds(trial,lowerFx,upperFx,w,0);
  a(iz)=z; a(ix)=fx;
  [passesScreen,failedCheck]=reachesStance(a);
  if ~passesScreen
   rejected(failedCheck)=rejected(failedCheck)+1;
   continue;
  end
  accepted=true; break;
 end
 if ~accepted
  % The incumbent is a guaranteed fallback only if it satisfies the new box.
  a=seed; b=prescribed_grf_motion(a,p,3,trajectoryCfg);
  if ~reachesStance(a) || any(a<lb-1e-9 | a>ub+1e-9) || a(4)/a(5)<cfg.minGaitDuration-1e-9 || ...
    max(b.horizontalGRF.shapeConstraints)>1e-8 || abs(b.horizontalGRF.normalizedImpulse)>1e-8
   error('EFLM:StartGeneration',...
    ['Start %d/%d: no acceptable candidate after %d attempts. ' ...
     'Rejections by first failed check: friction=%d, leg length=%d, toe angle=%d, hip torque=%d, knee torque=%d.'],...
    row,count,maxAttempts,rejected(1),rejected(2),rejected(3),rejected(4),rejected(5));
  end
 end
 points(row,:)=(a-lo)./width;
 if ~isempty(onGenerated), onGenerated(row); end
end
 function [inside,failedCheck]=reachesStance(a)
  failedCheck=2;
  trajectory=prescribed_grf_motion(a,p,cfg.nodes,cfg,true,true);
  legLength=hypot(trajectory.x,trajectory.z);
  inside=all(legLength>=legLengthRange(1) & legLength<=legLengthRange(2));
  if ~inside, return; end
  moment=trajectory.z.*trajectory.Fx-trajectory.x.*trajectory.Fz;
  torqueLimit=p.tauMax*(1+cfg.constraintTolerance);
  inside=all(abs(moment)<=torqueLimit);
  if ~inside, failedCheck=4; return; end
  if isempty(toeTable), return; end
  radialLoad=(trajectory.x.*trajectory.Fx+trajectory.z.*trajectory.Fz)./legLength;
  for node=1:numel(legLength)
   radius=legLength(node);
   if radius<toeTable.minRadius || radius>toeTable.maxRadius, continue; end
   offset=(radius-toeTable.minRadius)/toeTable.step;
   cellIndex=min(numel(toeTable.lower)-1,floor(offset)+1);
   fraction=min(1,offset-(cellIndex-1));
   legAngle=atan2(trajectory.z(node),-trajectory.x(node));
   lower=(1-fraction)*toeTable.lower(cellIndex)+fraction*toeTable.lower(cellIndex+1)-legAngle;
   upper=(1-fraction)*toeTable.upper(cellIndex)+fraction*toeTable.upper(cellIndex+1)-legAngle;
   % An interval entirely inside one periodically repeated downward half-plane.
   turn=floor((lower-pi)/(2*pi));
   if lower>pi+2*pi*turn && upper<2*pi*(turn+1)
    inside=false;
    failedCheck=3;
    return;
   end
   loads=[radialLoad(node),moment(node)];
   torqueAtLower=toeTable.kneeLower(cellIndex,:).*loads;
   torqueAtUpper=toeTable.kneeUpper(cellIndex,:).*loads;
   minTorque=sum(min(torqueAtLower,torqueAtUpper));
   maxTorque=sum(max(torqueAtLower,torqueAtUpper));
   if maxTorque < -torqueLimit || minTorque > torqueLimit
    inside=false;
    failedCheck=5;
    return;
   end
  end
 end
end

function x=balanceWithinBounds(trial,lower,upper,weights,target)
% Move all controls by the same fraction of their remaining room.
if weights*lower'>target+1e-10 || weights*upper'<target-1e-10
 error('EFLM:StartGeneration','Inconsistent equality and box bounds.');
end
residual=weights*trial'-target;
x=trial;
if residual==0, return; end
if residual>0, limit=lower; else, limit=upper; end
limitResidual=weights*limit'-target;
if residual==limitResidual, return; end % Degenerate box within feasibility tolerance.
fraction=min(1,residual/(residual-limitResidual));
x=(1-fraction)*trial+fraction*limit;
end
