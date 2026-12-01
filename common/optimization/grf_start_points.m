function points=grf_start_points(stream,count,cfg,problem,isBroad,isFirst)
% Feasible time, z-simplex and Fx cone/zero-impulse starts. Physical Fx stays
% a direct optimization variable; this projection is only start generation.
p=robot_parameters(); lo=cfg.lower; width=cfg.upper-lo;
lb=lo+problem.lb.*width; ub=lo+problem.ub.*width;
op=spline_operators(cfg.controlCount,1); w=op.I(2:end-1);
points=zeros(count,numel(lo)); seed=lo+problem.x0.*width;
legLengthRange=[0.16,0.345]; % m; upper limit rounded outward from mechanism reach
trajectoryCfg=cfg;
trajectoryCfg.flightEndpointsOnly=true;
if isfield(cfg,'toeAngleStartTable')
 toeTable=cfg.toeAngleStartTable;
else
 toeTable=build_toe_angle_start_table(p);
end
for row=1:count
 if row==1 && isFirst && reachesStance(seed)
  points(row,:)=problem.x0;
  continue;
 end
 accepted=false;
 for attempt=1:1000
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
  if any(lowerFx>upperFx) || w*lowerFx'>1e-10 || w*upperFx'<-1e-10, continue; end
  trial=lowerFx+rand(stream,1,numel(ix)).*(upperFx-lowerFx);
  fx=balanceWithinBounds(trial,lowerFx,upperFx,w,0);
  a(iz)=z; a(ix)=fx;
  if ~reachesStance(a), continue; end
  accepted=true; break;
 end
 if ~accepted
  % The incumbent is a guaranteed fallback only if it satisfies the new box.
  a=seed; b=prescribed_grf_motion(a,p,3,trajectoryCfg);
  if ~reachesStance(a) || any(a<lb-1e-9 | a>ub+1e-9) || a(4)/a(5)<cfg.minGaitDuration-1e-9 || ...
    max(b.horizontalGRF.shapeConstraints)>1e-8 || abs(b.horizontalGRF.normalizedImpulse)>1e-8
   error('EFLM:StartGeneration','Cannot generate a start satisfying the cone and stance geometry checks.');
  end
 end
 points(row,:)=(a-lo)./width;
end
 function inside=reachesStance(a)
  trajectory=prescribed_grf_motion(a,p,cfg.nodes,cfg,true);
  legLength=hypot(trajectory.x,trajectory.z);
  inside=all(legLength>=legLengthRange(1) & legLength<=legLengthRange(2));
  if ~inside || isempty(toeTable), return; end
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
