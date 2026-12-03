function points=start_motion_points(stream,count,p,cfg,tab,lb,ub,seed,isFirst,onGenerated)
% Generate starts satisfying the timing, impulse and stance screening checks.
lo=cfg.lower; span=cfg.upper-lo;
lower=lo+lb.*span; upper=lo+ub.*span;
ix=cfg.index.fx; iz=cfg.index.fz;
op=spline_operators(cfg.controlCount,1);
weights=op.I(3:end-1);
deltaVx=cfg.target.vx-cfg.initialState.vx;
minPeriod=max(cfg.minGaitDuration,cfg.minimumNecessaryTime);
flightMax=cfg.maximumFlightTime;
dutyLo=max([lower(2),lower(1)/(lower(1)+flightMax),1-flightMax/minPeriod]);
dutyHi=min(upper(2),upper(1)/minPeriod);
assert(dutyLo<=dutyHi,'No feasible timing in the start-point box.');
assert(sum(lower(iz))<=1+1e-10 && sum(upper(iz))>=1-1e-10,...
 'The start-point box cannot normalize the vertical controls.');
toeTable=tab.startGeometry;
legRange=[0,p.L1+p.L2+p.L4-p.LB];
if ~isempty(toeTable)
 legRange=[max(0,toeTable.minRadius-.001),toeTable.maxRadius+.001];
end
seedPhysical=lo+seed.*span;
seedOK=validSeed(seedPhysical);
points=zeros(count,numel(lo));
for row=1:count
 if row==1 && isFirst && seedOK
  points(row,:)=seed;
  onGenerated(row);
  continue;
 end
 accepted=false; rejected=zeros(1,6);
 for attempt=1:cfg.startMaxAttempts
  a=lower+rand(stream,1,numel(lo)).*(upper-lower);
  duty=dutyLo+rand(stream)*(dutyHi-dutyLo);
  stanceLo=max(lower(1),duty*minPeriod);
  stanceHi=min(upper(1),duty/(1-duty)*flightMax);
  a(1)=stanceLo+rand(stream)*max(0,stanceHi-stanceLo);
  a(2)=duty;
  a(iz)=balance_grf_within_bounds(a(iz),lower(iz),upper(iz),ones(size(weights)),1);
  cz=prescribed_start_motion(a,p,3,cfg,'controls');
  cap=p.frictionCoefficient*cz(3:end-1)';
  fxLo=max(lower(ix),-cap); fxHi=min(upper(ix),cap);
  target=p.m*deltaVx/a(1);
  if any(cz<0) || any(fxLo>fxHi) || weights*fxLo'>target+1e-10 || weights*fxHi'<target-1e-10
   rejected(1)=rejected(1)+1;
   continue;
  end
  trial=fxLo+rand(stream,1,numel(ix)).*(fxHi-fxLo);
  a(ix)=balance_grf_within_bounds(trial,fxLo,fxHi,weights,target);
  [accepted,reason]=screen(a);
  if accepted, break; end
  rejected(reason)=rejected(reason)+1;
 end
 if ~accepted
  if ~seedOK
   error('EFLM:StartGeneration',...
    ['Stage 2 start %d/%d failed after %d attempts. Rejections: ' ...
     'friction/impulse=%d, leg length=%d, toe angle=%d, hip torque=%d, knee torque=%d, initial height=%d.'],...
    row,count,cfg.startMaxAttempts,rejected(1),rejected(2),rejected(3),rejected(4),rejected(5),rejected(6));
  end
  a=seedPhysical;
 end
 points(row,:)=(a-lo)./span;
 onGenerated(row);
end

 function ok=validSeed(a)
  target=p.m*deltaVx/a(1);
  ok=all(a>=lower-1e-10 & a<=upper+1e-10) && ...
   a(1)/a(2)>=minPeriod-1e-10 && a(1)*(1/a(2)-1)<=flightMax+1e-10 && ...
   abs(sum(a(iz))-1)<=cfg.constraintTolerance && ...
   abs(weights*a(ix)'-target)*a(1)/p.m<=cfg.constraintTolerance*cfg.velocityScale;
  if ~ok, return; end
  cz=prescribed_start_motion(a,p,3,cfg,'controls');
  cap=p.frictionCoefficient*cz(3:end-1)';
  ok=all(cz>=0) && all(abs(a(ix))<=cap+cfg.constraintTolerance*p.m*p.g) && screen(a);
 end

 function [ok,reason]=screen(a)
  try
   trajectory=prescribed_start_motion(a,p,cfg.nodes,cfg,'screen');
  catch failure
   if ~strcmp(failure.identifier,'EFLM:InitialHeight'), rethrow(failure); end
   ok=false; reason=6; return;
  end
  [ok,reason]=check_grf_start_geometry(trajectory,p,toeTable,legRange,cfg.constraintTolerance);
 end
end
