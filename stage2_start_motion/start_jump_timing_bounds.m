function timing=start_jump_timing_bounds(p,cfg,initialVx,initialVz,targetVx,targetVz,targetZ)
% Necessary time bounds from horizontal friction and nonnegative takeoff height.
% The rectangular T_st bounds enclose the feasible (T_st,D) wedge; each
% candidate must also satisfy the coupled inequalities below.
dvx=abs(targetVx-initialVx); dvz=targetVz-initialVz;
frictionPeriod=(dvx/p.frictionCoefficient-dvz)/p.g;
minPeriod=max(cfg.minGaitDuration,frictionPeriod);
if targetZ<=0 || ~isfinite(targetZ)
 error('EFLM:InfeasibleTiming','Landing target height must be positive.');
end
maxFlight=(-targetVz+sqrt(targetVz^2+2*p.g*targetZ))/p.g;
duty=cfg.duty(1:2); cap=[0,Inf]; preferredStance=[];
if isfield(cfg,'stanceTime') && ~isempty(cfg.stanceTime)
 cap=cfg.stanceTime(1:2); preferredStance=cfg.stanceTime(3);
end
lower=max(cap(1),duty(1)*minPeriod);
upper=min(cap(2),duty(2)/(1-duty(2))*maxFlight);
if lower>=upper
 error('EFLM:InfeasibleTiming',...
  'No stance-time range: required T >= %.6g s and flight <= %.6g s within the supplied bounds.',...
  minPeriod,maxFlight);
end
activeDuty=[max([duty(1),lower/(lower+maxFlight),1-maxFlight/minPeriod]),...
 min(duty(2),upper/minPeriod)];
if activeDuty(1)>=activeDuty(2)
 error('EFLM:InfeasibleTiming','No duty value permits the derived stance-time range.');
end
initialDuty=min(activeDuty(2),max(activeDuty(1),cfg.duty(3)));
atDuty=[max(lower,initialDuty*minPeriod),...
 min(upper,initialDuty/(1-initialDuty)*maxFlight)];
initialStance=mean(atDuty);
if ~isempty(preferredStance)
 initialStance=min(atDuty(2),max(atDuty(1),preferredStance));
end
timing=struct('stance',[lower,upper,initialStance],...
 'dutyInitial',initialDuty,'dutyFeasible',activeDuty,...
 'minimumPeriod',minPeriod,'frictionPeriod',frictionPeriod,...
 'maximumFlight',maxFlight,'landingHeightUsed',targetZ);
end
