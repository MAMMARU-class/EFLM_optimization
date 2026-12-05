function r=evaluate_start_motion(a,p,tab,cfg)
r=sim_cycle_stage1_point_mass(a,p,tab,cfg,cfg.nodes);
b=r.body;
% Friction and impulse imply T >= (|Delta vx|/mu - Delta vz)/g.
% Keep this necessary condition explicit for the local solver and diagnostics.
durationLowerBound=(cfg.minimumNecessaryTime-b.T)/...
 max(cfg.minGaitDuration,abs(cfg.minimumNecessaryTime));
r.constraints=[r.constraints;durationLowerBound];
r.constraintEnvelope=[r.constraintEnvelope;durationLowerBound];
r.durationLowerBound=durationLowerBound;
if isfield(cfg,'maximumFlightTime')
 flightUpperBound=(b.Tf-cfg.maximumFlightTime)/cfg.maximumFlightTime;
 r.constraints=[r.constraints;flightUpperBound];
 r.constraintEnvelope=[r.constraintEnvelope;flightUpperBound];
 r.flightUpperBound=flightUpperBound;
end
if isfield(cfg,'maximumTakeoffLegLength')
 r.takeoffLegLength=hypot(b.x(end),b.z(end));
 violation=(r.takeoffLegLength-cfg.maximumTakeoffLegLength)/p.lengthScale;
 r.constraints=[r.constraints;violation];
 r.constraintEnvelope=[r.constraintEnvelope;violation];
end
terminal=[(b.flightZ(end)-cfg.target.z)/p.lengthScale;...
 (b.flightVx(end)-cfg.target.vx)/cfg.velocityScale;...
 (b.flightVz(end)-cfg.target.vz)/cfg.velocityScale];
derived=isfield(cfg,'deriveInitialHeight') && cfg.deriveInitialHeight;
if ~derived, r.equalityConstraints=[r.equalityConstraints;terminal(1)]; end
r.maxViolation=max([0;r.constraints;abs(r.equalityConstraints)]);
r.objective=r.energy;
if derived
 if b.distance<=0, error('EFLM:Distance','CoT requires positive displacement.'); end
 r.legLengthPenalty=((b.r0-cfg.r_ref)/cfg.r_ref)^2;
 r.objective=r.cot+r.legLengthPenalty;
 r.objectiveTerms=[r.cot,r.legLengthPenalty];
end
r.terminalResidual=[b.flightZ(end)-cfg.target.z,b.flightVx(end)-cfg.target.vx,b.flightVz(end)-cfg.target.vz];
r.initialStatic=struct('springDisplacement',r.s(1),'jointAngles',r.angles(1,:),...
 'jointTorque',r.tau(1,:),'angularVelocity',r.angularVelocity(1,:));
end
