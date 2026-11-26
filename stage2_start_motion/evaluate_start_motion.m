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
terminal=[(b.flightZ(end)-cfg.target.z)/p.lengthScale;...
 (b.flightVx(end)-cfg.target.vx)/cfg.velocityScale;...
 (b.flightVz(end)-cfg.target.vz)/cfg.velocityScale];
r.equalityConstraints=[r.equalityConstraints;terminal(1)];
r.maxViolation=max([0;r.constraints;abs(r.equalityConstraints)]);
r.objective=r.energy;
r.terminalResidual=[b.flightZ(end)-cfg.target.z,b.flightVx(end)-cfg.target.vx,b.flightVz(end)-cfg.target.vz];
r.initialStatic=struct('springDisplacement',r.s(1),'jointAngles',r.angles(1,:),...
 'jointTorque',r.tau(1,:),'angularVelocity',r.angularVelocity(1,:));
end
