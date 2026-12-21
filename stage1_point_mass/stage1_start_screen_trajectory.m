function trajectory=stage1_start_screen_trajectory(a,p,cfg,endpoint,op,u)
% Position and GRF only, with spline operators shared across start attempts.
ix=cfg.index; Ts=a(4);
if isfield(cfg,'adaptiveSwing') && cfg.adaptiveSwing
 if isfield(cfg,'adaptiveFlightTime') && cfg.adaptiveFlightTime
  T=Ts+a(5);
 else
  T=(Ts+a(5))/2;
 end
else
 T=Ts/a(5);
end
cx=[0;a(ix.fx)';0]; cz=[0;a(ix.fz)';0];
Sz=endpoint.I*cz;
if Sz<=0, error('EFLM:VerticalImpulse','Zero vertical shape area.'); end
Az=p.m*p.g*T/(Ts*Sz);
vz0=p.g*(Ts*((endpoint.I-endpoint.J)*cz)/Sz-T/2);
t=Ts*u;
trajectory.x=-a(3)*sin(a(2))+a(1)*t+Ts^2*(op.J*cx)/p.m;
trajectory.z=a(3)*cos(a(2))+vz0*t+Az*Ts^2*(op.J*cz)/p.m-p.g*t.^2/2;
trajectory.Fx=op.B*cx;
trajectory.Fz=Az*(op.B*cz);
end
