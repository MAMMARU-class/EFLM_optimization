function b=prescribed_grf_motion(a,p,n,cfg,positionOnly,includeForces)
% Layout 4: independent stance time, shared x/z basis, actual Fx controls.
if nargin<5, positionOnly=false; end
if nargin<6, includeForces=false; end
ix=cfg.index; v=a(1); angle=a(2); r0=a(3); Ts=a(4); D=a(5);
if isfield(cfg,'adaptiveSwing') && cfg.adaptiveSwing
 if isfield(cfg,'adaptiveFlightTime') && cfg.adaptiveFlightTime
  D=Ts/(Ts+a(5));
 else
  D=2*Ts/(Ts+a(5));
 end
end
Tf=Ts*(1/D-1); T=Ts/D;
cx=[0;a(ix.fx)';0]; cz=[0;a(ix.fz)';0];
endpoint=spline_operators(cfg.controlCount,1);
Sz=endpoint.I*cz;
if Sz<=0, error('EFLM:VerticalImpulse','Zero vertical shape area.'); end
Az=p.m*p.g/(D*Sz);
vz0=p.g*(Ts*((endpoint.I-endpoint.J)*cz)/Sz-T/2);
u=(1-cos(linspace(0,pi,n)'))/2; t=Ts*u;
op=spline_operators(cfg.controlCount,u);
x0=-r0*sin(angle); z0=r0*cos(angle);
x=x0+v*t+Ts^2*op.J*cx/p.m;
z=z0+vz0*t+Az*Ts^2*op.J*cz/p.m-p.g*t.^2/2;
if positionOnly
 b=struct('x',x,'z',z);
 if includeForces
  b.Fx=op.B*cx;
  b.Fz=Az*op.B*cz;
 end
 return;
end
Fx=op.B*cx; Fz=Az*op.B*cz;
vx=v+Ts*op.I*cx/p.m;
vz=vz0+Az*Ts*op.I*cz/p.m-p.g*t;
b=struct('t',t,'x',x,'z',z,'vx',vx,'vz',vz,'Fx',Fx,'Fz',Fz,...
 'dFx',op.D*cx/Ts,'dFz',Az*op.D*cz/Ts,'Ts',Ts,'Tf',Tf,'T',T,'r0',r0,'vz0',vz0);
b.flightTime=[0;Tf];
b.flightX=[x(end);x(end)+vx(end)*Tf];
b.flightZ=[z(end);z(end)+vz(end)*Tf-p.g*Tf^2/2];
b.flightVx=[vx(end);vx(end)]; b.flightVz=[vz(end);vz(end)-p.g*Tf];
b.distance=b.flightX(end)-x0; b.speed=b.distance/T;
b.periodic=[b.flightZ(end)-z0,b.flightVx(end)-v,b.flightVz(end)-vz0];
if ~isfield(cfg,'flightEndpointsOnly') || ~cfg.flightEndpointsOnly
 b=sample_grf_flight(b,p);
end
capacity=p.frictionCoefficient*Az*cz;
controlConstraints=[cx(2:end-1)-capacity(2:end-1);-cx(2:end-1)-capacity(2:end-1)]/(p.m*p.g);
curveConstraints=zeros(0,1);
b.horizontalGRF=struct('shapeConstraints',controlConstraints,'normalizedImpulse',endpoint.I*cx/(p.m*p.g));
b.verticalGRF=struct('shapeConstraints',curveConstraints,'normalizationResidual',sum(cz)-1);
b.grf=struct('cx',cx,'cz',cz,'Ax',1,'Az',Az,'kind',cfg.curveType);
end
