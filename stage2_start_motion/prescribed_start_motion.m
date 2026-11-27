function b=prescribed_start_motion(a,p,n,cfg)
Ts=a(1); D=a(2); T=Ts/D; Tf=T-Ts;
cx=[0;0;a(cfg.index.fx)';0]; zshape=a(cfg.index.fz)';
ep=bspline_operators(cfg.controlCount,1); mg=p.m*p.g;
initial=struct('x',0,'z',cfg.initialLegLength,'vx',0,'vz',0,'forceZ',mg);
if isfield(cfg,'initialState'), initial=cfg.initialState; end
% The first two controls give static force and zero force derivative at t=0.
base=[initial.forceZ;initial.forceZ;zeros(cfg.controlCount-2,1)];
area=ep.I(3:end-1)*zshape;
if area<=0, error('EFLM:Shape','Zero vertical shape area.'); end
Az=(p.m*(p.g*T+cfg.target.vz-initial.vz)/Ts-ep.I*base)/area;
cz=base; cz(3:end-1)=Az*zshape;
if isfield(cfg,'deriveInitialHeight') && cfg.deriveInitialHeight
 % Exact weighted impulse: integral (T-t)*Fz(t) dt.
 height=cfg.target.z-initial.vz*T-Ts*((T-Ts)*ep.I+Ts*ep.J)*cz/p.m+p.g*T^2/2;
 angle=cfg.initialLegAngle;
 if ~isfinite(height) || height<=0 || cos(angle)<=0
  error('EFLM:InitialHeight','Derived initial height is not positive.');
 end
 initial.z=height; initial.x=-height*tan(angle);
end
u=(1-cos(linspace(0,pi,n)'))/2; t=Ts*u;
op=bspline_operators(cfg.controlCount,u);
vx=initial.vx+Ts*op.I*cx/p.m; x=initial.x+initial.vx*t+Ts^2*op.J*cx/p.m;
vz=initial.vz+Ts*op.I*cz/p.m-p.g*t;
z=initial.z+initial.vz*t+Ts^2*op.J*cz/p.m-p.g*t.^2/2;
b=struct('t',t,'x',x,'z',z,'vx',vx,'vz',vz,'Fx',op.B*cx,'Fz',op.B*cz,...
 'dFx',op.D*cx/Ts,'dFz',op.D*cz/Ts,'Ts',Ts,'Tf',Tf,'T',T,...
 'r0',hypot(initial.x,initial.z),'vz0',initial.vz);
b.flightTime=linspace(0,Tf,max(3,ceil(n*Tf/Ts)))'; f=b.flightTime;
b.flightX=x(end)+vx(end)*f; b.flightZ=z(end)+vz(end)*f-p.g*f.^2/2;
b.flightVx=repmat(vx(end),size(f)); b.flightVz=vz(end)-p.g*f;
b.distance=b.flightX(end)-initial.x; b.speed=b.distance/T;
b.periodic=[b.flightZ(end)-cfg.target.z,b.flightVx(end)-cfg.target.vx,b.flightVz(end)-cfg.target.vz];
cone=[cx-p.frictionCoefficient*cz;-cx-p.frictionCoefficient*cz;-cz]/mg;
b.horizontalGRF=struct('shapeConstraints',cone,'normalizedImpulse',(initial.vx+Ts*ep.I*cx/p.m-cfg.target.vx)/cfg.velocityScale);
b.verticalGRF=struct('shapeConstraints',zeros(0,1),'normalizationResidual',sum(zshape)-1);
b.grf=struct('cx',cx,'cz',cz,'Ax',1,'Az',1,'kind','bspline');
b.verticalShape=zshape; b.verticalAmplitude=Az;
b.landingFootX=b.flightX(end)-cfg.target.xRelative;
end
