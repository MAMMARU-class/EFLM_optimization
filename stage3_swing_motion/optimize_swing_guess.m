function out=optimize_swing_guess(from,to,p,cfg)
% Kinematic initial guess: prescribed ballistic body, massless links, point foot.
% Spring displacement is interpolated between stance endpoints, not optimized.
Tf=from.body.Tf; assert(Tf>0,'Positive flight duration required.');
n=cfg.controlCount; u=linspace(0,1,cfg.nodes)';
[B,D,A]=basis(n,u); [E,V,W]=basis(n,[0;1]);
start=boundary(from,numel(from.body.t),p); finish=boundary(to,1,p);
H=[E(1,:);V(1,:)/Tf;W(1,:)/Tf^2;E(2,:);V(2,:)/Tf;W(2,:)/Tf^2];
rhs=[start;finish];
C0=H\rhs; Z=null(H); % Boundary constraints hold for every optimization variable.
reference=(1-u)*start(1,:)+u*finish(1,:);
Y0=(B*Z)\(reference-B*C0);
options=optimoptions('fmincon','Display','off','Algorithm','sqp',...
 'MaxIterations',cfg.maxIterations,'MaxFunctionEvaluations',cfg.maxEvaluations,...
 'ConstraintTolerance',cfg.constraintTolerance);
[y,~,flag,info]=fmincon(@objective,Y0(:),[],[],[],[],[],[],@constraints,options);
C=C0+Z*reshape(y,[],2);
u=linspace(0,1,cfg.finalNodes)'; [B,D,A]=basis(n,u);
out=evaluate(C); out.controls=C; out.exitflag=flag; out.solver=info;
out.boundaryResidual=H*C-rhs;
out.maxViolation=max([0;out.constraints;abs(out.boundaryResidual(:))]);
out.valid=isfinite(out.cost) && out.maxViolation<=cfg.constraintTolerance;
out.touchdownVelocityBefore=out.footVelocity(end,:);
out.touchdownVelocityAfter=[0 0];
out.model='Prescribed ballistic body; 1-point foot inertia; interpolated passive spring displacement';

 function f=objective(y)
  r=evaluate(C0+Z*reshape(y,[],2)); f=r.cost;
 end
 function [c,e]=constraints(y)
  r=evaluate(C0+Z*reshape(y,[],2)); c=r.constraints; e=[];
 end
 function r=evaluate(C)
  t=u*Tf; v=B*C; vd=D*C/Tf; va=A*C/Tf^2;
  l=v(:,1); th=v(:,2); ld=vd(:,1); td=vd(:,2);
  er=[sin(th),-cos(th)]; et=[cos(th),sin(th)];
  rel=l.*er; relv=ld.*er+l.*td.*et;
  rela=(va(:,1)-l.*td.^2).*er+(2*ld.*td+l.*va(:,2)).*et;
  body=from.body;
  hip=[body.x(end)+body.vx(end)*t,body.z(end)+body.vz(end)*t-p.g*t.^2/2];
  hipv=[body.vx(end)+zeros(size(t)),body.vz(end)-p.g*t];
  spring=from.s(end)+(to.s(1)-from.s(end))*(10*u.^3-15*u.^4+6*u.^5);
  k=ones(size(u))*mean(p.jointLower(2)+[0 p.jointUpper(2)-p.jointLower(2)]);
  for it=1:20
   geo=exact_polar_geometry(k,spring,p);
   step=(geo.R-l)./geo.Rk;
   k=max(p.jointLower(2),min(p.jointUpper(2),k-max(-.15,min(.15,step))));
  end
  geo=exact_polar_geometry(k,spring,p); h=pi/2-th-geo.beta;
  q=[h k]; qd=[gradient(h,t),gradient(k,t)]; qdd=[gradient(qd(:,1),t),gradient(qd(:,2),t)];
  Jh=[rel(:,2),-rel(:,1)]; Jk=geo.Rk.*er-l.*geo.Bk.*et;
  inertial=cfg.footMass*rela; % hip acceleration equals gravity, so gravity cancels.
  tau=[sum(Jh.*inertial,2),sum(Jk.*inertial,2)];
  L=p.lengthScale; timeRef=sqrt(L/p.g);
  terms=[sum((qdd*timeRef^2).^2,2),sum((tau/(cfg.footMass*p.g*L)).^2,2),...
   (l.^2.*td/(L^2/timeRef)).^2];
  c=[reshape(q-p.jointUpper,[],1);reshape(p.jointLower-q,[],1);...
   reshape(abs(qd)/(p.rpmLimit*2*pi/60)-1,[],1);...
   (cfg.minimumHeight-hip(:,2)-rel(:,2))/L; -l/L;...
   (abs(geo.R-l)-1e-8)/L; abs(th)/pi-1];
  r=struct('t',t,'l',l,'theta',th,'q',q,'qd',qd,'qdd',qdd,'tau',tau,...
   'foot',hip+rel,'footVelocity',hipv+relv,'springDisplacement',spring,...
   'costTerms',trapz(t,terms)/timeRef,'cost',trapz(t,terms*cfg.weights')/timeRef,'constraints',c);
 end
end

function b=boundary(r,i,p)
x=-r.body.x(i); z=-r.body.z(i); vx=-r.body.vx(i); vz=-r.body.vz(i);
ax=-r.body.Fx(i)/p.m; az=p.g-r.body.Fz(i)/p.m;
l=hypot(x,z); ld=(x*vx+z*vz)/l;
th=atan2(x,-z); td=(-z*vx+x*vz)/l^2;
la=(vx^2+vz^2+x*ax+z*az-ld^2)/l;
ta=(-z*ax+x*az)/l^2-2*ld*td/l;
b=[l th;ld td;la ta];
end

function [B,D,A]=basis(n,u)
k=[zeros(1,4),(1:n-4)/(n-3),ones(1,4)];
B=bspline_basis(u,k,3); Q=bspline_basis(u,k,2); R=bspline_basis(u,k,1);
dQ=zeros(numel(u),n+1);
for i=1:n+1
 a=k(i+2)-k(i); b=k(i+3)-k(i+1);
 if a>0, dQ(:,i)=dQ(:,i)+2/a*R(:,i); end
 if b>0, dQ(:,i)=dQ(:,i)-2/b*R(:,i+1); end
end
D=zeros(size(B)); A=D;
for i=1:n
 a=k(i+3)-k(i); b=k(i+4)-k(i+1);
 if a>0, D(:,i)=D(:,i)+3/a*Q(:,i); A(:,i)=A(:,i)+3/a*dQ(:,i); end
 if b>0, D(:,i)=D(:,i)-3/b*Q(:,i+1); A(:,i)=A(:,i)-3/b*dQ(:,i+1); end
end
end
