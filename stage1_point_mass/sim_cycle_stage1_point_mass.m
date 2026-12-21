function r = sim_cycle_stage1_point_mass(a,p,tab,cfg,n)
% Massless exact EFLM, docs (19a). All stance nodes solved together.
watch=tic; b=prescribed_motion_stage1(a,p,n,cfg); Y=[-b.x,-b.z]; V=[-b.vx,-b.vz];
G=-[b.Fx,b.Fz]; Gd=-[b.dFx,b.dFz];
rad=sqrt(sum(Y.^2,2)); rd=sum(Y.*V,2)./rad;
theta=atan2(-Y(:,2),Y(:,1)); td=(Y(:,2).*V(:,1)-Y(:,1).*V(:,2))./rad.^2;
Fr=sum(Y.*G,2)./rad; Tr=Y(:,2).*G(:,1)-Y(:,1).*G(:,2);
Frd=(sum(V.*G+Y.*Gd,2)-Fr.*rd)./rad;
Trd=V(:,2).*G(:,1)+Y(:,2).*Gd(:,1)-V(:,1).*G(:,2)-Y(:,1).*Gd(:,2);
k=ppval(tab.inverse,min(tab.lRange(2),max(tab.lRange(1),rad)));
s=zeros(n,1); converged=false; epsc=1e-20;
springEnabled=~isfield(cfg,'springEnabled') || cfg.springEnabled;
if springEnabled
 if isfield(tab,'loadSeed')
  inside=rad>=tab.lRange(1) & rad<=tab.lRange(2);
  query=min(tab.lRange(2),max(tab.lRange(1),rad));
  coefficients=zeros(numel(query),numel(tab.loadSeed));
  for column=1:numel(tab.loadSeed)
   values=ppval(tab.loadSeed{column},query);
   coefficients(:,column)=values(:);
  end
  effectiveStiffness=p.ks+Fr.*coefficients(:,3)+Tr.*coefficients(:,4);
  displacement=-(p.preload+Fr.*coefficients(:,1)+Tr.*coefficients(:,2))./effectiveStiffness;
  knee=k+coefficients(:,5).*displacement;
  use=inside & effectiveStiffness>0.1*p.ks & displacement>0 & displacement<=p.smax & ...
   knee>=tab.kRange(1) & knee<=tab.kRange(2);
  k(use)=knee(use); s(use)=displacement(use);
 end
 remaining=(1:n)';
 for it=1:60
  current=exact_polar_geometry(k(remaining),s(remaining),p);
  [Fs,K]=spring_response(s(remaining),p);
  e1=current.R-rad(remaining);
  e2=Fs+Fr(remaining).*current.Rs+Tr(remaining).*current.Bs;
  if any(~isfinite(e1+e2)), error('EFLM:Geometry','Invalid exact closure'); end
  pending=abs(e1)>=1e-13 | abs(e2)>=1e-10;
  remaining=remaining(pending);
  if isempty(remaining), converged=true; break; end
  e1=e1(pending); e2=e2(pending);
  [aa,bb,cc,dd,detj]=systemJacobian(current.Rk(pending),current.Rs(pending),...
   k(remaining),s(remaining),K(pending),Fr(remaining),Tr(remaining));
  dk=(dd.*e1-bb.*e2)./detj; ds=(-cc.*e1+aa.*e2)./detj;
  factor=1./max(1,max(abs(dk)/.10,abs(ds)/.003));
  merit=(e1/p.lengthScale).^2+(e2/(p.ks*p.smax)).^2;
  baseK=k(remaining); baseS=s(remaining);
  retry=(1:numel(remaining))';
  for backtrack=1:24
   rows=remaining(retry);
   kt=baseK(retry)-factor(retry).*dk(retry);
   st=baseS(retry)-factor(retry).*ds(retry);
   dt=exact_polar_geometry(kt,st,p);
   et1=dt.R-rad(rows); et2=spring_response(st,p)+Fr(rows).*dt.Rs+Tr(rows).*dt.Bs;
   trial=(et1/p.lengthScale).^2+(et2/(p.ks*p.smax)).^2;
   bad=~isfinite(trial) | kt<tab.kRange(1) | kt>tab.kRange(2) ...
    | (trial>merit(retry) & merit(retry)>1e-22);
   k(rows(~bad))=kt(~bad); s(rows(~bad))=st(~bad);
   retry=retry(bad);
   if isempty(retry), break; end
   factor(retry)=factor(retry)/2;
  end
  if ~isempty(retry), error('EFLM:Convergence','Exact Newton line search failed'); end
  if toc(watch)>cfg.evaluationSeconds, error('EFLM:Timeout','Evaluation exceeded time budget'); end
 end
 if ~converged, error('EFLM:Convergence','Exact equilibrium did not converge'); end
 % Enforce the unilateral stop at the preloaded reference length.
 atStop=s<0;
 if any(atStop)
  s(atStop)=0;
  k(atStop)=ppval(tab.inverse,rad(atStop));
  for j=1:4
   dt=exact_polar_geometry(k(atStop),s(atStop),p);
   k(atStop)=k(atStop)-(dt.R-rad(atStop))./dt.Rk;
  end
 end
 d=exact_polar_geometry(k,s,p); [Fs,K]=spring_response(s,p);
 e1=d.R-rad; e2=Fs+Fr.*d.Rs+Tr.*d.Bs;
 stopReaction=zeros(n,1);
 stopReaction(atStop)=e2(atStop);
 if any(stopReaction< -1e-8), error('EFLM:Stop','Invalid preload stop reaction'); end
 e2(atStop)=e2(atStop)-stopReaction(atStop);
 [aa,bb,cc,dd,detj]=systemJacobian(d.Rk,d.Rs,k,s,K,Fr,Tr);
 rhs2=-Frd.*d.Rs-Trd.*d.Bs;
 kd=(dd.*rd-bb.*rhs2)./detj; sd=(-cc.*rd+aa.*rhs2)./detj;
 kd(atStop)=rd(atStop)./d.Rk(atStop); sd(atStop)=0;
else
 % Reference-length closure reduces to the scalar equation R(k,0)=r.
 for it=1:4
  d=exact_polar_geometry(k,s,p);
  k=k-(d.R-rad)./d.Rk;
 end
 d=exact_polar_geometry(k,s,p);
 e1=d.R-rad;
 if ~isreal(e1) || any(~isfinite(e1) | abs(e1)>1e-10 | k<tab.kRange(1) | k>tab.kRange(2))
  error('EFLM:Geometry','Fixed-length linkage cannot reach the stance trajectory.');
 end
 kd=rd./d.Rk; sd=s;
 Fs=s; K=s; e2=s; stopReaction=s;
end
h=theta-d.beta; hd=td-d.Bk.*kd-d.Bs.*sd;
tau=[Tr,d.Rk.*Fr+d.Bk.*Tr]; dq=[hd,kd];
qad=d.qak.*kd+d.qas.*sd;
[toe,qa]=eflm_geometry(h,k,s,p);
if ~isreal(toe)||any(~isfinite(toe),'all'), error('EFLM:Geometry','Nonreal exact geometry'); end
[lo,hi,rpm]=motor_envelope(dq,p);
springLower=zeros(size(s));
if springEnabled && isfield(cfg,'minimumInteriorSpringDisplacement') && ~isfield(cfg,'motionFunction')
 stanceFraction=b.t/b.Ts;
 interior=stanceFraction>=.05 & stanceFraction<=.95;
 springLower(interior)=cfg.minimumInteriorSpringDisplacement;
end
power=tau.*dq; energy=trapz(b.t,sum(abs(power),2)); cot=energy/(p.m*p.g*b.distance);
if isfield(cfg,'objectiveKind') && strcmp(cfg.objectiveKind,'absolute_joint_work')
 objective=energy;
elseif isfield(cfg,'objectiveKind') && strcmp(cfg.objectiveKind,'cot_initial_leg_length')
 objective=cot; % Stage2 adds its dimensionless initial-leg-length penalty.
else
 objective=stage1_target_cost(b.speed,cot,cfg);
end
channels=[(tau-hi)/p.tauMax,(lo-tau)/p.tauMax,...
 [h,k]-p.jointUpper,p.jointLower-[h,k],...
 (s-p.smax)/p.smax,(springLower-s)/p.smax,(abs(rpm)-p.rpmLimit)/p.rpmLimit,-b.z/p.lengthScale];
if ~isfield(cfg,'constraintChannelCount') || ~ismember(cfg.constraintChannelCount,[14 15])
 channels=[channels,(b.Fx-p.frictionCoefficient*b.Fz)/(p.m*p.g),...
  (-b.Fx-p.frictionCoefficient*b.Fz)/(p.m*p.g),-b.Fz/(p.m*p.g)];
end
if isfield(cfg,'layoutVersion') && cfg.layoutVersion==4
 % Direction from the contact point to the adjacent toe-link joint.
 linkAngle=h+k-qa;
 if isfield(cfg,'constraintChannelCount') && cfg.constraintChannelCount==14
  toeAngleFromUp=atan2(-cos(linkAngle),sin(linkAngle));
  channels=[channels,(abs(toeAngleFromUp)-pi/2)/pi];
 else
  toeAngle=atan2(sin(linkAngle),-cos(linkAngle));
  channels=[channels,-toeAngle/pi,(toeAngle-pi)/pi];
 end
 % Ballistic height is concave: its minimum is at a flight endpoint.
 if isfield(cfg,'adaptiveFlightTime') && cfg.adaptiveFlightTime && ...
    isfield(cfg,'adaptiveSwing') && cfg.adaptiveSwing
  durationConstraints=[0;-min(b.flightZ([1 end]))/p.lengthScale];
 else
  durationConstraints=[(cfg.minGaitDuration-b.T)/cfg.minGaitDuration;...
   -min(b.flightZ([1 end]))/p.lengthScale];
 end
else
 durationConstraints=[(cfg.minimumStance-b.Ts)/cfg.minimumStance;...
  (cfg.minimumFlight-b.Tf)/cfg.minimumFlight];
end
shapeConstraints=[b.horizontalGRF.shapeConstraints;b.verticalGRF.shapeConstraints];
initialVelocityConstraint=b.vz0/(p.g*b.T);
c=[channels(:);shapeConstraints;-b.distance;durationConstraints;initialVelocityConstraint];
ceq=[b.horizontalGRF.normalizedImpulse;b.verticalGRF.normalizationResidual];
if isfield(cfg,'layoutVersion') && cfg.layoutVersion==2
 ceq=[b.horizontalGRF.S0;b.horizontalGRF.normalizationResidual;b.verticalGRF.normalizationResidual];
end
r=struct('a',a,'body',b,'s',s,'sd',sd,...
 'angles',[h,k,qa],'angularVelocity',[dq,qad],'tau',tau,'rpm',rpm,...
 'torqueLower',lo,'torqueUpper',hi,'power',power,'energy',energy,'cot',cot,...
 'objective',objective,'constraints',c,'maxViolation',max([0;c;abs(ceq)]),...
 'equalityConstraints',ceq,...
 'constraintChannels',channels,'constraintEnvelope',[max(channels,[],1)';shapeConstraints;-b.distance;durationConstraints;initialVelocityConstraint],...
 'durationConstraints',durationConstraints,'equilibriumResidual',[e1,e2],...
 'stopReaction',stopReaction,...
 'Fr',Fr,'tauR',Tr,'springForce',Fs,'springStiffness',K,'exactToeResidual',toe-Y,...
 'iterations',it,'elapsed',toc(watch),'success',true);

 function [aa,bb,cc,dd,detj]=systemJacobian(aa,bb,k,s,K,radialLoad,moment)
  dkgeom=exact_polar_geometry(k+1i*epsc,s,p);
  dsgeom=exact_polar_geometry(k,s+1i*epsc,p);
  cc=radialLoad.*imag(dkgeom.Rs)/epsc+moment.*imag(dkgeom.Bs)/epsc;
  dd=K+radialLoad.*imag(dsgeom.Rs)/epsc+moment.*imag(dsgeom.Bs)/epsc;
  detj=aa.*dd-bb.*cc;
  if any(~isfinite(detj)|abs(detj)<1e-6), error('EFLM:Singular','Exact Jacobian singular'); end
 end
end
