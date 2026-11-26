function state=initial_start_equilibrium(p,tab,cfg)
% Static closure at x=0, z=r0, with Fx=0 and Fz=mg.
radius=cfg.initialLegLength; mg=p.m*p.g;
guess=[ppval(tab.inverse,radius);0];
options=optimoptions('fsolve','Display','off','FunctionTolerance',1e-14,...
 'StepTolerance',1e-14,'OptimalityTolerance',1e-14);
[solution,residual]=fsolve(@equations,guess,options);
if norm(residual,Inf)>1e-9
 error('EFLM:InitialEquilibrium','Initial equilibrium residual %.9g at k=%.9g, ds=%.9g.',...
  norm(residual,Inf),solution(1),solution(2));
end
k=solution(1); s=solution(2); reaction=0;
if s<0
 s=0; k=guess(1);
 for j=1:5
  d=exact_polar_geometry(k,s,p); k=k-(d.R-radius)/d.Rk;
 end
 d=exact_polar_geometry(k,s,p); reaction=spring_response(s,p)+mg*d.Rs;
 if reaction< -1e-8, error('EFLM:InitialEquilibrium','Invalid initial stop reaction.'); end
end
d=exact_polar_geometry(k,s,p); h=pi/2-d.beta;
[~,qa]=eflm_geometry(h,k,s,p); tau=[0,mg*d.Rk];
state=struct('springDisplacement',s,'jointAngles',[h k qa],...
 'jointTorque',tau,'angularVelocity',[0 0 0],'force',[0 mg],'stopReaction',reaction);
if ~isreal([h k s tau]) || s<0 || s>p.smax || ...
 any([h k]<p.jointLower | [h k]>p.jointUpper) || any(abs(tau)>p.tauMax)
 error('EFLM:InitialEquilibrium','Fixed initial posture violates mechanical limits.');
end
 function e=equations(q)
  geom=exact_polar_geometry(q(1),q(2),p);
  e=[geom.R-radius;(spring_response(q(2),p)+mg*geom.Rs)/p.ks];
 end
end
