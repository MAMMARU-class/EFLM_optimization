function p=stage4_fixed_swing_parameters(p)
% Fold the rigidly held swing leg into the body mass properties at the hip.
p=apply_hip_motor_mass(p,2);
[k,s]=ndgrid(linspace(p.jointLower(2),p.jointUpper(2),181),linspace(0,p.smax,41));
d=exact_polar_geometry(k,s,p);
hip=pi/2-d.beta;
lengths=d.R;
lengths(hip<p.jointLower(1) | hip>p.jointUpper(1) | ~isfinite(lengths))=Inf;
[~,i]=min(lengths(:));
opts=optimoptions('fmincon','Display','none','ConstraintTolerance',1e-10);
x=fmincon(@lengthAt,[k(i);s(i)],[],[],[],[],[p.jointLower(2);0],[p.jointUpper(2);p.smax],@hipLimits,opts);
d=exact_polar_geometry(x(1),x(2),p);
angles=[pi/2-d.beta,x(1),d.qa];
g=kinematics_stage4([0;0;0;angles'],p);
assert(abs(g(13))<1e-9 && g(14)<0 && all(isfinite(g)), 'Invalid fixed swing pose.');
links=[1:5,7:numel(p.linkMass)];
masses=p.linkMass(links);
positions=reshape(g([1:10,17:end]),2,[]);
center=positions*masses/sum(masses);
p.linkMass(1)=sum(masses);
p.linkInertia(1)=sum(p.linkInertia(links)+masses.*sum((positions-center).^2,1)');
p.linkCOM(1,:)=center';
p.m=sum(p.linkMass);
p.fixedSwing=struct('angles',angles,'length',-g(14));
 function value=lengthAt(v)
  geom=exact_polar_geometry(v(1),v(2),p);
  value=geom.R;
 end
 function [c,e]=hipLimits(v)
  geom=exact_polar_geometry(v(1),v(2),p);
  h=pi/2-geom.beta;
  c=[p.jointLower(1)-h;h-p.jointUpper(1)]; e=[];
 end
end
