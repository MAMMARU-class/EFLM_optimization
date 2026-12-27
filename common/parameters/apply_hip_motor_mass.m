function p=apply_hip_motor_mass(p,n)
% Fixed CAD parts in the sagittal plane. CAD X is the pitch axis.
b=p.bodyCAD; h=p.motorCAD;
side=[-1;1]; side=side(1:n);
m=[b.mass_g;repmat(h.mass_g,n,1)]*1e-3;
c=[b.center_of_mass_mm.z,b.center_of_mass_mm.y;...
 side*h.center_of_mass_mm.z,ones(n,1)*h.center_of_mass_mm.y]*1e-3;
I=[b.inertia_at_com_g_mm2.xx;ones(n,1)*h.inertia_at_com_g_mm2.xx]*1e-9;
center=m'*c/sum(m);
p.hipMotorCount=n;
p.m=sum(m)+p.boomMass+n*p.movingLegMass;
if isfield(p,'linkMass')
 % The second moving leg is added by the fixed-swing or coupled equations.
 p.linkMass(1)=sum(m); p.linkCOM(1,:)=center;
 p.linkInertia(1)=sum(I+m.*sum((c-center).^2,2));
 p.m=sum(p.linkMass);
end
end
