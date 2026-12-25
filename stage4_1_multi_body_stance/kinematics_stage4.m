function [g,J]=kinematics_stage4(q,p)
% Coordinates: hip x,z, fixed body pitch, hip, knee, ankle (URLs sign).
g=positions(q,p);
if nargout>1
 J=zeros(numel(g),6);
 for j=1:6
  z=q; z(j)=z(j)+1i*1e-20; J(:,j)=imag(positions(z,p))/1e-20;
 end
end
end
function g=positions(q,p)
R=@(a)[cos(a),sin(a);-sin(a),cos(a)];
o=q(1:2); phi=q(3); h=phi+q(4); k=h+q(5); toe=k-q(6);
A=o+R(h)*[p.L1-p.LD;0]; B=o+R(h)*[p.L1;0]; C=B+R(k)*[p.L2;0]; D=C-R(toe)*[p.LB;0]; Y=C+R(toe)*[p.L4-p.LB;0];
d=D-A; len=sqrt(d.'*d); unit=d/len; Rs=[unit(1),-unit(2);unit(2),unit(1)];
P=[o+R(phi)*p.linkCOM(1,:)',o+R(h)*p.linkCOM(2,:)',B+R(k)*p.linkCOM(3,:)',C+R(toe)*p.linkCOM(4,:)',A+Rs*p.linkCOM(5,:)',o];
g=[P(:);Y;len;atan(-d(2)/d(1))];
if numel(p.linkMass)==7, g=[g;D-Rs*p.linkCOM(7,:)']; end
end
