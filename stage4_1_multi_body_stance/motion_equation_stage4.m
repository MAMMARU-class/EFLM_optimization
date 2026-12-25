function [acc,u,rc,res]=motion_equation_stage4(q,v,F,p)
% Lagrange equation from sum(m*|v_com|^2+I*omega^2)/2.
% Cartesian acceleration bias yields the Coriolis/centrifugal terms.
[g,J]=kinematics_stage4(q,p); dt=1e-4/max(1,norm(v));
gp=kinematics_stage4(q+dt*v,p); gm=kinematics_stage4(q-dt*v,p);
bias=(gp-2*g+gm)/dt^2;
masses=repelem(p.linkMass,2); Jc=J([1:12,17:end],:);
W=[0 0 1 0 0 0;0 0 1 1 0 0;0 0 1 1 1 0;0 0 1 1 1 -1;J(16,:);0 0 1 0 0 0;repmat(J(16,:),numel(p.linkMass)-6,1)];
M=Jc'*(masses.*Jc)+W'*(p.linkInertia.*W);
h=Jc'*(masses.*(bias([1:12,17:end])+repmat([0;p.g],numel(p.linkMass),1)))+W'*(p.linkInertia.*[0;0;0;0;bias(16);0;repmat(bias(16),numel(p.linkMass)-6,1)]);
s=g(15)-p.L3;
stopOnset=(p.preload/p.springStopCoefficient)^(1/p.stopExponent);
stopReaction=p.springStopCoefficient*max(stopOnset-s,0)^p.stopExponent;
force=spring_response(max(s,0),p)-stopReaction;
passive=-J(15,:)'*force;
passive(4:5)=passive(4:5)+p.jointStopCoefficient*(...
 max(p.jointLower'-q(4:5),0).^p.stopExponent-...
 max(q(4:5)-p.jointUpper',0).^p.stopExponent);
B=zeros(6,3); B(4,1)=1; B(5,2)=1; B(3,3)=1;
H=[J(13:14,:);0 0 1 0 0 0];
A=[M,-B;H,zeros(3)]; z=[J(13:14,:)'*F+passive-h;-bias(13:14);0];
rc=rcond(A);
if rc<1e-12, answer=pinv(A,1e-12)*z; else, answer=A\z; end
acc=answer(1:6); u=answer(7:9)'; res=norm(A*answer-z,inf);
end
