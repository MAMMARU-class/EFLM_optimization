function [dy,loads,toePosition,terms]=torque_dynamics_stage4(y,torque,p,termsOnly)
% Forward dynamics with fixed toe and body pitch, using planar link Jacobians.
q=y(1:6); v=y(7:12); hip=q(1:2);
W=[0 0 1 0 0 0;0 0 1 1 0 0;0 0 1 1 1 0;0 0 1 1 1 -1;zeros(1,6);0 0 1 0 0 0];
angle=W*q; rate=W*v;
K=[0 1;-1 0]; translation=[eye(2),zeros(2,4)];
axis=@(a) [cos(a);-sin(a)];
thigh=axis(angle(2)); shank=axis(angle(3)); foot=axis(angle(4));
A=(p.L1-p.LD)*thigh; B=p.L1*thigh; BC=p.L2*shank;
CD=-p.LB*foot; CY=(p.L4-p.LB)*foot;
JA=translation+(K*A)*W(2,:);
JB=translation+(K*B)*W(2,:);
JC=JB+(K*BC)*W(3,:);
JD=JC+(K*CD)*W(4,:);
Jtoe=JC+(K*CY)*W(4,:);
d=B+BC+CD-A; lengthSpring=norm(d); unit=d/lengthSpring;
Jlength=unit'*(JD-JA);
W(5,:)=(K*d)'*(JD-JA)/lengthSpring^2;
rate(5)=W(5,:)*v;
biasA=-A*rate(2)^2;
biasB=-B*rate(2)^2;
biasC=biasB-BC*rate(3)^2;
biasD=biasC-CD*rate(4)^2;
biasToe=biasC-CY*rate(4)^2;
biasSpringAngle=(K*d)'*(biasD-biasA)/lengthSpring^2 ...
 -2*(Jlength*v)*rate(5)/lengthSpring;
along=[axis(angle(1)),thigh,shank,foot,unit,axis(angle(6))];
inPlaneCOM=along.*p.linkCOM(1:6,1)'-K*along.*p.linkCOM(1:6,2)';
origins=cat(3,translation,translation,JB,JC,JA,translation);
originBias=[zeros(2,2),biasB,biasC,biasA,zeros(2,1)];
Jc=zeros(12,6); bias=zeros(12,1);
for link=1:6
 rows=2*link-1:2*link;
 offset=inPlaneCOM(:,link);
 Jc(rows,:)=origins(:,:,link)+(K*offset)*W(link,:);
 bias(rows)=originBias(:,link)-offset*rate(link)^2;
end
bias(9:10)=bias(9:10)+K*inPlaneCOM(:,5)*biasSpringAngle;
if numel(p.linkMass)==7
 W(7,:)=W(5,:);
 rate(7)=rate(5);
 offset=-unit*p.linkCOM(7,1)+K*unit*p.linkCOM(7,2);
 Jc(13:14,:)=JD+(K*offset)*W(7,:);
 bias(13:14)=biasD-offset*rate(7)^2+K*offset*biasSpringAngle;
end
mass=repelem(p.linkMass,2);
M=Jc'*(mass.*Jc)+W'*(p.linkInertia.*W);
h=Jc'*(mass.*(bias+repmat([0;p.g],numel(p.linkMass),1)))...
 +W'*(p.linkInertia.*[0;0;0;0;biasSpringAngle;0;repmat(biasSpringAngle,numel(p.linkMass)-6,1)]);
s=lengthSpring-p.L3;
stopOnset=(p.preload/p.springStopCoefficient)^(1/p.stopExponent);
force=spring_response(max(s,0),p)-p.springStopCoefficient*max(stopOnset-s,0)^p.stopExponent;
rigid=isfield(p,'springEnabled') && ~p.springEnabled;
if rigid, force=0; end
input=-Jlength'*force;
input(4:5)=input(4:5)+torque(:)+p.jointStopCoefficient*(...
 max(p.jointLower'-q(4:5),0).^p.stopExponent-max(q(4:5)-p.jointUpper',0).^p.stopExponent);
H=[Jtoe;0 0 1 0 0 0];
if isfield(p,'legCount'), input=p.legCount*input; end
if nargout>3
 terms=struct('mass',M,'bias',h,'passive',input,'toeJacobian',Jtoe,'toeBias',biasToe,...
  'springJacobian',Jlength,'springBias',unit'*(biasD-biasA)+...
  (norm((JD-JA)*v)^2-(Jlength*v)^2)/lengthSpring);
end
if nargin>=4 && termsOnly
 dy=[]; loads=[]; toePosition=(hip+B+BC+CY)'; return
end
constraintBias=[biasToe;0];
if rigid
 H=[H;Jlength];
 springBias=unit'*(biasD-biasA)+(norm((JD-JA)*v)^2-(Jlength*v)^2)/lengthSpring;
 constraintBias=[constraintBias;springBias+200*(Jlength*v)+10000*s];
end
value=[M,-H';H,zeros(size(H,1))]\[input-h;-constraintBias];
dy=[v;value(1:6)]; loads=value(7:9)'; toePosition=(hip+B+BC+CY)';
end
