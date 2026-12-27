function c=stage1_swing_cycle(result)
% Same-leg cycle: stance, flight, opposite stance, flight.
c=[];
if isfield(result,'swing') && isstruct(result.swing) && isfield(result.swing,'multibody')
 sw=result.swing.multibody;
elseif isfield(result,'swingSeed')
 sw=result.swingSeed;
else
 return
end
if isempty(sw) || ~sw.valid, return; end
r=result.final; b=r.body;
assert(abs(sw.t(end)-(b.Ts+2*b.Tf))<1e-7,'Swing duration mismatch.');
c.sw=sw;
c.T=2*b.T;
c.t=[b.t;NaN;b.Ts+sw.t];
c.tau=[r.tau;NaN NaN;sw.tau];
c.q=[r.angles(:,1:2);NaN NaN;sw.q];
c.s=[r.s;NaN;sw.springDisplacement];
c.power=[r.power;NaN NaN;sw.tau.*sw.qd];
f=linspace(0,b.Tf,121)';
stepT=[b.t;b.Ts+f(2:end)];
stepX=[b.x;b.x(end)+b.vx(end)*f(2:end)];
stepZ=[b.z;b.z(end)+b.vz(end)*f(2:end)-result.parameters.g*f(2:end).^2/2];
c.time=[stepT;b.T+stepT(2:end)];
c.x=[stepX;b.distance+stepX(2:end)];
c.z=[stepZ;stepZ(2:end)];
end
