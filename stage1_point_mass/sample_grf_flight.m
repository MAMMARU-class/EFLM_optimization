function b=sample_grf_flight(b,p)
% Reconstruct the ballistic trajectory for saved results and visualization.
f=linspace(0,b.Tf,max(3,ceil(numel(b.t)*b.Tf/b.Ts)))';
b.flightTime=f;
b.flightX=b.x(end)+b.vx(end)*f;
b.flightZ=b.z(end)+b.vz(end)*f-p.g*f.^2/2;
b.flightVx=repmat(b.vx(end),size(f));
b.flightVz=b.vz(end)-p.g*f;
end
