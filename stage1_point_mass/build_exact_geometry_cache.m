function tab = build_exact_geometry_cache(p,useLoadSeed)
% This table seeds Newton only; accepted states use direct exact geometry.
if nargin<2, useLoadSeed=false; end
k=linspace(deg2rad(12),deg2rad(148),4097)';
d=exact_polar_geometry(k,zeros(size(k)),p);
assert(all(isfinite(d.R)) && all(diff(d.R)<0),'Invalid EFLM reference branch');
tab.inverse=pchip(flipud(d.R),flipud(k));
tab.kRange=k([1 end]); tab.lRange=[min(d.R),max(d.R)];
tab.samples=[k,d.R]; tab.role='Newton initial guess only';
if useLoadSeed
 s=zeros(size(k)); step=1e-20;
 kneeDerivative=exact_polar_geometry(k+1i*step,s,p);
 springDerivative=exact_polar_geometry(k,s+1i*step,p);
 kneePerSpring=-d.Rs./d.Rk;
 radialSlope=imag(springDerivative.Rs+kneePerSpring.*kneeDerivative.Rs)/step;
 momentSlope=imag(springDerivative.Bs+kneePerSpring.*kneeDerivative.Bs)/step;
 coefficients=[d.Rs,d.Bs,radialSlope,momentSlope,kneePerSpring];
 tab.loadSeed=cell(1,size(coefficients,2));
 for column=1:size(coefficients,2)
  tab.loadSeed{column}=interp1(flipud(d.R),flipud(coefficients(:,column)),'linear','pp');
 end
end
end
