function table=build_toe_angle_start_table(p)
% Envelope of the unwrapped toe-link direction relative to the leg direction.
% Keep a margin for the sampled spring range and linear interpolation.
k=linspace(p.jointLower(2),p.jointUpper(2),2049)';
spring=linspace(0,p.smax,301);
[K,S]=ndgrid(k,spring);
geometry=exact_polar_geometry(K,S,p);
table=[];
if any(~isfinite(geometry.R),'all') || any(diff(geometry.R,1,1)>=0,'all')
 return; % The inverse requires a valid monotone branch.
end
r=linspace(min(geometry.R,[],'all'),max(geometry.R,[],'all'),4097)';
lower=Inf(size(r)); upper=-Inf(size(r));
for i=1:numel(spring)
 radius=flipud(geometry.R(:,i));
 relative=flipud(pi+geometry.beta(:,i)-K(:,i)+geometry.qa(:,i));
 % Clamp to the nearest knee limit outside this spring slice. Including
 % those extra angles widens the envelope near truncated spring ranges.
 query=max(radius(1),min(radius(end),r));
 angle=interp1(radius,relative,query,'linear');
 lower=min(lower,angle); upper=max(upper,angle);
end
margin=deg2rad(2);
table=struct('minRadius',r(1),'maxRadius',r(end),'step',r(2)-r(1),...
 'lower',lower-margin,'upper',upper+margin);
end
