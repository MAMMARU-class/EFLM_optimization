 function [c,nodes]=gait_leg_limits(q,v,tau,spring,height,p,L)
  [lo,hi,rpm]=motor_envelope(v(:,1:2),p);
  c=[q(:,1:2)-p.jointUpper,p.jointLower-q(:,1:2),(tau-hi)/p.tauMax,(lo-tau)/p.tauMax,abs(rpm)/p.rpmLimit-1,...
   -height/L,(spring-p.smax)/p.smax,(-.001-spring)/p.smax];
  if ~p.springEnabled, c(:,end-1:end)=[spring,-spring]/p.smax; end
  nodes=c; c=max(c,[],1)';
 end

