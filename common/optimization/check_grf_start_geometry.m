function [inside,failedCheck]=check_grf_start_geometry(trajectory,p,toeTable,legLengthRange,tolerance,torqueScreen)
% Screen stance reach and absolute torque before solving equilibrium.
if nargin<6, torqueScreen=true; end
failedCheck=2;
legLength=hypot(trajectory.x,trajectory.z);
inside=all(legLength>=legLengthRange(1) & legLength<=legLengthRange(2));
if ~inside, return; end
moment=trajectory.z.*trajectory.Fx-trajectory.x.*trajectory.Fz;
torqueLimit=p.tauMax*(1+tolerance);
inside=~torqueScreen || all(abs(moment)<=torqueLimit);
if ~inside, failedCheck=4; return; end
if isempty(toeTable), return; end
radialLoad=(trajectory.x.*trajectory.Fx+trajectory.z.*trajectory.Fz)./legLength;
for node=1:numel(legLength)
 radius=legLength(node);
 if radius<toeTable.minRadius || radius>toeTable.maxRadius, continue; end
 offset=(radius-toeTable.minRadius)/toeTable.step;
 cellIndex=min(numel(toeTable.lower)-1,floor(offset)+1);
 fraction=min(1,offset-(cellIndex-1));
 legAngle=atan2(trajectory.z(node),-trajectory.x(node));
 lower=(1-fraction)*toeTable.lower(cellIndex)+fraction*toeTable.lower(cellIndex+1)-legAngle;
 upper=(1-fraction)*toeTable.upper(cellIndex)+fraction*toeTable.upper(cellIndex+1)-legAngle;
 % An interval entirely inside one periodically repeated downward half-plane.
 turn=floor((lower-pi)/(2*pi));
 if lower>pi+2*pi*turn && upper<2*pi*(turn+1)
  inside=false;
  failedCheck=3;
  return;
 end
 if ~torqueScreen, continue; end
 loads=[radialLoad(node),moment(node)];
 torqueAtLower=toeTable.kneeLower(cellIndex,:).*loads;
 torqueAtUpper=toeTable.kneeUpper(cellIndex,:).*loads;
 minTorque=sum(min(torqueAtLower,torqueAtUpper));
 maxTorque=sum(max(torqueAtLower,torqueAtUpper));
 if maxTorque < -torqueLimit || minTorque > torqueLimit
  inside=false;
  failedCheck=5;
  return;
 end
end
end
