function result=stage1_candidate_swing(stance,p,cfg)
% Evaluate one swing across flight, opposite stance, and the next flight.
b=stance.body;
stepDistance=b.distance;
seed=stance;
seed.body.Tf=b.Ts+2*b.Tf;
seed.s=zeros(size(stance.s));
settings=struct('controlCount',11,'nodes',121,...
 'narrowNodes',121,'finalNodes',121,...
 'maxIterations',100,'maxEvaluations',10000,'constraintTolerance',1e-5,...
 'seed',cfg.seed,'broadStarts',cfg.simplifiedSwingStarts,'localStarts',0,...
 'useParallel',cfg.useParallel,'parallelWorkers',cfg.parallelWorkers,'localRadius',.15,...
 'minimumHeight',0,'footMass',1,'weights',[0,0,1],'geometryOnly',true,...
 'geometryMultiStart',true,'matchAcceleration',false,'hipTrajectory',@hipTrajectory,...
 'quiet',true,'feasibilityFirst',true,'recoveryRounds',1);
result=struct('valid',false,'simplified',[],'multibody',[],'failure','');
try
 result.simplified=optimize_swing_guess(seed,seed,p,settings);
 if ~result.simplified.valid, return; end
 leg=robot_parameters('multi_body_merged_spring');
 leg.linkMass([1,6])=0;
 leg.linkInertia([1,6])=0;
 settings.multibodyLeg=leg;
 settings.feasibilityFirst=true;
 settings.recoveryRounds=3;
 % Match the Stage 4 inverse dynamics with prescribed spring displacement.
 settings.broadStarts=1;
 settings.useParallel=false;
 settings.initialControls=result.simplified.controls;
 result.multibody=optimize_swing_guess(seed,seed,p,settings);
 result.valid=result.multibody.valid;
catch failure
 if strcmp(failure.identifier,'MATLAB:OperationTerminated')
  rethrow(failure);
 end
 result.failure=failure.message;
end

 function [position,velocity,acceleration]=hipTrajectory(t)
  before=t<=b.Tf;
  after=t>=b.Tf+b.Ts;
  support=~before & ~after;
  elapsed=t;
  elapsed(after)=t(after)-b.Tf-b.Ts;
  offset=zeros(size(t));
  offset(after)=stepDistance;
  position=[b.x(end)+b.vx(end)*elapsed+offset,...
   b.z(end)+b.vz(end)*elapsed-p.g*elapsed.^2/2];
  velocity=[b.vx(end)+zeros(size(t)),b.vz(end)-p.g*elapsed];
  acceleration=repmat([0,-p.g],numel(t),1);
  if any(support)
   data=interp1(b.t,[b.x,b.z,b.vx,b.vz,b.Fx,b.Fz],t(support)-b.Tf,'pchip');
   position(support,:)=data(:,1:2)+[stepDistance,0];
   velocity(support,:)=data(:,3:4);
   acceleration(support,:)=data(:,5:6)/p.m-[0,p.g];
  end
 end
end
