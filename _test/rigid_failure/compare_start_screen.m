root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage1_point_mass'));
runFolder=fullfile(root,'_logs','stage1_point_mass_rigid_adaptive_swing','20261217_173706_491');
s=load(fullfile(runFolder,'settings.mat')); cfg=s.cfg; p=s.p;
N=20000; stream=RandStream('mt19937ar','Seed',20261217);
lo=cfg.lower; hi=cfg.upper; lb=lo; ub=hi;
lb(5)=max(cfg.swingLower,.8*cfg.swingReference);
ub(5)=(cfg.swingReference+cfg.swingUpper)/2;
op=spline_operators(cfg.controlCount,1); w=op.I(2:end-1);
u=(1-cos(linspace(0,pi,cfg.nodes)'))/2;
screenOp=spline_operators(cfg.controlCount,u);
tables={build_toe_angle_start_table(p,false),build_toe_angle_start_table(p,true)};
counts=zeros(2,6); overlap=zeros(2,2); t=tic;
for j=1:N
 a=lb+rand(stream,1,numel(lo)).*(ub-lb);
 duty=a(4)/(a(4)+a(5)); iz=cfg.index.fz; ix=cfg.index.fx;
 z=a(iz)/sum(a(iz));
 capacity=p.frictionCoefficient*p.m*p.g*z/(duty*(w*z'));
 low=max(lb(ix),-capacity); high=min(ub(ix),capacity);
 if any(low>high) || w*low'>1e-10 || w*high'<-1e-10
  counts(:,1)=counts(:,1)+1; continue;
 end
 trial=low+rand(stream,1,numel(ix)).*(high-low);
 a(iz)=z; a(ix)=balance_grf_within_bounds(trial,low,high,w,0);
 tr=stage1_start_screen_trajectory(a,p,cfg,op,screenOp,u);
 accepted=false(1,2);
 for k=1:2
  [accepted(k),reason]=check_grf_start_geometry(tr,p,tables{k},[.16,.345],cfg.constraintTolerance);
  if accepted(k), counts(k,6)=counts(k,6)+1;
  else, counts(k,reason)=counts(k,reason)+1; end
 end
 overlap(accepted(1)+1,accepted(2)+1)=overlap(accepted(1)+1,accepted(2)+1)+1;
end
fprintf('N=%d time=%.3f s\n',N,toc(t));
disp('rows rigid spring; columns friction leg toe hip knee accepted'); disp(counts);
disp('overlap rows rigid rejected/accepted, columns spring rejected/accepted'); disp(overlap);
