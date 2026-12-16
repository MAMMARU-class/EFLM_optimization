function render_stage4_torque_outputs(folder,swing,outputFolder)
% Render the optimized torque-driven stance and a ballistic flight preview.
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'));
saved=load(fullfile(folder,'result.mat'),'result'); result=saved.result;
r=result.final;
if ~r.completed, return; end
settings=load(fullfile(folder,'settings.mat'),'T','Ts','Tf','v0');
original=load(fullfile(result.sourceFolder,'result.mat'),'result');
p=result.parameters;
if isfield(r,'gait')
 settings.Ts=r.stanceTime; settings.Tf=r.flightTime; settings.T=r.period;
 settings.v0=[r.vx0;r.vz0];
else
 settings.v0(2)=result.x(end);
end
vx=settings.v0(1)+r.impulse(1)/p.m;
vz=settings.v0(2)+r.impulse(2)/p.m-p.g*settings.Ts;
dt=linspace(0,settings.Tf,101)';
flightZ=r.com(end,2)+vz*dt-p.g*dt.^2/2;
body=struct('Ts',settings.Ts,'Tf',settings.Tf,'T',settings.T,'speed',r.speed,...
 'distance',r.speed*settings.T,'flightVx',vx,'flightVz',vz,'flightZ',flightZ);
result.dense=struct('body',body,'time',r.time,'state',r.state,'com',r.com,'cot',r.cot);
if nargin<2, swing=[]; end
if nargin<3, outputFolder=folder; end
render_stage4_stl_videos(outputFolder,result,original.result,root,swing);
end
