function export_stage4_outputs(folder,sourceFolder,result)
% Export collocation results or regenerate outputs for an existing run.
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'));
if nargin<3
 saved=load(fullfile(folder,'result.mat'),'result'); result=saved.result;
end
if nargin<2 || isempty(sourceFolder)
 if isfield(result,'sourceFolder'), sourceFolder=result.sourceFolder; else
  saved=load(fullfile(folder,'initial.mat'),'sourceFolder'); sourceFolder=saved.sourceFolder;
 end
end
saved=load(fullfile(sourceFolder,'result.mat'),'result'); stage1=saved.result;
p=result.parameters; cfg=result.settings; r=result.dense;
if ~isfield(cfg,'objectiveKind'), cfg.objectiveKind='speed_cot_targets'; end
b=r.body; t=r.time;
q=r.state(:,1:6); dq=r.state(:,7:12);
if isfield(r,'force')
 F=r.force; toe=r.toe;
else
 op=spline_operators(cfg.controlCount,t/b.Ts);
 F=[op.B*b.grf.cx,b.grf.Az*op.B*b.grf.cz];
 toe=zeros(numel(t),2);
 for i=1:numel(t), g=kinematics_stage4(q(i,:)',p); toe(i,:)=g(13:14)'; end
end
[lo,hi,rpm]=motor_envelope(dq(:,4:5),p);
power=r.torque(:,1:2).*dq(:,4:5);
data=[t,q,dq,r.com,F,r.s,r.sd,r.torque,power,rpm,lo,hi,toe];
names={'t','hipX','hipZ','bodyAngle','qh','qk','qa','hipVx','hipVz','bodyRate',...
 'dqh','dqk','dqa','comX','comZ','Fx','Fz','ds','ds_dt','tauH','tauK',...
 'passiveAnkleResidual','bodyMoment','powerH','powerK','rpmH','rpmK',...
 'tauLowerH','tauLowerK','tauUpperH','tauUpperK','toeErrorX','toeErrorZ'};
writetable(array2table(data,'VariableNames',names),fullfile(folder,'trajectory.csv'));
tf=linspace(0,b.Tf,201)';
flight=[b.Ts+tf,r.com(end,1)+b.flightVx(1)*tf,...
 r.com(end,2)+b.flightVz(1)*tf-p.g*tf.^2/2,...
 repmat(b.flightVx(1),size(tf)),b.flightVz(1)-p.g*tf];
writetable(array2table(flight,'VariableNames',{'t','comX','comZ','comVx','comVz'}),fullfile(folder,'flight.csv'));
controls=[(0:numel(b.grf.cx)-1)',b.grf.cx,b.grf.cz,b.grf.Az*b.grf.cz];
writetable(array2table(controls,'VariableNames',{'index','Fx_N','FzShape','Fz_N'}),fullfile(folder,'grf_controls.csv'));
n=numel(t); c=reshape(r.c(1:12*n),n,12);
res=[t,c,r.torque(:,3),abs(F(:,1))-p.frictionCoefficient*F(:,2),-F(:,2),r.s-p.smax,-r.s];
labels={'t','hipAngleLower','kneeAngleLower','hipAngleUpper','kneeAngleUpper',...
 'hipTorqueUpper','kneeTorqueUpper','hipTorqueLower','kneeTorqueLower','hipSpeed',...
 'kneeSpeed','geometryClosure','conditioning','passiveAnkleNm','frictionN',...
 'negativeNormalForceN','springUpperM','springLowerM'};
writetable(array2table(res,'VariableNames',labels),fullfile(folder,'constraint_residuals.csv'));
base=stage1.final.body;
speed=[base.speed;b.speed]; CoT=[stage1.final.cot;r.cot];
mass=[stage1.parameters.m;p.m]; stanceTime=[base.Ts;b.Ts]; flightTime=[base.Tf;b.Tf];
period=[base.T;b.T]; distance=[base.distance;b.distance];
work=CoT.*mass.*[stage1.parameters.g;p.g].*distance;
summary=table(["Stage 1";"Stage 4"],speed,CoT,work,mass,stanceTime,flightTime,period,distance,...
 'VariableNames',{'model','speed','CoT','work','mass','stanceTime','flightTime','period','distance'});
writetable(summary,fullfile(folder,'summary.csv'));
cp=fullfile(folder,'checkpoints'); if ~isfolder(cp), mkdir(cp); end
x=result.x; checkpoint=struct('phase','final','valid',result.valid,'sourceFolder',sourceFolder);
save(fullfile(cp,'final.mat'),'x','checkpoint');
if ~isfile(fullfile(folder,'settings.mat'))
 save(fullfile(folder,'settings.mat'),'cfg','p','sourceFolder');
end
writeReport();
if any(~isfinite(r.state),'all'), return; end
stage4Plots(folder,summary,t,q,F,r);
render_stage4_stl_videos(folder,result,stage1,root);
 function writeReport()
  fid=fopen(fullfile(folder,'report.txt'),'w');
  guard=onCleanup(@()fclose(fid));
  fprintf(fid,'Stage 4 multibody stance | direct collocation\nStage 1 source: %s\nValid: %d\n',sourceFolder,result.valid);
  if isfield(result,'variableMode')
   fprintf(fid,'Variable mode: %s; active variables: %d; fixed variables: %d\n',...
    result.variableMode,numel(result.activeVariableIndices),numel(result.fixedVariableIndices));
  end
  if isfield(result,'springDegree')
   fprintf(fid,'Spring spline degree: %d; controls: %d\nMass model: %s\n',...
    result.springDegree,result.springControlCount,result.massModel);
  end
  if isfield(result,'initialVerticalSpeed')
   fprintf(fid,'Locked initial vertical COM velocity [m/s]: %.12g\nInitial velocity residual [m/s]: %.9g\n',...
    result.initialVerticalSpeed,b.vz0-result.initialVerticalSpeed);
  end
  if isfield(result,'initialStateMismatch')
   fprintf(fid,'Handoff initial pose residual: %s\nHandoff initial velocity residual: %s\n',...
    mat2str(result.initialStateMismatch(1:6),9),mat2str(result.initialStateMismatch(7:12),9));
  end
  fprintf(fid,'Objective: %.12g\nObjective kind: %s\nDense nodes: %d\n',r.objective,cfg.objectiveKind,n);
  if isfield(result,'performanceSeconds')
   fprintf(fid,'Recovery including initial evaluation [s]: %.6g\nPerformance solver [s]: %.6g\n',...
    result.recoverySeconds,result.performanceSeconds);
  end
  fprintf(fid,'Performance attempted: %d\nPerformance accepted: %d\n',~isempty(result.performance),result.performanceAccepted);
  for phase={'recovery','performance'}
   info=result.(phase{1});
   if isempty(info), continue; end
   fprintf(fid,'%s iterations: %d; function evaluations: %d\n',phase{1},info.iterations,info.funcCount);
  end
  fprintf(fid,'\n                         Stage 1             Stage 4             Delta\n');
  fields={'speed','CoT','work','mass','stanceTime','flightTime','period','distance'};
  for j=1:numel(fields)
   values=summary.(fields{j}); fprintf(fid,'%-20s %18.10g %18.10g %18.10g\n',fields{j},values(1),values(2),diff(values));
  end
  fprintf(fid,'\nStage 4 parameters\n');
  for j=1:numel(result.bestVariables), fprintf(fid,'%-24s %.12g\n',cfg.variableNames{j},result.bestVariables(j)); end
  fprintf(fid,'\nGRF (index, Fx N, Fz shape, Fz N)\n'); fprintf(fid,'%d, %.12g, %.12g, %.12g\n',controls');
  fprintf(fid,'\nMaximum inequality violation: %.9g\n',max([0;r.c]));
  fprintf(fid,'Passive ankle residual [Nm]: %.9g (tolerance %.9g)\n',max(abs(r.torque(:,3))),result.passiveToleranceNm);
  fprintf(fid,'GRF horizontal impulse residual: %.9g\n',b.horizontalGRF.normalizedImpulse);
  fprintf(fid,'GRF vertical shape normalization residual: %.9g\n',b.verticalGRF.normalizationResidual);
  fprintf(fid,'COM periodic residual: %s\n',mat2str(b.periodic,9));
  fprintf(fid,'Spring endpoint displacement [m]: %s\n',mat2str(r.s([1 end])',9));
  fprintf(fid,'Spring endpoint rate [m/s]: %s\n',mat2str(r.sd([1 end])',9));
  fprintf(fid,'Max toe closure residual [m]: %.9g\n',max(vecnorm(toe,2,2)));
  fprintf(fid,'Peak Fx/Fz [N]: %s\n',mat2str(max(abs(F)),9));
  fprintf(fid,'Peak hip/knee torque [Nm]: %s\n',mat2str(max(abs(r.torque(:,1:2))),9));
  fprintf(fid,'Peak body constraint moment [Nm]: %.9g\n',max(abs(r.torque(:,4))));
  replayFile=fullfile(folder,'forward_replay.mat');
  if isfile(replayFile)
   replay=load(replayFile); values=struct2cell(replay); replay=values{1};
   fprintf(fid,'\nForward replay\nHip error [m]: %.9g\nJoint error [rad]: %.9g\nGRF error [N]: %.9g\nToe error [m]: %.9g\n',...
    replay.maxHipError,replay.maxJointError,replay.maxForceError,replay.maxToeError);
   fprintf(fid,'Maximum friction excess [N]: %.9g\n',...
    max(abs(replay.reaction(:,1))-p.frictionCoefficient*replay.reaction(:,2)));
  end
 end
 function stage4Plots(out,stats,time,angles,grf,motion)
  plotFolder=fullfile(out,'plots'); if ~isfolder(plotFolder), mkdir(plotFolder); end
  originals=dir(fullfile(sourceFolder,'plots','*')); originals=originals(~[originals.isdir]);
  for file=originals'
   copyfile(fullfile(file.folder,file.name),fullfile(plotFolder,['stage1_',file.name]));
  end
  fig=figure('Visible','off','Color','w','Position',[100 100 1100 740]); finish=onCleanup(@()close(fig));
  layout=tiledlayout(fig,2,4,'Padding','compact');
  if result.valid, title(layout,'Stage 4 | Verified candidate');
  else, title(layout,'Stage 4 | Infeasible candidate'); end
  x=100*time/motion.body.Ts;
  x1=100*base.t/base.Ts;
  ax=nexttile; comparison(ax,x,grf,x1,[base.Fx,base.Fz],'GRF [N]',{'Fx','Fz'});
  ax=nexttile; comparison(ax,x,rad2deg(angles(:,4:5)),x1,rad2deg(stage1.final.angles(:,1:2)),'Joint angle [deg]',{'hip','knee'});
  ax=nexttile; comparison(ax,x,motion.torque(:,1:2),x1,stage1.final.tau,'Torque [Nm]',{'hip','knee'});
  ax=nexttile; comparison(ax,x,1000*motion.s,x1,1000*stage1.final.s,'Spring displacement [mm]',{'spring'});
  ax=nexttile; plot(ax,x,motion.torque(:,4)); grid(ax,'on');
  xlabel(ax,'Stance [%]'); ylabel(ax,'Body constraint moment [Nm]');
  ax=nexttile; plot(ax,x,motion.torque(:,3)); hold(ax,'on');
  yline(ax,result.passiveToleranceNm,'--r'); yline(ax,-result.passiveToleranceNm,'--r');
  grid(ax,'on'); xlabel(ax,'Stance [%]'); ylabel(ax,'Passive ankle residual [Nm]');
  ax=nexttile; plot(ax,x,abs(grf(:,1))-p.frictionCoefficient*grf(:,2)); yline(ax,0,'--r');
  grid(ax,'on'); xlabel(ax,'Stance [%]'); ylabel(ax,'Friction excess [N]');
  ax=nexttile; axis(ax,'off'); text(ax,0,.8,sprintf('Stage 1   %.3f m/s   CoT %.3f\nStage 4   %.3f m/s   CoT %.3f',stats.speed(1),stats.CoT(1),stats.speed(2),stats.CoT(2)),'FontSize',13);
  exportgraphics(fig,fullfile(plotFolder,'stage4_comparison.png'));
  savefig(fig,fullfile(plotFolder,'stage4_comparison.fig'));
 end
end
function comparison(ax,x,y,x1,y1,label,names)
colors=lines(size(y,2)); hold(ax,'on');
for j=1:size(y,2)
 plot(ax,x1,y1(:,j),'--','Color',colors(j,:),'DisplayName',"Stage 1 "+names{j});
 plot(ax,x,y(:,j),'-','Color',colors(j,:),'DisplayName',"Stage 4 "+names{j});
end
grid(ax,'on'); xlabel(ax,'Stance [%]'); ylabel(ax,label); legend(ax,'Location','best');
end
