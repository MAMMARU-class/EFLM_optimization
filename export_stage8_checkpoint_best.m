function [result,folder]=export_stage8_checkpoint_best(logFolder)
% Export one completed or running Stage 8 run to a new sibling folder.
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'));
if ~isfolder(logFolder), logFolder=fullfile(root,'_logs','stage1_to_stage8',logFolder); end
[ok,info]=fileattrib(logFolder);
assert(ok,'Stage 8 folder missing.');
runDir=info.Name;
[parent,base]=fileparts(runDir);
if strcmp(base,'best'), runDir=parent; end
[parent,base]=fileparts(runDir);
if strcmp(base,'stage8'), runDir=parent; end
[parent,base]=fileparts(runDir);
src=fullfile(runDir,'stage8','result.mat');
if ~isfile(src), src=fullfile(runDir,'stage8','best','result.mat'); end
assert(isfile(src),'No saved Stage 8 candidate in %s. An older running solver must finish before export.',runDir);
saved=load(src,'result'); result=saved.result;
assert(result.stage==8,'Expected Stage 8 result.');
tr=result.trajectory;
if ~isfield(result,'nodeConstraints')
 p=robot_parameters('multi_body');
 p.springEnabled=result.settings.springEnabled;
 L=p.lengthScale;
 [~,a]=gait_leg_limits(tr.state(:,4:6),tr.state(:,10:12),tr.torque(:,1:2),tr.spring(:,1),tr.foot(:,2),p,L);
 [~,b]=gait_leg_limits(tr.otherState(:,4:6),tr.otherState(:,10:12),tr.torque(:,3:4),tr.spring(:,2),tr.foot(:,4),p,L);
 f=tr.reaction;
 result.nodeConstraints=[a,b,-f(:,2)/(result.modelMass*p.g),...
  (abs(f(:,1))-p.frictionCoefficient*f(:,2))/(result.modelMass*p.g),...
  vecnorm(tr.foot(:,1:2),2,2)/L,abs(tr.foot(:,2))/L];
 result.nodeConstraints(tr.phase~=1,end-1:end)=0;
end
folder=fullfile(parent,[base '_export_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
mkdir(folder);
comparisonFile=fullfile(runDir,'stage8','recovery_comparison.mat');
if isfile(comparisonFile)
 comparison=load(comparisonFile,'recoveryComparison');
 result.recoveryComparison=comparison.recoveryComparison;
end
if isfield(result,'recoveryComparison') && ~isempty(result.recoveryComparison)
 writetable(result.recoveryComparison,fullfile(folder,'recovery_comparison.csv'));
 disp(result.recoveryComparison);
end
save(fullfile(folder,'result.mat'),'result');
data=[tr.time,tr.phase,tr.state,tr.otherState(:,[4:6 10:12]),tr.torque,tr.spring,tr.foot,tr.moment,tr.reaction];
namesCSV={'time','phase','hipX','hipZ','pitch','hipAngle','kneeAngle','ankleAngle','hipVx','hipVz','pitchRate','hipRate','kneeRate','ankleRate',...
 'otherHipAngle','otherKneeAngle','otherAnkleAngle','otherHipRate','otherKneeRate','otherAnkleRate',...
 'hipTorque','kneeTorque','otherHipTorque','otherKneeTorque','springDisplacement','otherSpringDisplacement','footX','footZ','otherFootX','otherFootZ','bodyMoment','reactionX','reactionZ'};
writetable(array2table(data,'VariableNames',namesCSV),fullfile(folder,'trajectory.csv'));
tol=1e-5;
leg=["hip upper","knee upper","hip lower","knee lower","hip torque upper","knee torque upper",...
 "hip torque lower","knee torque lower","hip rpm","knee rpm","toe height","spring upper","spring lower"];
labels=["A "+leg,"B "+leg,"vertical force","friction","support toe position","support toe height"];
eq=["x","z","A hip","A knee","A ankle","B hip","B knee","B ankle"];
names=[labels,"step distance","periodic "+eq,"periodic rate "+eq,"initial toe vx","initial toe vz","final toe z","final toe vx","final toe vz"];
tr=result.trajectory;
[v,idx]=max(max(0,result.nodeConstraints),[],1);
peak=[v';max(0,result.inequalityResiduals(29));abs(result.equalityResiduals)];
if numel(result.equalityResiduals)==12
 names=[labels,"step distance","initial toe vx","initial toe vz","final toe z","final toe vx","final toe vz",...
  "touchdown Fx","touchdown Fz","liftoff Fx","liftoff Fz","horizontal impulse","vertical impulse","COM height periodicity"];
 times=[reshape(tr.time(idx),[],1);tr.time(end);0;0;repmat(tr.time(end),3,1);0;0;...
  result.stanceTime;result.stanceTime;repmat(tr.time(end),3,1)];
else
 times=[reshape(tr.time(idx),[],1);repmat(tr.time(end),22,1)];
 times(end-4:end-3)=0;
end
times(peak==0)=NaN;
summary=table(names',peak,times,peak>tol,'VariableNames',{'constraint','normalizedViolation','time_s','failed'});
writetable(sortrows(summary,'normalizedViolation','descend'),fullfile(folder,'violations.csv'));
writetable(array2table([tr.time,tr.phase,result.nodeConstraints],'VariableNames',cellstr(["time","phase",labels])),fullfile(folder,'residuals.csv'));
intervals=table('Size',[0 6],'VariableTypes',{'string','double','double','double','double','double'},...
 'VariableNames',{'constraint','phase','start_s','end_s','peak_s','peakViolation'});
for k=1:30
 for phase=1:2
  mask=tr.phase==phase & result.nodeConstraints(:,k)>tol;
  edges=diff([false;mask;false]);
  starts=find(edges==1); finishes=find(edges==-1)-1;
  for j=1:numel(starts)
   ids=starts(j):finishes(j);
   [value,pos]=max(result.nodeConstraints(ids,k));
   intervals(end+1,:)={names(k),phase,tr.time(ids(1)),tr.time(ids(end)),tr.time(ids(pos)),value};
  end
 end
end
writetable(intervals,fullfile(folder,'violation_intervals.csv'));
fid=fopen(fullfile(folder,'report.txt'),'w');
fprintf(fid,'Source: %s\nValid: %d\nTolerance: %.9g\nCost: %.12g\n',src,result.valid,tol,result.cost);
write_gait_summary(fid,result.speed,result.cot,result.maxViolation,result.stanceTime,result.flightTime,result.vx0,result.thetaL,result.r0);
for k=find(peak>tol)'
 fprintf(fid,'%s | %.9g | %.9g s\n',names(k),peak(k),times(k));
end
fclose(fid);
fprintf('Stage 8 export | %s | valid %d | max violation %.9g\n',folder,result.valid,result.maxViolation);
fig=figure('Visible','off','Position',[50 50 1250 820]);
guard=onCleanup(@()close(fig));
layout=tiledlayout(fig,3,1);
title(layout,sprintf('Stage 8 | valid %d | max violation %.6g | speed %.5g m/s | CoT %.5g',result.valid,result.maxViolation,result.speed,result.cot));
for side=1:2
 ax=nexttile(layout); hold(ax,'on');
 columns=(side-1)*2+(1:2);
 for joint=1:2
  u=tr.torque(:,columns(joint));
  plot(ax,tr.time,u,'LineWidth',1.4);
  ids=(side-1)*13+joint+[4 6];
  bad=any(result.nodeConstraints(:,ids)>tol,2);
  u(~bad)=NaN;
  plot(ax,tr.time,u,'r.-','LineWidth',2,'HandleVisibility','off');
 end
 legend(ax,'Hip','Knee'); ylabel(ax,sprintf('Leg %d torque [Nm]',side));
 xline(ax,result.stanceTime,'--','HandleVisibility','off'); grid(ax,'on');
end
ax=nexttile(layout);
bad=find(peak>tol);
if isempty(bad)
 text(ax,.5,.5,'All constraints passed','HorizontalAlignment','center');
else
 [row,col]=find(result.nodeConstraints(:,bad(bad<=30))>tol);
 scatter(ax,tr.time(row),col,12,'r','filled'); hold(ax,'on');
 endpoints=find(bad>30);
 scatter(ax,times(bad(endpoints)),endpoints,25,'r','filled');
 ylim(ax,[0 numel(bad)+1]); yticks(ax,1:numel(bad)); yticklabels(ax,names(bad));
end
xlabel(ax,'Time [s]'); xlim(ax,[0 tr.time(end)]); grid(ax,'on');
exportgraphics(fig,fullfile(folder,'violations.png'));
end


