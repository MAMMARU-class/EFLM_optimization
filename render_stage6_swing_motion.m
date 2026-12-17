function render_stage6_swing_motion(folder)
% Plot saved Stage 6 torques and render four steps with STL on both legs.
saved=load(fullfile(folder,'result.mat'),'result'); result=saved.result;
assert(result.swingConstraintsSatisfied,'Render a verified Stage 6 solution.');
source=load(fullfile(result.stanceFolder,'result.mat'),'result');
stance=source.result.final;
data=result.trajectory;
[time,rows]=unique(data.time,'stable');
torque=data.torque(rows,:); rpm=data.state(rows,10:11)*30/pi;
moment=data.moment(rows);
Ts=result.stanceTime; Tf=result.flightTime; step=Ts+Tf;
destination=fullfile(folder,'plots');
if ~isfolder(destination), mkdir(destination); end
fig=figure('Visible','off','Color','w','Position',[60 60 1250 930]);
guard=onCleanup(@()close(fig));
layout=tiledlayout(fig,3,1,'Padding','compact','TileSpacing','compact');
ax=nexttile(layout); hold(ax,'on'); grid(ax,'on');
plot(ax,time*1000,torque(:,1),'LineWidth',1.5,'DisplayName','Hip');
plot(ax,time*1000,torque(:,2),'LineWidth',1.5,'DisplayName','Knee');
yline(ax,9,'k:','HandleVisibility','off');
yline(ax,-9,'k:','HandleVisibility','off');
xline(ax,Tf*1000,'k--','HandleVisibility','off');
xline(ax,step*1000,'k--','HandleVisibility','off');
ylabel(ax,'Swing torque [N m]'); legend(ax,'Location','best');
title(ax,sprintf('Stage 6 swing | %.3f m/s | max violation %.3g',result.speed,result.maxViolation));
ax=nexttile(layout); hold(ax,'on'); grid(ax,'on');
plot(ax,time*1000,rpm(:,1),'LineWidth',1.2,'DisplayName','Hip');
plot(ax,time*1000,rpm(:,2),'LineWidth',1.2,'DisplayName','Knee');
yline(ax,415,'k:','HandleVisibility','off');
yline(ax,-415,'k:','HandleVisibility','off');
xline(ax,Tf*1000,'k--','HandleVisibility','off');
xline(ax,step*1000,'k--','HandleVisibility','off');
ylabel(ax,'Joint speed [rpm]');
ax=nexttile(layout); hold(ax,'on'); grid(ax,'on');
plot(ax,time*1000,moment,'LineWidth',1.3);
xline(ax,Tf*1000,'k--'); xline(ax,step*1000,'k--');
ylabel(ax,'Body constraint moment [N m]'); xlabel(ax,'Swing time [ms]');
exportgraphics(fig,fullfile(destination,'swing_torque.png'),'Resolution',180);
clear guard

[stanceTime,stanceRows]=unique(stance.time,'stable');
stanceTorque=stance.tau(stanceRows,:);
clock=linspace(0,4*step,2001)';
allTorque=zeros(numel(clock),4);
for side=1:2
 local=mod(clock+(side-1)*step,2*step);
 swinging=local<=Ts+2*Tf;
 allTorque(swinging,2*side-1:2*side)=interp1(time,torque,local(swinging),'pchip');
 allTorque(~swinging,2*side-1:2*side)=interp1(stanceTime,stanceTorque,...
  local(~swinging)-(Ts+2*Tf),'pchip');
end
fig=figure('Visible','off','Color','w','Position',[60 60 1250 650]);
guard=onCleanup(@()close(fig));
ax=axes(fig); hold(ax,'on'); grid(ax,'on');
plot(ax,clock*1000,allTorque(:,1),'Color',[.20 .42 .70],'LineWidth',1.3,'DisplayName','Near hip');
plot(ax,clock*1000,allTorque(:,2),'Color',[.78 .34 .21],'LineWidth',1.3,'DisplayName','Near knee');
plot(ax,clock*1000,allTorque(:,3),'--','Color',[.20 .42 .70],'LineWidth',1.3,'DisplayName','Far hip');
plot(ax,clock*1000,allTorque(:,4),'--','Color',[.78 .34 .21],'LineWidth',1.3,'DisplayName','Far knee');
yline(ax,9,'k:','HandleVisibility','off'); yline(ax,-9,'k:','HandleVisibility','off');
xlabel(ax,'Four-step time [ms]'); ylabel(ax,'Motor torque [N m]');
legend(ax,'Location','best');
title(ax,'Stage 6 swing and Stage 4 stance torques');
exportgraphics(fig,fullfile(destination,'four_step_torque.png'),'Resolution',180);
clear guard
render_swing_four_steps(folder,6);
end
