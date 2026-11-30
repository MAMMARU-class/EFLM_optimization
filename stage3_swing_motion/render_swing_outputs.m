function render_swing_outputs(one,current,next,p,folder,label)
% Saved-data rendering: stance, optimized swing, and next stance touchdown.
assert(one.valid,'Only feasible swings can be rendered as successful motions.');
r=current.final; b=r.body; target=next.final;
animation=fullfile(folder,'animation'); plots=fullfile(folder,'plot');
if ~isfolder(animation), mkdir(animation); end
if ~isfolder(plots), mkdir(plots); end
[~,ankle]=eflm_geometry(one.q(:,1),one.q(:,2),one.springDisplacement,p);
flightAngles=[one.q ankle];
times=[b.t(:);b.Ts+one.t(2:end);b.T];
angles=[r.angles;flightAngles(2:end,:);target.angles(1,:)];
phases=[repmat({'stance'},numel(b.t),1);repmat({'swing'},numel(one.t)-1,1);{'touchdown'}];
writetable(table(times,angles(:,1),angles(:,2),angles(:,3),phases,...
 'VariableNames',{'time','hip_rad','knee_rad','ankle_rad','phase'}),fullfile(plots,'joint_angles.csv'));
fig=figure('Visible','off','Color','white','Position',[100 100 1200 600]);
figGuard=onCleanup(@()close(fig)); %#ok<NASGU>
ax=axes(fig); hold(ax,'on');
lines=plot(ax,times,rad2deg(angles),'LineWidth',1.8);
xlim(ax,[0 b.T]); grid(ax,'on'); yl=ylim(ax);
patch(ax,[b.Ts b.T b.T b.Ts],[yl(1) yl(1) yl(2) yl(2)],...
 [.7 .7 .7],'FaceAlpha',.2,'EdgeColor','none','HandleVisibility','off');
for j=1:3
 plot(ax,b.T,rad2deg(target.angles(1,j)),'o','Color',lines(j).Color,...
  'MarkerFaceColor',lines(j).Color,'HandleVisibility','off');
end
xline(ax,b.Ts,'--','Liftoff','HandleVisibility','off');
xlabel(ax,'Time [s]'); ylabel(ax,'Joint angle [deg]');
legend(ax,lines,{'Hip','Knee','Ankle'},'Location','best');
title(ax,[label ' | stance - swing - touchdown']);
exportgraphics(fig,fullfile(plots,'joint_angles.png'),'Resolution',180);
clear figGuard

fps=30; speed=.1;
if isfield(current.settings,'fps'), fps=current.settings.fps; end
if isfield(current.settings,'playbackSpeed'), speed=current.settings.playbackSpeed; end
flightX=b.x(end)+b.vx(end)*one.t;
flightZ=b.z(end)+b.vz(end)*one.t-p.g*one.t.^2/2;
reach=p.L1+p.L2+p.L4+p.LB;
xlimits=[min([b.x;flightX])-reach-.025,max([b.x;flightX])+reach+.025];
ylimits=[min([0;b.z;flightZ])-.025,max([b.z;flightZ])+.035];
frameWidth=1280; frameHeight=2*ceil((frameWidth*diff(ylimits)/diff(xlimits)+70)/2);
fig=figure('Visible','off','Color','white','Units','pixels','Position',[100 100 frameWidth frameHeight]);
figGuard=onCleanup(@()close(fig)); %#ok<NASGU>
ax=axes(fig,'Units','normalized','OuterPosition',[0 0 1 1]); hold(ax,'on');
plot(ax,xlimits,[0 0],'k-');
link=plot(ax,NaN,NaN,'k-','LineWidth',3.9);
spring=plot(ax,NaN,NaN,'b-','LineWidth',3.2);
active=plot(ax,NaN,NaN,'ro','MarkerFaceColor','r','MarkerEdgeColor','k','MarkerSize',9);
passive=plot(ax,NaN,NaN,'ko','MarkerFaceColor','w','MarkerSize',8);
body=plot(ax,NaN,NaN,'bo','MarkerFaceColor','b','MarkerSize',10);
axis(ax,'equal'); xlim(ax,xlimits); ylim(ax,ylimits); grid(ax,'on');
xlabel(ax,'x [m]'); ylabel(ax,'z [m]');
duration=max(4,b.T/speed);
vid=VideoWriter(fullfile(animation,'motion.mp4'),'MPEG-4'); vid.FrameRate=fps;
open(vid); videoGuard=onCleanup(@()close(vid)); %#ok<NASGU>
frameTimes=[linspace(0,b.T,max(2,ceil(duration*fps))),repmat(b.T,1,ceil(.5*fps))];
for time=frameTimes
 if time>=b.T
  x=flightX(end); z=target.body.z(1);
  q=target.angles(1,1:2); ds=target.s(1); phase='Touchdown';
 elseif time<=b.Ts
  x=interp1(b.t,b.x,time); z=interp1(b.t,b.z,time);
  q=interp1(b.t,r.angles(:,1:2),time); ds=interp1(b.t,r.s,time); phase='Stance';
 else
  tau=time-b.Ts;
  x=b.x(end)+b.vx(end)*tau; z=b.z(end)+b.vz(end)*tau-p.g*tau^2/2;
  q=interp1(one.t,one.q,tau); ds=interp1(one.t,one.springDisplacement,tau); phase='Optimized swing';
 end
 [~,~,local]=eflm_geometry(q(1),q(2),ds,p); pts=squeeze(local)'+[x z];
 set(link,'XData',[pts([1 3 4],1);NaN;pts([5 6],1)],'YData',[pts([1 3 4],2);NaN;pts([5 6],2)]);
 set(active,'XData',pts([1 3],1),'YData',pts([1 3],2));
 set(passive,'XData',pts([2 4 5],1),'YData',pts([2 4 5],2));
 delta=pts(5,:)-pts(2,:); lengthSpring=norm(delta);
 normal=[-delta(2),delta(1)]/lengthSpring;
 u=linspace(.1,.9,13); offset=(-1).^(0:12)*min(.012,max(.004,.06*lengthSpring));
 offset([1,end])=0;
 coil=pts(2,:)+[0,u,1]'*delta+[0,offset,0]'*normal;
 set(spring,'XData',coil(:,1),'YData',coil(:,2)); set(body,'XData',x,'YData',z);
 title(ax,sprintf('%s | %s | t = %.4f / %.4f s',label,phase,time,b.T));
 drawnow; writeVideo(vid,getframe(fig));
end
end
