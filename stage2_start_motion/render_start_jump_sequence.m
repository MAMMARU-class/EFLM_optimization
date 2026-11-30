function render_start_jump_sequence(result,folder,motionOnly)
% Render the complete start sequence after every jump has finished.
if nargin<3, motionOnly=false; end
assert(result.valid,'A complete feasible sequence is required.');
jumps=result.jumps; p=result.parameters; cfg=result.settings;
animation=fullfile(folder,'animation'); plots=fullfile(folder,'plots');
if ~isfolder(animation), mkdir(animation); end
if ~isfolder(plots), mkdir(plots); end
n=numel(jumps); endTimes=zeros(n,1); startTimes=zeros(n,1);
offsets=zeros(n,1); flightStarts=zeros(n,1);
for i=1:n
 b=jumps{i}.final.body;
 if i>1
  startTimes(i)=endTimes(i-1);
  offsets(i)=offsets(i-1)+jumps{i-1}.final.body.landingFootX;
 end
 endTimes(i)=startTimes(i)+b.T;
 flightStarts(i)=startTimes(i)+b.Ts;
end
total=endTimes(end);
t=[]; x=[]; z=[]; fx=[]; fz=[]; angleT=[]; angles=[];
torque=[]; spring=[]; power=[];
for i=1:n
 r=jumps{i}.final; b=r.body;
 stanceT=startTimes(i)+b.t(:);
 flightT=startTimes(i)+b.Ts+b.flightTime(2:end);
 t=[t;stanceT;flightT]; %#ok<AGROW>
 x=[x;offsets(i)+b.x(:);offsets(i)+b.flightX(2:end)]; %#ok<AGROW>
 z=[z;b.z(:);b.flightZ(2:end)]; %#ok<AGROW>
 fx=[fx;b.Fx(:);zeros(numel(flightT),1)]; %#ok<AGROW>
 fz=[fz;b.Fz(:);zeros(numel(flightT),1)]; %#ok<AGROW>
 angleT=[angleT;stanceT;NaN]; %#ok<AGROW>
 angles=[angles;rad2deg(r.angles(:,1:2));NaN(1,2)]; %#ok<AGROW>
 torque=[torque;r.tau;NaN(1,2)]; %#ok<AGROW>
 spring=[spring;1000*r.s(:);NaN]; %#ok<AGROW>
 power=[power;r.power;NaN(1,2)]; %#ok<AGROW>
end
fps=cfg.fps; seconds=2*max(4,total/cfg.playbackSpeed);
fig=figure('Visible','off','Color','white','Units','pixels','Position',[50 50 1600 850]);
figGuard=onCleanup(@()close(fig)); %#ok<NASGU>
layout=tiledlayout(fig,4,2,'TileSpacing','compact','Padding','compact');
motion=nexttile(layout,1,[1 2]); hold(motion,'on');
motionY=[min([0;z])-.05,max(z)+.08]; ylim(motion,motionY); axis(motion,'equal');
drawnow; panel=getpixelposition(motion);
center=(min(x)+max(x))/2;
halfWidth=max((max(x)-min(x))/2+.04,diff(motionY)*panel(3)/panel(4)/2);
xlim(motion,center+[-halfWidth halfWidth]); axis(motion,'manual'); grid(motion,'on');
ylabel(motion,'z [m]'); plot(motion,xlim(motion),[0 0],'k-','LineWidth',1.5);
link=plot(motion,NaN,NaN,'k-','LineWidth',3,'Tag','sequenceLink');
springLink=plot(motion,NaN,NaN,'b-','LineWidth',2.5,'Tag','sequenceSpring');
joints=plot(motion,NaN,NaN,'ko','MarkerFaceColor','w','MarkerSize',6,'Tag','sequenceJoints');
body=plot(motion,NaN,NaN,'bo','MarkerFaceColor','b','MarkerSize',8,'Tag','sequenceBody');
series={{t,x,z},{t,fx,fz},{angleT,angles(:,1),angles(:,2)},...
 {angleT,torque(:,1),torque(:,2)},{angleT,spring,[]},...
 {angleT,power(:,1),power(:,2)}};
labels={'COM position [m]','GRF [N]','Joint angle [deg]',...
 'Torque [N m]','Spring [mm]','Power [W]'};
cursors=gobjects(6,1); lineWidth=1.5;
for j=1:6
 ax=nexttile(layout,j+2); hold(ax,'on');
 plot(ax,series{j}{1},series{j}{2},'LineWidth',lineWidth);
 if ~isempty(series{j}{3}), plot(ax,series{j}{1},series{j}{3},'LineWidth',lineWidth); end
 xlim(ax,[0 total]); ylabel(ax,labels{j}); grid(ax,'on'); yl=ylim(ax);
 for i=1:n
  patch(ax,[flightStarts(i) endTimes(i) endTimes(i) flightStarts(i)],...
   [yl(1) yl(1) yl(2) yl(2)],[.7 .7 .7],...
   'FaceAlpha',.25,'EdgeColor','none','HandleVisibility','off');
 end
 ylim(ax,yl);
 cursors(j)=plot(ax,[0 0],yl,'r-','LineWidth',3*lineWidth,'HandleVisibility','off');
 if j>=5, xlabel(ax,'time [s]'); end
end
set(cursors,'Visible','off');
title(motion,sprintf('Complete start motion | %.3f s | %d jumps',total,n));
exportgraphics(fig,fullfile(plots,'sequence.png'),'Resolution',180);
if ~motionOnly
vid=VideoWriter(fullfile(animation,'one_cycle_dashboard.mp4'),'MPEG-4'); vid.FrameRate=fps;
open(vid); videoGuard=onCleanup(@()close(vid)); %#ok<NASGU>
for time=linspace(0,total,max(2,ceil(seconds*fps)))
 [step,localTime,px,pz,stance,ang,ds]=sample(time);
 updateMotion(px,pz,stance,ang,ds);
 for j=1:6, set(cursors(j),'XData',[time time],'Visible','on'); end
 title(motion,sprintf('Start motion | jump %d/%d | t = %.3f / %.3f s',step,n,time,total));
 drawnow; writeVideo(vid,getframe(fig));
end
clear videoGuard
end
% Match the stage1 motion renderer: metric camera, articulated markers,
% zigzag spring, and one simulation second per playbackSpeed video seconds.
duration=max(4,total/cfg.playbackSpeed);
reach=p.L1+p.L2+p.L4+p.LB;
xlimits=[min(x)-reach-.025,max(x)+reach+.025];
ylimits=[min(0,min(z))-.025,max(z)+.035];
frameWidth=1280;
frameHeight=2*ceil((frameWidth*diff(ylimits)/diff(xlimits)+70)/2);
motionFig=figure('Visible','off','Color','white','Units','pixels',...
 'Position',[50 50 frameWidth frameHeight]);
motionGuard=onCleanup(@()close(motionFig)); %#ok<NASGU>
motionAx=axes(motionFig,'Units','normalized','OuterPosition',[0 0 1 1]);
hold(motionAx,'on'); plot(motionAx,xlimits,[0 0],'k-');
rigid=plot(motionAx,NaN,NaN,'k-','LineWidth',3.9);
coil=plot(motionAx,NaN,NaN,'b-','LineWidth',3.2);
active=plot(motionAx,NaN,NaN,'ro','MarkerFaceColor','r','MarkerEdgeColor','k','MarkerSize',9);
passive=plot(motionAx,NaN,NaN,'ko','MarkerFaceColor','w','MarkerSize',8);
mass=plot(motionAx,NaN,NaN,'bo','MarkerFaceColor','b','MarkerSize',10);
axis(motionAx,'equal'); xlim(motionAx,xlimits); ylim(motionAx,ylimits);
grid(motionAx,'on'); xlabel(motionAx,'x [m]'); ylabel(motionAx,'z [m]');
renderInfo=struct('direction','positive x displayed right',...
 'flight','body only; leg hidden','playbackSpeed',total/duration,...
 'fps',fps,'camera','fixed','xlimits',xlimits,'ylimits',ylimits,...
 'frameSize',[frameWidth frameHeight]);
save(fullfile(animation,'render_settings.mat'),'renderInfo');
vid=VideoWriter(fullfile(animation,'motion.mp4'),'MPEG-4'); vid.FrameRate=fps;
open(vid); motionVideoGuard=onCleanup(@()close(vid)); %#ok<NASGU>
for time=linspace(0,total,max(2,ceil(duration*fps)))
 [step,~,px,pz,stance,ang,ds]=sample(time);
 if stance
  [~,~,local]=eflm_geometry(ang(1),ang(2),ds,p);
  pts=squeeze(local)'+[px pz];
  set(rigid,'XData',[pts([1 3 4],1);NaN;pts([5 6],1)],...
   'YData',[pts([1 3 4],2);NaN;pts([5 6],2)],'Visible','on');
  set(active,'XData',pts([1 3],1),'YData',pts([1 3],2),'Visible','on');
  set(passive,'XData',pts([2 4 5],1),'YData',pts([2 4 5],2),'Visible','on');
  delta=pts(5,:)-pts(2,:); lengthSpring=norm(delta);
  normal=[-delta(2),delta(1)]/lengthSpring;
  u=linspace(.1,.9,13); offset=(-1).^(0:12)*min(.012,max(.004,.06*lengthSpring));
  offset([1,end])=0;
  springPts=pts(2,:)+[0,u,1]'*delta+[0,offset,0]'*normal;
  set(coil,'XData',springPts(:,1),'YData',springPts(:,2),'Visible','on');
  label=sprintf('Stance: optimized start motion | jump %d/%d',step,n);
 else
  set([rigid,coil,active,passive],'Visible','off');
  label=sprintf('Flight: ballistic body (leg hidden) | jump %d/%d',step,n);
 end
 set(mass,'XData',px,'YData',pz);
 title(motionAx,sprintf('%s | t = %.5f s | playback %.4fx',label,time,total/duration));
 drawnow; writeVideo(vid,getframe(motionFig));
end

 function [step,localTime,px,pz,stance,ang,ds]=sample(time)
  step=find(time<=endTimes,1); if isempty(step), step=n; end
  r=jumps{step}.final; b=r.body;
  localTime=max(0,min(b.T,time-startTimes(step)));
  stance=localTime<=b.Ts;
  if stance
   px=offsets(step)+interp1(b.t,b.x,localTime);
   pz=interp1(b.t,b.z,localTime);
   ang=interp1(b.t,r.angles(:,1:2),localTime);
   ds=interp1(b.t,r.s,localTime);
  else
   f=localTime-b.Ts;
   px=offsets(step)+b.x(end)+b.vx(end)*f;
   pz=b.z(end)+b.vz(end)*f-p.g*f*f/2;
   ang=[]; ds=[];
  end
 end
 function updateMotion(px,pz,stance,ang,ds)
  if stance
   [~,~,local]=eflm_geometry(ang(1),ang(2),ds,p);
   pts=squeeze(local)'+[px pz];
   set(link,'XData',[pts([1 3 4],1);NaN;pts([5 6],1)],...
    'YData',[pts([1 3 4],2);NaN;pts([5 6],2)],'Visible','on');
   set(joints,'XData',pts(:,1),'YData',pts(:,2),'Visible','on');
   set(springLink,'XData',pts([2 5],1),'YData',pts([2 5],2),'Visible','on');
  else
   set([link,springLink,joints],'Visible','off');
  end
  set(body,'XData',px,'YData',pz);
 end
end
