function render_swing_sequence(folder,centeredOnly)
% Render the saved start sequence and periodic swings without optimization.
if nargin<2, centeredOnly=false; end
s=load(fullfile(folder,'result.mat'),'result'); result=s.result;
s=load(fullfile(result.sourceFolder,'result.mat'),'result'); sequence=s.result;
s=load(fullfile(sequence.settings.targetFolder,'result.mat'),'result'); gait=s.result;
motions=[sequence.jumps(:);{gait}];
n=numel(motions);
assert(result.valid && numel(result.swings)==n && all(cellfun(@(s)s.valid,result.swings)),...
 'A complete feasible Stage 3 sequence is required.');
p=gait.parameters;
animation=fullfile(folder,'animation'); plots=fullfile(folder,'plot');
if ~isfolder(animation), mkdir(animation); end
if ~isfolder(plots), mkdir(plots); end
fps=30; speed=.1;
if isfield(sequence.settings,'fps'), fps=sequence.settings.fps; end
if isfield(sequence.settings,'playbackSpeed'), speed=sequence.settings.playbackSpeed; end
samples=cell(n+4,1); timeOffset=0; footOffset=0;
for i=1:n+4
 index=min(i,n);
 r=motions{index}.final; b=r.body; swing=result.swings{index};
 flight=swing.t(2:end);
 x=[b.x(:); b.x(end)+b.vx(end)*flight];
 z=[b.z(:); b.z(end)+b.vz(end)*flight-p.g*flight.^2/2];
 time=timeOffset+[b.t(:); b.Ts+flight];
 q=[r.angles(:,1:2);swing.q(2:end,:)];
 spring=[r.s(:);swing.springDisplacement(2:end)];
 [toe,ankle]=eflm_geometry(q(:,1),q(:,2),spring,p);
 step=repmat(i,size(time));
 phase=[repmat("stance",numel(b.t),1);repmat("swing",numel(flight),1)];
 samples{i}=table(time,step,phase,footOffset+x,z,footOffset+x+toe(:,1),z+toe(:,2),...
  q(:,1),q(:,2),ankle,spring,'VariableNames',{'time_s','step','phase','hip_x_m','hip_z_m',...
  'foot_x_m','foot_z_m','hip_rad','knee_rad','ankle_rad','spring_m'});
 timeOffset=timeOffset+b.T;
 next=motions{min(index+1,n)}.final.body;
 footOffset=footOffset+b.flightX(end)-next.x(1);
end
one=vertcat(samples{1:n}); five=vertcat(samples{:});
if ~centeredOnly
 writePlots(one,'start_and_1_periodic');
 writePlots(five,'start_and_5_periodic_centered');
 writeMotion(one,'start_and_1_periodic',false,speed);
end
writeMotion(five,'start_and_5_periodic_centered',true,speed);
writeMotion(five,'start_and_5_periodic_centered_realtime',true,1);

 function writePlots(data,name)
  writetable(data,fullfile(plots,[name '.csv']));
  fig=figure('Visible','off','Color','white','Position',[100 100 1150 760]);
  guard=onCleanup(@()close(fig)); %#ok<NASGU>
  layout=tiledlayout(fig,3,1,'TileSpacing','compact');
  ax=nexttile(layout); plot(ax,data.time_s,[data.hip_x_m,data.foot_x_m]);
  ylabel(ax,'x [m]'); legend(ax,{'Hip','Foot'},'Location','best');
  ax=nexttile(layout); plot(ax,data.time_s,[data.hip_z_m,data.foot_z_m]);
  ylabel(ax,'z [m]'); legend(ax,{'Hip','Foot'},'Location','best');
  ax=nexttile(layout); plot(ax,data.time_s,rad2deg([data.hip_rad,data.knee_rad,data.ankle_rad]));
  ylabel(ax,'Joint angle [deg]'); legend(ax,{'Hip','Knee','Ankle'},'Location','best');
  xlabel(ax,'Time [s]');
  for ax=findobj(fig,'Type','axes')'
   grid(ax,'on'); xlim(ax,[0 data.time_s(end)]);
   for start=data.time_s([true;diff(data.step)~=0])'
    if start>0, xline(ax,start,':','HandleVisibility','off'); end
   end
  end
  exportgraphics(fig,fullfile(plots,[name '.png']),'Resolution',150);
 end

 function writeMotion(data,name,centered,playbackSpeed)
  frameWidth=1280;
  if centered, frameWidth=640; end
  fig=figure('Visible','off','Color','white','Units','pixels','Position',[50 50 frameWidth 480]);
  guard=onCleanup(@()close(fig)); %#ok<NASGU>
  ax=axes(fig); hold(ax,'on'); grid(ax,'on'); axis(ax,'equal');
  if centered
   horizontal=[-.325 .325]; xlabel(ax,'Ground position [m]');
   xticks(ax,[]);
  else
   horizontal=[min([data.hip_x_m;data.foot_x_m])-.18,max([data.hip_x_m;data.foot_x_m])+.18];
   xlabel(ax,'x [m]');
  end
  vertical=[min([0;data.foot_z_m])-.04,max(data.hip_z_m)+.06];
  if centered, vertical(1)=min(vertical(1),-.08); end
  xlim(ax,horizontal); ylim(ax,vertical); axis(ax,'manual'); ylabel(ax,'z [m]');
  plot(ax,horizontal,[0 0],'k-','LineWidth',1.3);
  if centered
   grid(ax,'off');
   worldMin=min(data.hip_x_m)+horizontal(1);
   worldMax=max(data.hip_x_m)+horizontal(2);
   marks=.1*(floor(worldMin/.1):ceil(worldMax/.1));
   markX=[marks;marks;NaN(size(marks))];
   markZ=[zeros(size(marks));-.023*ones(size(marks));NaN(size(marks))];
   floorMarks=plot(ax,markX(:),markZ(:),'Color',[.35 .35 .35],'LineWidth',1.5);
   labelPositions=.2*(floor(worldMin/.2):ceil(worldMax/.2));
   floorLabels=text(ax,labelPositions,-.045*ones(size(labelPositions)),...
    compose('%.1f',labelPositions),'HorizontalAlignment','center',...
    'VerticalAlignment','middle','Clipping','on');
  end
  link=plot(ax,NaN,NaN,'k-','LineWidth',3);
  springLink=plot(ax,NaN,NaN,'b-','LineWidth',2);
  joints=plot(ax,NaN,NaN,'ko','MarkerFaceColor','w','MarkerSize',6);
  hip=plot(ax,NaN,NaN,'bo','MarkerFaceColor','b','MarkerSize',8);
  caption=title(ax,'');
  video=VideoWriter(fullfile(animation,[name '.mp4']),'MPEG-4');
  video.FrameRate=fps; open(video);
  closeVideo=onCleanup(@()close(video)); %#ok<NASGU>
  total=data.time_s(end);
  duration=total/playbackSpeed;
  if playbackSpeed~=1, duration=max(4,duration); end
  frameTimes=min(total,(0:ceil(fps*duration)-1)'/fps*(total/duration));
  [~,rows]=unique(data.time_s,'last');
  frames=interp1(data.time_s(rows),[data.hip_x_m(rows),data.hip_z_m(rows),...
   data.hip_rad(rows),data.knee_rad(rows),data.spring_m(rows)],frameTimes);
  [~,~,geometry]=eflm_geometry(frames(:,3),frames(:,4),frames(:,5),p);
  endTimes=data.time_s([diff(data.step)~=0;true]);
  liftTimes=data.time_s(data.phase=="stance" & [data.phase(2:end)=="swing";false]);
  for j=1:numel(frameTimes)
   step=find(frameTimes(j)<=endTimes,1);
   phase='Stance'; if frameTimes(j)>liftTimes(step), phase='Swing'; end
   label=sprintf('Start jump %d',step);
   if step>=n, label=sprintf('Periodic jump %d',step-n+1); end
   x=frames(j,1); z=frames(j,2);
   if centered
    set(floorMarks,'XData',markX(:)-x);
    for k=1:numel(floorLabels)
     floorLabels(k).Position(1)=labelPositions(k)-x;
    end
    x=0;
   end
   pts=squeeze(geometry(j,:,:))'+[x z];
   set(link,'XData',[pts([1 3 4],1);NaN;pts([5 6],1)],...
    'YData',[pts([1 3 4],2);NaN;pts([5 6],2)]);
   set(joints,'XData',pts(:,1),'YData',pts(:,2));
   delta=pts(5,:)-pts(2,:); normal=[-delta(2),delta(1)]/norm(delta);
   u=[0,linspace(.1,.9,13),1]'; zig=[0,(-1).^(0:12),0]';
   coil=pts(2,:)+u*delta+.008*zig*normal;
   set(springLink,'XData',coil(:,1),'YData',coil(:,2));
   set(hip,'XData',x,'YData',z);
   caption.String=sprintf('%s | %s | %.3f / %.3f s',label,phase,frameTimes(j),total);
   drawnow; writeVideo(video,getframe(fig));
  end
 end
end
