function render_swing_four_steps(folder,stage)
% Four alternating steps, with Stage 6 using STL meshes for both legs.
root=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(root,'common')),fullfile(root,'stage4_1_multi_body_stance'));
saved=load(fullfile(folder,'result.mat'),'result'); result=saved.result;
stanceSaved=load(fullfile(result.stanceFolder,'result.mat'),'result');
stance=stanceSaved.result.final; p=stanceSaved.result.parameters;
[stanceTime,stanceRows]=unique(stance.time,'stable');
stanceState=stance.state(stanceRows,1:6);
Ts=stance.stanceTime; Tf=stance.flightTime;
step=Ts+Tf; swingDuration=Ts+2*Tf; repeat=2*step;
if stage==5
 swing=result.simplified;
 [swingTime,rows]=unique(swing.t,'stable');
 relative=swing.l(rows).*[sin(swing.theta(rows)),-cos(swing.theta(rows))];
 swingHip=swing.foot(rows,:)-relative;
 [~,ankle]=eflm_geometry(swing.q(rows,1),swing.q(rows,2),...
  swing.springDisplacement(rows),p);
 swingAngles=[swing.q(rows,1:2),ankle];
 swingSpring=swing.springDisplacement(rows);
else
 swing=result.trajectory;
 [swingTime,rows]=unique(swing.time,'stable');
 swingHip=swing.state(rows,1:2);
 swingAngles=swing.state(rows,4:6);
 if isfield(swing,'spring'), swingSpring=swing.spring(rows,1);
 else, swingSpring=zeros(numel(rows),1); end
end
assert(abs(swingTime(1))<1e-10 && abs(swingTime(end)-swingDuration)<1e-8,...
 'Swing trajectory does not match the Stage 4 timing.');
stride=swingHip(end,:)-swingHip(1,:)+stanceState(end,1:2)-stanceState(1,1:2);
model=fullfile(root,'model','leg_model');
mount=jsondecode(fileread(fullfile(model,'mujoco','parameters.json')));
names={'body','thigh_L1','shank_L2','toe_L4','spring_link_upper','spring_link_lower'};
mesh=cell(2,numel(names));
mesh{1,1}=biped_trunk_mesh(model,2);
for side=1:2
 for part=2:numel(names)
  source=fullfile(model,'stl',[names{part},'.stl']);
  if side==2 && part>1
   source=fullfile(model,'stl','mirrored',[names{part},'.stl']);
  end
  raw=stlread(source);
  shape=struct('faces',raw.ConnectivityList,'vertices',raw.Points);
  if size(shape.faces,1)>18000, shape=reducepatch(shape,18000); end
  mesh{side,part}=shape;
 end
end
destination=fullfile(folder,'animation');
if ~isfolder(destination), mkdir(destination); end
fps=30; duration=8; frames=fps*duration; horizon=4*step;
xLimits=[min(swingHip(:,1))-.2,max(swingHip(:,1))+2*stride(1)+.25];
zLimits=[-.08,max([swingHip(:,2);stanceState(:,2)])+.20];
figureHandle=figure('Visible','off','Color',[.97 .98 .99],...
 'Units','pixels','Position',[50 50 1280 600]);
figureGuard=onCleanup(@()close(figureHandle));
ax=axes(figureHandle); hold(ax,'on'); grid(ax,'on'); axis(ax,'equal');
xlim(ax,xLimits); ylim(ax,[-.19 .19]); zlim(ax,zLimits);
view(ax,0,10); camproj(ax,'orthographic');
set(ax,'XDir','normal','ZDir','normal','YTick',[]);
xlabel(ax,'Forward x [m]'); zlabel(ax,'Height [m]');
plot3(ax,xLimits,[0 0],[0 0],'-','Color',[.4 .44 .48]);
colors=[.22 .29 .37;.29 .44 .62;.24 .50 .58;.79 .40 .23;.65 .69 .73;.72 .74 .76];
bodyPatch=patch(ax,mesh{1,1},'FaceColor',colors(1,:),'EdgeColor','none',...
 'FaceLighting','gouraud','AmbientStrength',.48);
legPatches=gobjects(2,5);
for side=1:2
 for part=2:6
  legPatches(side,part-1)=patch(ax,mesh{side,part},...
   'FaceColor',.76*colors(part,:)+.12*(side==2),...
   'EdgeColor','none','FaceLighting','gouraud','AmbientStrength',.48);
 end
end
rods=gobjects(2,1);
for side=1:2
 rods(side)=plot3(ax,NaN,NaN,NaN,'-o','LineWidth',3,...
  'Color',colors(2+side,:),'MarkerFaceColor',colors(2+side,:),...
  'MarkerSize',5,'Visible','off');
end
camlight(ax,'headlight');
light(ax,'Position',[.2 -.5 1],'Style','infinite','Color',[.65 .65 .65]);
writer=VideoWriter(fullfile(destination,'motion.mp4'),'MPEG-4');
writer.FrameRate=fps; open(writer); writerGuard=onCleanup(@()close(writer));
for frame=1:frames
 t=(frame-1)*horizon/(frames-1);
 [hip,bodyPhase]=bodyPose(t);
 bodyQ=[hip,0,zeros(1,3)];
 drawPart(bodyPatch,mesh{1,1},bodyQ,1,0);
 for side=1:2
  offset=(side-1)*step;
  local=mod(t+offset,repeat);
  if local<=swingDuration+1e-12
   active=false;
   angles=interp1(swingTime,swingAngles,min(local,swingDuration),'pchip');
   springValue=interp1(swingTime,swingSpring,min(local,swingDuration),'pchip');
  else
   active=true;
   stanceLocal=local-swingDuration;
   q=interp1(stanceTime,stanceState,stanceLocal,'pchip');
   angles=q(4:6);
   springValue=stance.spring(1,1);
  end
  q=[hip,0,angles];
  if stage==6 || active
   for part=2:6
    drawPart(legPatches(side,part-1),mesh{side,part},q,part,.0522*(2*side-3));
   end
   set(rods(side),'Visible','off');
  else
   set(legPatches(side,:),'Visible','off');
   [~,~,points]=eflm_geometry(angles(1),angles(2),springValue,p);
   points=squeeze(points)';
   chain=points([1,3,4,6],:)+hip;
   set(rods(side),'XData',chain(:,1),'YData',.0522*(2*side-3)*ones(4,1),...
    'ZData',chain(:,2),'Visible','on');
  end
 end
 title(ax,sprintf('Stage %d | four steps | t = %.3f s | step %d | %s',...
  stage,t,min(4,1+floor(t/step)),bodyPhase));
 drawnow;
 writeVideo(writer,getframe(figureHandle));
 if frame==1, exportgraphics(figureHandle,fullfile(destination,'start.png')); end
 if frame==round(frames/2), exportgraphics(figureHandle,fullfile(destination,'middle.png')); end
end
settings=struct('stage',stage,'steps',4,'fps',fps,'duration_s',duration,...
 'physicalDuration_s',horizon,'direction','positive x to the right',...
 'fullSTL',stage==6,'xLimits',xLimits,'zLimits',zLimits);
save(fullfile(destination,'render_settings.mat'),'settings');
fprintf('Stage %d four-step video: %s\n',stage,fullfile(destination,'motion.mp4'));

 function [hip,label]=bodyPose(t)
  cycle=floor(t/repeat); local=t-cycle*repeat;
  if local<=swingDuration+1e-12
   hip=interp1(swingTime,swingHip,min(local,swingDuration),'pchip')+cycle*stride;
   label='swing/flight';
  else
   q=interp1(stanceTime,stanceState,local-swingDuration,'pchip');
   hip=swingHip(end,:)+q(1:2)-stanceState(1,1:2)+cycle*stride;
   label='stance';
  end
 end
 function drawPart(handle,shape,q,part,depth)
  origin3d=[q(1),depth,q(2)]; phi=q(3);
  h=phi+q(4); k=h+q(5); footAngle=k-q(6);
  A=origin3d+[p.L1-p.LD,0,0]*rotation(h)';
  B=origin3d+[p.L1,0,0]*rotation(h)';
  C=B+[p.L2,0,0]*rotation(k)';
  D=C+[-p.LB,0,0]*rotation(footAngle)';
  delta=D-A; springAngle=atan2(-delta(3),delta(1));
  offset=mount.spring_upper_mesh_offset_m(:)'; offset(2)=sign(depth)*abs(offset(2));
  origins=[q(1),0,q(2);origin3d;B;C;A+offset*rotation(springAngle)';D];
  rotations={rotation(phi),rotation(h),rotation(k),...
   rotation(footAngle),rotation(springAngle),rotation(springAngle+pi)};
  set(handle,'Vertices',shape.vertices*rotations{part}'+origins(part,:),...
   'Visible','on');
 end
end

function R=rotation(angle)
R=[cos(angle),0,sin(angle);0,1,0;-sin(angle),0,cos(angle)];
end
