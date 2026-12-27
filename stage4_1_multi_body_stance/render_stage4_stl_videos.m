function render_stage4_stl_videos(folder,result,stage1,root,swing)
% Render one cycle in world coordinates, with forward motion toward the right.
p=result.parameters; r=result.dense; b=r.body;
if nargin<5, swing=[]; end
stage5=~isempty(swing);
fixedSwing=isfield(p,'fixedSwing') && ~stage5;
[poseTime,poseRows]=unique(r.time,'stable');
base=stage1.final; b1=base.body;
status='Stage 4';
if ~result.valid, status='Stage 4 (infeasible candidate)'; end
if stage5
 status='Stage 5';
 if ~swing.valid, status='Stage 5 (infeasible candidate)'; end
 relativeFoot=swing.l.*[sin(swing.theta),-cos(swing.theta)];
 swingHip=swing.foot-relativeFoot;
 knee=swing.q(:,2);
 hipAngle=swing.q(:,1);
 calfAngle=hipAngle+knee;
 kneePosition=swingHip+p.L1*[cos(hipAngle),-sin(hipAngle)];
 anklePosition=kneePosition+p.L2*[cos(calfAngle),-sin(calfAngle)];
 stickPoints=[swingHip,kneePosition,anklePosition,swing.foot];
end
dest=fullfile(folder,'animation'); if ~isfolder(dest), mkdir(dest); end
model=fullfile(root,'model','leg_model');
mount=jsondecode(fileread(fullfile(model,'mujoco','parameters.json')));
meshNames={'body','thigh_L1','shank_L2','toe_L4','spring_link_upper','spring_link_lower'};
meshes=cell(size(meshNames));
meshes{1}=biped_trunk_mesh(model,1+fixedSwing);
for i=2:numel(meshes)
 part=stlread(fullfile(model,'stl',[meshNames{i},'.stl']));
 meshes{i}=struct('faces',part.ConnectivityList,'vertices',part.Points);
 if size(meshes{i}.faces,1)>18000, meshes{i}=reducepatch(meshes{i},18000); end
end
swingMeshes=meshes;
if fixedSwing
 for i=2:numel(meshNames)
  part=stlread(fullfile(model,'stl','mirrored',[meshNames{i},'.stl']));
  swingMeshes{i}=struct('faces',part.ConnectivityList,'vertices',part.Points);
  if size(swingMeshes{i}.faces,1)>18000, swingMeshes{i}=reducepatch(swingMeshes{i},18000); end
 end
end
colors=[.22 .29 .37;.29 .44 .62;.24 .50 .58;.79 .40 .23;.65 .69 .73;.72 .74 .76];
limits=[min([b1.x(1);r.state(1,1)])-.18,max(b.distance,b1.distance)+.30];
heights=[-.09,max([b1.flightZ;r.com(:,2)])+.19];
fps=30; duration=4; frames=duration*fps;
if stage5
 duration=3; frames=duration*fps;
 limits=[min(stickPoints(:,1:2:end),[],'all')-.15,max(stickPoints(:,1:2:end),[],'all')+.15];
 heights=[-.07,max(stickPoints(:,2:2:end),[],'all')+.14];
 render(false,'motion.mp4');
 save(fullfile(dest,'render_settings.mat'),'fps','duration','limits','heights');
 return
end
render(false,'motion.mp4');
render(true,'stage1_vs_stage4.mp4');
flightDescription='ballistic reference with body only; no Stage 4 swing solution';
if fixedSwing, flightDescription='ballistic reference with swing leg fixed to body'; end
renderInfo=struct('fps',fps,'duration',duration,'direction','positive x to the right',...
 'comparisonClock','same physical time, one cycle; completed panel holds',...
 'flight',flightDescription,...
 'meshNames',{meshNames},'xLimits',limits,'zLimits',heights);
save(fullfile(dest,'render_settings.mat'),'renderInfo');
 function render(compare,name)
  rows=1+double(compare);
  fig=figure('Visible','off','Color',[.97 .98 .99],'Units','pixels','Position',[40 40 1120 rows*390]);
  figGuard=onCleanup(@()close(fig));
  layout=tiledlayout(fig,rows,1,'Padding','compact','TileSpacing','compact');
  ax=nexttile(layout); setup(ax);
  if stage5
   view(ax,0,10);
   swingStick=plot3(ax,NaN,NaN,NaN,'-o','Color',[.61 .32 .13],...
    'LineWidth',3,'MarkerFaceColor',[.61 .32 .13],'MarkerSize',5);
   otherStick=plot3(ax,NaN,NaN,NaN,'-o','Color',[.25 .44 .60],...
    'LineWidth',3,'MarkerFaceColor',[.25 .44 .60],'MarkerSize',5);
  end
  if fixedSwing
   view(ax,0,10);
   swingParts=gobjects(numel(meshes),1);
   for j=2:numel(meshes)
    swingParts(j)=patch(ax,swingMeshes{j},'FaceColor',.55*colors(j,:)+.35,'EdgeColor','none');
   end
  end
  parts=gobjects(numel(meshes),1);
  for j=1:numel(meshes)
   parts(j)=patch(ax,meshes{j},'FaceColor',colors(j,:),'EdgeColor','none',...
    'FaceLighting','gouraud','AmbientStrength',.48);
  end
  camlight(ax,'headlight');
  light(ax,'Position',[.2 -.5 1],'Style','infinite','Color',[.65 .65 .65]);
  if compare
   ax1=nexttile(layout); setup(ax1);
   bars=plot3(ax1,NaN,NaN,NaN,'-o','Color',[.21 .37 .53],...
    'LineWidth',3,'MarkerSize',5,'MarkerFaceColor',[.21 .37 .53]);
   spring=plot3(ax1,NaN,NaN,NaN,'-','Color',[.72 .46 .23],'LineWidth',3);
   hip=plot3(ax1,NaN,NaN,NaN,'o','MarkerFaceColor',[.21 .37 .53],'Color',[.21 .37 .53],'MarkerSize',7);
  end
  writer=VideoWriter(fullfile(dest,name),'MPEG-4'); writer.FrameRate=fps;
  open(writer); writerGuard=onCleanup(@()close(writer));
  horizon=b.T; if compare, horizon=max(b.T,b1.T); end
  if stage5, horizon=swing.t(end); end
  stancePreviewSaved=false;
  for time=linspace(0,horizon,frames)
   if stage5
    t=time;
    stance=t>=b.Tf && t<=b.T;
    local=max(0,min(b.Ts,t-b.Tf));
    [q,~]=stage4Pose(local);
    points=reshape(interp1(swing.t,stickPoints,t,'pchip'),2,[])';
    q(1:2)=points(1,:);
    set(swingStick,'XData',points(:,1),'YData',.08*ones(4,1),'ZData',points(:,2));
    if stance
     set(otherStick,'Visible','off');
    else
     paired=t+b.T*(2*(t<b.Tf)-1);
     other=reshape(interp1(swing.t,stickPoints,paired,'pchip'),2,[])';
     other=other+(points(1,:)-other(1,:));
     set(otherStick,'Visible','on','XData',other(:,1),'YData',zeros(4,1),'ZData',other(:,2));
    end
   else
    t=min(time,b.T);
    [q,stance]=stage4Pose(t);
   end
   drawMeshes(parts,q,stance,-.0522,meshes);
   if fixedSwing
    drawMeshes(swingParts,[q(1:3),p.fixedSwing.angles],true,.0522,swingMeshes);
   end
   if stage5
    label='Flight reference';
    if stance, label='Multi-body stance'; end
    title(ax,sprintf('%s  |  %s  |  t = %.3f s  |  stance reference %.3f m/s',status,label,t,b.speed));
   else
    title(ax,sprintf('%s  |  %s  |  t = %.3f s  |  %.3f m/s  |  CoT %.3f',...
     status,phase(stance,time>b.T),t,b.speed,r.cot));
   end
   if compare
    t1=min(time,b1.T);
    [xy,showLeg,points]=stage1Pose(t1);
    set(hip,'XData',xy(1),'YData',0,'ZData',xy(2));
    if showLeg
     poly=points([1 3 4 5 6],:); set(bars,'XData',poly(:,1),'YData',zeros(size(poly,1),1),'ZData',poly(:,2),'Visible','on');
     poly=points([2 5],:); set(spring,'XData',poly(:,1),'YData',zeros(2,1),'ZData',poly(:,2),'Visible','on');
    else
     set([bars,spring],'Visible','off');
    end
    title(ax1,sprintf('Stage 1  |  %s  |  t = %.3f s  |  %.3f m/s  |  CoT %.3f',...
     phase(showLeg,time>b1.T),t1,b1.speed,base.cot));
   end
   drawnow;
   writeVideo(writer,getframe(fig));
   if time==0
    if compare, preview='comparison_preview.png'; else, preview='stance_preview.png'; end
    exportgraphics(fig,fullfile(dest,preview));
   end
   if stage5 && stance && ~stancePreviewSaved
    exportgraphics(fig,fullfile(dest,'stance_swing_preview.png'));
    stancePreviewSaved=true;
   end
  end
 end
 function setup(ax)
  hold(ax,'on'); grid(ax,'on'); axis(ax,'equal');
  xlim(ax,limits); ylim(ax,[-.25 .25]); zlim(ax,heights);
  plot3(ax,limits,[0 0],[0 0],'-','Color',[.4 .44 .48],'LineWidth',1);
  view(ax,0,0); camproj(ax,'orthographic');
  set(ax,'XDir','normal','ZDir','normal','YTick',[]);
  xlabel(ax,'Forward x [m]'); zlabel(ax,'Height [m]');
 end
 function [q,stance]=stage4Pose(t)
  stance=t<=b.Ts;
  if stance
   q=interp1(poseTime,r.state(poseRows,1:6),t,'pchip');
  else
   dt=t-b.Ts; q=r.state(end,1:6);
   q(1:2)=q(1:2)+[b.flightVx(1)*dt,b.flightVz(1)*dt-p.g*dt^2/2];
  end
 end
 function [xy,stance,points]=stage1Pose(t)
  stance=t<=b1.Ts; points=[];
  if stance
   xy=interp1(b1.t,[b1.x,b1.z],t);
   angles=interp1(b1.t,base.angles(:,1:2),t);
   s=interp1(b1.t,base.s,t);
   [~,~,links]=eflm_geometry(angles(1),angles(2),s,stage1.parameters);
   points=squeeze(links)'+xy;
  else
   dt=t-b1.Ts;
   xy=[b1.x(end)+b1.vx(end)*dt,b1.z(end)+b1.vz(end)*dt-stage1.parameters.g*dt^2/2];
  end
 end
 function drawMeshes(handles,q,stance,depth,partMeshes)
  hip=[q(1),depth,q(2)]; phi=q(3); h=phi+q(4); k=h+q(5); ankle=k-q(6);
  A=hip+[p.L1-p.LD,0,0]*rot(h)';
  B=hip+[p.L1,0,0]*rot(h)';
  C=B+[p.L2,0,0]*rot(k)';
  D=C+[-p.LB,0,0]*rot(ankle)';
  delta=D-A; axisAngle=atan2(-delta(3),delta(1));
  offset=mount.spring_upper_mesh_offset_m(:)'; offset(2)=sign(depth)*abs(offset(2));
  origins=[q(1),0,q(2);hip;B;C;A+offset*rot(axisAngle)';D];
  rotations={rot(phi),rot(h),rot(k),rot(ankle),rot(axisAngle),rot(axisAngle+pi)};
  for j=1:numel(handles)
   if ~isgraphics(handles(j)), continue; end
   if j==1 || stance
    set(handles(j),'Vertices',partMeshes{j}.vertices*rotations{j}'+origins(j,:),'Visible','on');
   else
    set(handles(j),'Visible','off');
   end
  end
 end
end
function R=rot(a)
R=[cos(a),0,sin(a);0,1,0;-sin(a),0,cos(a)];
end
function label=phase(stance,finished)
if finished, label='cycle complete';
elseif stance, label='stance';
else, label='ballistic flight';
end
end
