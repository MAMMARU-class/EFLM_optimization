function draw=stage1_leg_pair(ax,result,c)
% The first leg is black, the opposite leg is gray, offset by one step.
r=result.final; b=r.body; p=result.parameters;
colors=[0 0 0;.48 .52 .57];
for j=2:-1:1
 links(j)=plot(ax,NaN,NaN,'Color',colors(j,:),'LineWidth',3);
 springs(j)=plot(ax,NaN,NaN,'Color',[.1 .3 .9]+(j-1)*[.35 .3 .05],'LineWidth',2);
 joints(j)=plot(ax,NaN,NaN,'o','Color',colors(j,:),'MarkerFaceColor','w','MarkerSize',5);
end
draw=@frame;
 function frame(t,x,z)
  for k=1:2
   local=mod(t+(k-1)*b.T,c.T);
   if local<=b.Ts
    a=interp1(b.t,[r.angles(:,1:2),r.s],local);
   else
    a=interp1(c.sw.t,[c.sw.q,c.sw.springDisplacement],min(local-b.Ts,c.sw.t(end)));
   end
   [~,~,pts]=eflm_geometry(a(1),a(2),a(3),p);
   pts=squeeze(pts)'+[x z];
   line=[pts([1 3 4],:);NaN NaN;pts([5 6],:)];
   set(links(k),'XData',line(:,1),'YData',line(:,2));
   set(joints(k),'XData',pts(:,1),'YData',pts(:,2));
   coil=pts([2 5],:);
   if result.settings.springEnabled
    d=coil(2,:)-coil(1,:); u=linspace(.1,.9,13)';
    coil=[coil(1,:);coil(1,:)+u*d+.008*(-1).^(0:12)'*[-d(2) d(1)]/norm(d);coil(2,:)];
   end
   set(springs(k),'XData',coil(:,1),'YData',coil(:,2));
  end
 end
end
