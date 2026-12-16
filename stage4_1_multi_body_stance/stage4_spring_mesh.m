function mesh=stage4_spring_mesh(nk,u,degree,knots)
% Open-uniform spring spline and its first two normalized-time derivatives.
if nargin<3, degree=3; end
u=u(:);
if nargin<4
 breaks=linspace(0,1,nk-degree+1);
 knots=[zeros(1,degree),breaks,ones(1,degree)];
end
B=spline_basis(u,knots,degree);
D=derivativeBasis(degree);
L=derivativeBasis(degree-1);
A=zeros(numel(u),nk);
for i=1:nk
 left=knots(i+degree)-knots(i);
 right=knots(i+degree+1)-knots(i+1);
 if left>0, A(:,i)=A(:,i)+degree/left*L(:,i); end
 if right>0, A(:,i)=A(:,i)-degree/right*L(:,i+1); end
end
B(u==1,:)=0; B(u==1,end)=1;
mesh=struct('u',u,'B',B,'D',D,'A',A,'degree',degree,'knots',knots);
 function derivative=derivativeBasis(order)
  evaluation=u;
  evaluation(evaluation==1)=1-eps;
  lower=spline_basis(evaluation,knots,order-1);
  derivative=zeros(numel(u),numel(knots)-order-1);
  for j=1:size(derivative,2)
   a=knots(j+order)-knots(j);
   b=knots(j+order+1)-knots(j+1);
   if a>0, derivative(:,j)=derivative(:,j)+order/a*lower(:,j); end
   if b>0, derivative(:,j)=derivative(:,j)-order/b*lower(:,j+1); end
  end
 end
end
