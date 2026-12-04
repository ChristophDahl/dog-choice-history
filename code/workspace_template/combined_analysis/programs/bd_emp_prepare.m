function H=bd_emp_prepare(D,X,C,model,nq)
% Nested Gauss-Hermite integration: dog intercept, and dog-context
% intercept (E3) / slope (E4). Independent normal effects by construction.
[H.z,H.lw]=bd_gh(nq); H.model=model;H.p=size(X,2);H.X=X;H.y=D.Y;H.x=D.Evidence;
[H.dogs,~,di]=unique(D.Dog);H.groups=cell(numel(H.dogs),1);
if model>=3, zB=H.z;lB=H.lw;else,zB=0;lB=0;end
if model>=4, zW=H.z;lW=H.lw;else,zW=0;lW=0;end
[B,W]=ndgrid(zB,zW);[LB,LW]=ndgrid(lB,lW);H.zB=B(:)';H.zW=W(:)';H.innerLW=LB(:)'+LW(:)';
for i=1:numel(H.dogs)
 G=struct('idx',{},'X',{},'x',{},'y',{},'c',{});
 for c=unique(C(di==i))'
  j=find(di==i&C==c);G(end+1)=struct('idx',j,'X',X(j,:),'x',D.Evidence(j),'y',D.Y(j),'c',c);
 end
 H.groups{i}=G;
end
end
