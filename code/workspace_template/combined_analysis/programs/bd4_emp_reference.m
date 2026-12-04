function T=bd4_emp_reference(theta,H,train,priorSD)
% Selected dog with most training trials. Independent nested adaptive integrals.
% E4 also uses two-dimensional inner reference integration; expensive.
[~,~,~,~,D]=bd4_emp_eval(theta,H,train,priorSD,false);n=zeros(numel(H.groups),1);for i=1:numel(n),G=H.groups{i};n(i)=sum(train(vertcat(G.idx)));end
[~,i]=max(n);G=H.groups{i};p=H.p;beta=theta(1:p);[sd,~]=bd_scale(theta(p+1:end));d=numel(sd)-1;mu=D{i}.mode;sc=D{i}.scale;shift=D{i}.logMarginal;tailInner=0;
f=@(q)arrayfun(@outer,q);
I=integral(f,-12,12,'RelTol',1e-7,'AbsTol',1e-9);J=integral(f,-18,18,'RelTol',1e-7,'AbsTol',1e-9);v=shift+log(J);tail=abs(log(I)-log(J));err=shift-v;
T=table(H.dogs(i),shift,v,err,tail,tailInner,abs(err)<1e-5&&tail<1e-6&&tailInner<1e-6,'VariableNames',{'Dog','AGHQLogMarginal','ReferenceLogMarginal','Difference','ReferenceDomainChange','MaxInnerDomainChange','Passed'});
 function a=outer(q)
  z=mu+sc*q;ll=log(sc)-.5*z^2-.5*log(2*pi);
  for k=1:numel(G)
   A=G(k);m=double(train(A.idx));Z=zeros(numel(m),d);if d>=1,Z(:,1)=sd(2);end;if d==2,Z(:,2)=sd(3)*A.x;end
   [v0,t]=bd4_reference(A.X*beta+sd(1)*z,Z,m.*A.y,m);ll=ll+v0;tailInner=max(tailInner,t);
  end
  a=exp(ll-shift);
 end
end
