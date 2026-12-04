function [obj,grad,pred]=bdq_predict(theta,H,train,priorSD)
% Nested AGHQ. Outer proposal from joint posterior Hessian; inner proposals
% adapted at each outer node. Exact score identities approximated by quadrature.

p=H.p;beta=theta(1:p);[sd,ds]=bd_scale(theta(p+1:end));nd=numel(sd);nq=numel(H.z);d=nd-1;
obj=.5*sum(beta.^2)/priorSD^2+.5*sum((log(sd)/2).^2);grad=[beta/priorSD^2;log(sd).*ds./(4*sd)];
pred=nan(numel(H.y),1);
for i=1:numel(H.groups)
 G=H.groups{i};K=numel(G);off=[];Y=[];N=[];Z=[];
 for k=1:K
  A=G(k);m=double(train(A.idx));n=numel(m);zz=zeros(n,1+K*d);zz(:,1)=sd(1);
  if d>=1,zz(:,1+(k-1)*d+1)=sd(2);end
  if d==2,zz(:,1+(k-1)*d+2)=sd(3)*A.x;end
  Z=[Z;zz];off=[off;A.X*beta];Y=[Y;m.*A.y];N=[N;m]; %#ok<AGROW>
 end
 [mu,prec]=bd4_mode(off,Z,Y,N);e=zeros(size(mu));e(1)=1;vv=prec\e;scale=sqrt(vv(1));z=mu(1)+scale*H.z(:)';
 lw=H.lw(:)'+log(scale)-.5*z.^2+.5*(H.z(:)').^2;ll=lw;gg=zeros(p+nd,nq);pr=cell(K,1);
 for k=1:K
  A=G(k);m=double(train(A.idx));fix=A.X*beta;off=fix+sd(1)*z;zi=zeros(numel(m),d);if d>=1,zi(:,1)=sd(2);end;if d==2,zi(:,2)=sd(3)*A.x;end
  [v,E,EZ,P]=bd4_agq(off,zi,m.*A.y,m,nq);ll=ll+v;
  gg(1:p,:)=gg(1:p,:)+A.X'*E;gg(p+1,:)=gg(p+1,:)+ds(1)*z.*sum(E,1);
  if d>=1,gg(p+2,:)=gg(p+2,:)+ds(2)*sum(EZ(:,:,1),1);end
  if d==2,gg(p+3,:)=gg(p+3,:)+ds(3)*sum(A.x.*EZ(:,:,2),1);end
  pr{k}=P;
 end
 [v,q]=bd_lse(ll,2);obj=obj-v;grad=grad-gg*q';
 for k=1:K
  A=G(k);pred(A.idx)=pr{k}*q';
 end
end
end
