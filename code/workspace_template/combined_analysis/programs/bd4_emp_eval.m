function [obj,grad,pred,R,details]=bd4_emp_eval(theta,H,train,priorSD,wantPred)
% Nested AGHQ. Outer proposal from joint posterior Hessian; inner proposals
% adapted at each outer node. Exact score identities approximated by quadrature.
if nargin<5,wantPred=false;end
p=H.p;beta=theta(1:p);[sd,ds]=bd_scale(theta(p+1:end));nd=numel(sd);nq=numel(H.z);d=nd-1;
obj=.5*sum(beta.^2)/priorSD^2+.5*sum((log(sd)/2).^2);grad=[beta/priorSD^2;log(sd).*ds./(4*sd)];
pred=nan(numel(H.y),1);R=[];details=cell(numel(H.groups),1);
for i=1:numel(H.groups)
 G=H.groups{i};K=numel(G);off=[];Y=[];N=[];Z=[];
 for k=1:K
  A=G(k);m=double(train(A.idx));n=numel(m);zz=zeros(n,1+K*d);zz(:,1)=sd(1);
  if d>=1,zz(:,1+(k-1)*d+1)=sd(2);end
  if d==2,zz(:,1+(k-1)*d+2)=sd(3)*A.x;end
  Z=[Z;zz];off=[off;A.X*beta];Y=[Y;m.*A.y];N=[N;m]; %#ok<AGROW>
 end
 [mu,prec]=bd4_mode(off,Z,Y,N);e=zeros(size(mu));e(1)=1;vv=prec\e;scale=sqrt(vv(1));z=mu(1)+scale*H.z(:)';
 lw=H.lw(:)'+log(scale)-.5*z.^2+.5*(H.z(:)').^2;ll=lw;gg=zeros(p+nd,nq);pr=cell(K,1);mom=cell(K,1);
 for k=1:K
  A=G(k);m=double(train(A.idx));fix=A.X*beta;off=fix+sd(1)*z;zi=zeros(numel(m),d);if d>=1,zi(:,1)=sd(2);end;if d==2,zi(:,2)=sd(3)*A.x;end
  if wantPred && d==2,[v,E,EZ,P,M,M2,in]=bd4_agq(off,zi,m.*A.y,m,nq);else,[v,E,EZ,P,M,M2]=bd4_agq(off,zi,m.*A.y,m,nq);end;ll=ll+v;
  gg(1:p,:)=gg(1:p,:)+A.X'*E;gg(p+1,:)=gg(p+1,:)+ds(1)*z.*sum(E,1);
  if d>=1,gg(p+2,:)=gg(p+2,:)+ds(2)*sum(EZ(:,:,1),1);end
  if d==2,gg(p+3,:)=gg(p+3,:)+ds(3)*sum(A.x.*EZ(:,:,2),1);end
  if wantPred
   pr{k}=P;mb=sd(1)*z;mb2=mb.^2;mw=zeros(1,nq);mw2=mw;
   if d>=1,mb2=mb2+2*mb.*sd(2).*M(1,:)+sd(2)^2*M2(1,:);mb=mb+sd(2)*M(1,:);end
   % Zero-bias predictions integrate the same posterior, not a refitted model.
   % For E4 reuse posterior slope nodes and weights with an alternate
   % prediction offset.
   if d==2,mw=sd(3)*M(2,:);mw2=sd(3)^2*M2(2,:);end
   eta0=A.X(:,2:8)*beta(2:8);
   if d==2,p0=zeros(numel(m),nq);for j=1:nq,p0(:,j)=bd_sig(eta0+(A.x*sd(3))*in.z2(:,j)')*in.weights(:,j);end;else,p0=bd_sig(eta0)+zeros(numel(m),nq);end
   mom{k}={mb,mb2,mw,mw2,p0};
  end
 end
 [v,q]=bd_lse(ll,2);obj=obj-v;grad=grad-gg*q';
 if nargout>=5,details{i}=struct('logMarginal',v,'mode',mu(1),'scale',scale);end
 if wantPred
  for k=1:K
   A=G(k);pred(A.idx)=pr{k}*q';m=mom{k};mb=m{1}*q';mw=m{3}*q';side=double(A.x>0);p0=m{5}*q';af=mean(side.*pred(A.idx)+(1-side).*(1-pred(A.idx)));a0=mean(side.*p0+(1-side).*(1-p0));
   R=[R;i,A.c,numel(A.idx),mb,sqrt(max(0,m{2}*q'-mb^2)),mw,sqrt(max(0,m{4}*q'-mw^2)),af,a0]; %#ok<AGROW>
  end
 end
end
end
