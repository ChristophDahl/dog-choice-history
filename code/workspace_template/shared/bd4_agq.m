function [v,E,EZ,Pr,M,M2,info]=bd4_agq(off,Z,Y,N,nq)
% Adaptive normal-prior integration, d=0,1,2; columns are independent integrals.
% Y and N are success counts and totals (broadcast over columns). Z includes SD.
% Returned score moments are expectations of exact complete-data scores.
B=size(off,2); d=size(Z,2); Y=Y+zeros(size(off)); N=N+zeros(size(off));
if d==0
 Pr=bd_sig(off);E=Y-N.*Pr;v=sum(Y.*off-N.*bd_soft(off),1);EZ=zeros(size(off,1),B,0);M=zeros(0,B);M2=M;info=[];return
end
assert(d<=2,'bd4_agq supports up to two random effects');
m=zeros(d,B); [val,g,h11,h12,h22]=kernel(m);
for it=1:80
 if max(abs(g(:)))<1e-9,break;end
 if d==1, step=g./h11;else,detH=h11.*h22-h12.^2;step=[(h22.*g(1,:)-h12.*g(2,:))./detH;(h11.*g(2,:)-h12.*g(1,:))./detH];end
 active=max(abs(g),[],1)>1e-9; step(:,~active)=0; alpha=ones(1,B);
 for ls=1:40
  cand=m+step.*alpha; [vv,gg,j11,j12,j22]=kernel(cand);
  bad=active & (vv<val-1e-12 | ~isfinite(vv)); if ~any(bad),break;end
  alpha(bad)=alpha(bad)/2;
 end
 if any(bad),error('Adaptive mode line search failed');end
 m=cand;val=vv;g=gg;h11=j11;h12=j12;h22=j22;
end
if max(abs(g(:)))>1e-6,error('Adaptive mode failed to converge');end
% Upper Cholesky inverse A: A*A'' = inverse posterior precision.
a11=1./sqrt(h11);a12=zeros(1,B);a22=ones(1,B);
[z,lw]=bd_gh(nq);
if d==1,q1=z;q2=zeros(size(z));logw=lw;else
 [q1,q2]=ndgrid(z,z);[l1,l2]=ndgrid(lw,lw);q1=q1(:);q2=q2(:);logw=l1(:)+l2(:);
 schur=h22-h12.^2./h11;a22=1./sqrt(schur);a12=-h12./h11.*a22;
end
z1=m(1,:)+q1*a11+q2*a12;z2=zeros(size(z1));if d==2,z2=m(2,:)+q2*a22;end
K=numel(q1); eta=reshape(off,size(off,1),1,B)+reshape(Z(:,1),[],1,1).*reshape(z1,1,K,B);
if d==2,eta=eta+reshape(Z(:,2),[],1,1).*reshape(z2,1,K,B);end
P=bd_sig(eta);ell=reshape(sum(reshape(Y,[],1,B).*eta-reshape(N,[],1,B).*bd_soft(eta),1),K,B);
logJ=log(a11)+log(a22);logterm=ell-.5*(z1.^2+z2.^2)+.5*(q1.^2+q2.^2)+logw+logJ;
[v,q]=bd_lse(logterm,1);M=sum(q.*z1,1);M2=sum(q.*z1.^2,1);
if d==2,M=[M;sum(q.*z2,1)];M2=[M2;sum(q.*z2.^2,1)];end
Pr=reshape(sum(P.*reshape(q,1,K,B),2),size(off));E=Y-N.*Pr;res=reshape(Y,[],1,B)-reshape(N,[],1,B).*P;
EZ=zeros(size(off,1),B,d);EZ(:,:,1)=reshape(sum(res.*reshape(q.*z1,1,K,B),2),size(off));
if d==2,EZ(:,:,2)=reshape(sum(res.*reshape(q.*z2,1,K,B),2),size(off));end
if nargout>=7,info=struct('mode',m,'a11',a11,'a12',a12,'a22',a22,'peak',val,'gradient',max(abs(g),[],1),'z2',z2,'weights',q);end
 function [f,g,h11,h12,h22]=kernel(u)
  a=off+Z*u;p=bd_sig(a);r=Y-N.*p;v0=N.*p.*bd_sig(-a);f=sum(Y.*a-N.*bd_soft(a),1)-.5*sum(u.^2,1);g=Z'*r-u;h11=1+(Z(:,1).^2)'*v0;h12=zeros(1,B);h22=ones(1,B);
  if d==2,h12=(Z(:,1).*Z(:,2))'*v0;h22=1+(Z(:,2).^2)'*v0;end
 end
end
