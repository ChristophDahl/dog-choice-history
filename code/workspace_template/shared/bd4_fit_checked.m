function [z,f,ok,g,it,D]=bd4_fit_checked(fun,start,nq,maxq,maxit)
% Fit and independently re-evaluate on a finer adaptive grid; refit if needed.
% fun(z,order) returns objective and exact-score quadrature approximation.
% A successful optimizer alone is never considered numerical validation.
if nargin<5,maxit=250;end
assert(nq>=5&&mod(nq,2)==1&&maxq>=nq+4&&mod(maxq,2)==1,'Odd quadrature orders; maxq >= nq+4');
q=nq;z=start(:);it=0;ok=false;
while true
 fine=min(maxq,q+max(4,2*floor(q/4)));if mod(fine,2)==0,fine=fine-1;end
 [z,f,opt,g,ni]=bd_opt(@(u)fun(u,q),z,maxit);it=it+ni;
 [ff,gf]=fun(z,fine);[~,gc]=fun(z,q);gd=norm(gf-gc,inf);
 ok=opt && abs(ff-f)<=1e-4 && norm(gf,inf)<=1e-3 && gd<=5e-4;
 D=struct('FitOrder',q,'CheckOrder',fine,'FineObjective',ff,'Difference',ff-f,'FineGradient',norm(gf,inf),'GradientDifference',gd,'OptimizerConverged',opt,'NumericallyAccepted',ok);
 if ok||fine==maxq,break;end
 q=fine;
end
end
