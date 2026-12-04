function [z,val,ok,gmax,it]=bd_opt(fun,z,maxit)
% Base MATLAB BFGS, Armijo backtracking; fun returns value and gradient.
if nargin<3,maxit=200;end
z=z(:); [val,g]=fun(z); H=eye(numel(z));
for it=1:maxit
 if norm(g,inf)<1e-5,break;end
 d=-H*g; if g'*d>=-1e-14*norm(g)^2,H=eye(numel(z));d=-g;end
 a=1; accept=false;
 for ls=1:35
  zn=z+a*d; [vn,gn]=fun(zn);
  if isfinite(vn)&&all(isfinite(gn))&&vn<=val+1e-4*a*(g'*d),accept=true;break;end
  a=a/2;
 end
 if ~accept,break;end
 s=zn-z; q=gn-g; c=s'*q;
 if c>1e-12*norm(s)*norm(q)&&c>0
  V=eye(numel(z))-s*q'/c;H=V*H*V'+s*s'/c;
 else,H=eye(numel(z));end
 z=zn;val=vn;g=gn;
end
gmax=norm(g,inf);ok=gmax<1e-4;
end
