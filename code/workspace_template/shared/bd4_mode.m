function [m,H]=bd4_mode(off,Z,y,n)
% Joint posterior mode, for a proposal for the one-dimensional outer integral.
m=zeros(size(Z,2),1);[f,g,H]=ev(m);
for it=1:80
 if norm(g,inf)<1e-9,break;end
 step=H\g;alpha=1;
 for j=1:40
  a=m+alpha*step;[fa,ga,Ha]=ev(a);if isfinite(fa)&&fa>=f-1e-12,break;end;alpha=alpha/2;
 end
 if fa<f-1e-12||~isfinite(fa),error('Joint mode line search failed');end
 m=a;f=fa;g=ga;H=Ha;
end
assert(norm(g,inf)<1e-6,'Joint mode not converged');
 function [f,g,H]=ev(u)
  e=off+Z*u;p=bd_sig(e);f=sum(y.*e-n.*bd_soft(e))-.5*(u'*u);g=Z'*(y-n.*p)-u;H=eye(numel(u))+Z'*(Z.*(n.*p.*bd_sig(-e)));
 end
end
