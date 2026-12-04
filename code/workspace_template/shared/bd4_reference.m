function [v,tail]=bd4_reference(off,Z,y,n)
% Independent MATLAB adaptive integration (not GH). Shift and scale using
% posterior mode solely for numerical conditioning. Verify domain extension.
d=size(Z,2);if d==0,v=sum(y.*off-n.*bd_soft(off));tail=0;return;end
assert(d<=2,'Reference integration supports one or two dimensions');
[m,H]=bd4_mode(off,Z,y,n);A=chol(H)\eye(d);peak=lk(m);lj=sum(log(diag(A)))-d/2*log(2*pi);
if d==1
 f=@(x)arrayfun(@(a) exp(lk(m+A*a)-peak),x);
 I=integral(f,-12,12,'RelTol',1e-9,'AbsTol',1e-11);J=integral(f,-18,18,'RelTol',1e-9,'AbsTol',1e-11);
else
 f=@(x,z)arrayfun(@(a,b) exp(lk(m+A*[a;b])-peak),x,z);
 I=integral2(f,-12,12,-12,12,'Method','iterated','RelTol',1e-8,'AbsTol',1e-10);J=integral2(f,-18,18,-18,18,'Method','iterated','RelTol',1e-8,'AbsTol',1e-10);
end
v=peak+lj+log(J);tail=abs(log(I)-log(J));
 function q=lk(z),eta=off+Z*z;q=sum(y.*eta-n.*bd_soft(eta))-.5*(z'*z);end
end
