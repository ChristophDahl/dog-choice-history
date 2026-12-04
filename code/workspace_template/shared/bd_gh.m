function [x,lw]=bd_gh(n)
% Standard normal quadrature using Golub-Welsch.
[V,D]=eig(diag(sqrt(1:n-1),1)+diag(sqrt(1:n-1),-1));
[x,i]=sort(diag(D));lw=log(V(1,i)'.^2);x=x(:);
end
