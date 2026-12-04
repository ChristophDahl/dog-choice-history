function [v,p]=bd_lse(a,dim)
m=max(a,[],dim);q=exp(a-m);s=sum(q,dim);v=m+log(s);p=q./s;
end
