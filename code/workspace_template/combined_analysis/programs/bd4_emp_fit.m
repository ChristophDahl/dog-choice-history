function [z,f,ok,g,it,D,Hfit]=bd4_emp_fit(H,train,priorSD,start,maxq)
nd=1+(H.model>=3)+(H.model>=4);p=H.p;nq=numel(H.z);
if nargin<4||isempty(start),start=[zeros(p,1);repmat(log((.8-.025)/(6-.8)),nd,1)];end
if nargin<5,maxq=33;end
[z,f,ok,g,it,D]=bd4_fit_checked(@evalat,start,nq,maxq,250);Hfit=H;[Hfit.z,Hfit.lw]=bd_gh(D.CheckOrder);
 function [v,s]=evalat(u,q)
  h=H;[h.z,h.lw]=bd_gh(q);[v,s]=bd4_emp_eval(u,h,train,priorSD,false);
 end
end
