function [X,n,C]=bdq_design(D,m,levels)
% Reference magnitude is 2:1, so slopes have identical units across encodings.
if nargin<3,levels=["Vis";"Aud";"AudVis"];end
levels=levels(:);[ok,C]=ismember(string(D.Condition),levels);assert(all(ok),'Unknown modality');
x=double(D.Evidence);a=abs(x);if m==5,x=3*tanh(log(2)*x/2);elseif m==6,x=sign(x);end
J=double(C==(2:numel(levels)));X=[ones(height(D),1),x];n=["B_"+levels(1);"W_"+levels(1)];
if any(m==[1 3 4 5 6 7]),X=[X,J.*x];n=[n;"W_"+levels(2:end)+"_minus_"+levels(1)];end
if any(m==[2 3 4 5 6 7]),X=[X,J];n=[n;"B_"+levels(2:end)+"_minus_"+levels(1)];end
if m==4,X=[X,a-1];n=[n;"B_absEvidence_centered"];end
end
