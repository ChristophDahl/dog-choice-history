function [X,n,C]=a2_evidence_design(D,encoding,adjust,levels)
% Signed predictors: target-side preference and evidence-related response.
% Detection is separately measured, centred at .75 and scaled per .25.
if nargin<4,levels=["Vis";"Aud";"AudVis"];end
levels=levels(:);[ok,C]=ismember(string(D.Condition),levels);assert(all(ok));
J=double(C==(1:numel(levels)));s=double(D.Target);r=double(D.Evidence);a=double(D.Difference);
switch encoding
 case 1, F=s; labs="Target";
 case 2, F=r; labs="LogRatio";
 case 3, F=a; labs="AbsDifference";
 case 4, F=[s,r-s,a-s]; labs=["Target";"RatioDeviation";"DifferenceDeviation"];
 otherwise,error('Unknown encoding');
end
X=J;n="Bias_"+levels;
for k=1:size(F,2),X=[X,J.*F(:,k)];n=[n;labs(k)+"_"+levels];end
if adjust
 d=(D.DetectionBalanced-.75)/.25;
 X=[X,d,d.*s];n=[n;"Detection_Bias_per25pp";"Detection_Target_per25pp"];
end
end
