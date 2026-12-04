function [X,n,C]=a2_sequence_design(D,model)
% Common history effects across modalities; no redundant previous-target term.
levels=["Vis";"Aud";"AudVis"];[ok,C]=ismember(string(D.Condition),levels);assert(all(ok));
J=double(C==(1:3));s=D.Target;absModel=model>=6;
if absModel,e=D.Difference;lab="AbsDifference";else,e=s;lab="Target";end
% Resets included in all likelihoods, with a common separate bias/slope.
X=[J,J.*e,D.Reset,D.Reset.*e];n=["Bias_"+levels;lab+"_"+levels;"Reset_Bias";"Reset_Sensitivity"];
if ismember(model,[1 2 5 7]),X=[X,D.LagChoice];n=[n;"PreviousChoice"];end
if ismember(model,[2 3 5 7]),X=[X,D.LagTarget];n=[n;"PreviousTarget_equiv_ChoiceCorrect"];end
if ismember(model,[4 5 7]),X=[X,D.Progress,D.Progress.*e];n=[n;"Progress_Bias_per10Trials";"Progress_Sensitivity_per10Trials"];end
assert(all(isfinite(X(:))));
end
