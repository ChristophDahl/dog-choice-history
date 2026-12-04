function [X,n,C]=a2_extended_design(D,F,label)
% Shared hierarchical intercepts and modality-specific evidence slopes.
% Chronological models use a common reset intercept/sensitivity.
levels=["Vis";"Aud";"AudVis"];[ok,C]=ismember(string(D.Condition),levels);assert(all(ok));
J=double(C==(1:3));s=D.Target; e=s; eName="Target";
if ismember(label,["E_Ratio","E_Ratio_H2"]),e=D.Evidence;eName="Ratio";end
if ismember(label,["E_Absolute","E_Absolute_H2"]),e=D.Difference;eName="Absolute";end
if ismember(label,["E_Accumulation","E_Accumulation_H2"]),e=D.Difference./sqrt(D.Large+D.Small);eName="Accumulation";end
if label=="E_Fraction",e=D.Difference./(D.Large+D.Small);eName="Fraction";end
X=[J,J.*e,D.Reset,D.Reset.*e];n=["Bias_"+levels;eName+"_"+levels;"Reset_Bias";"Reset_Sensitivity"];
if label=="E_Combined"
 X=[X,J.*(D.Evidence-s),J.*(D.Difference-s)];n=[n;"RatioDeviation_"+levels;"AbsoluteDeviation_"+levels];
end
if ismember(label,["H1_Choice","H2_ChoiceTarget","H_Lags3","H_Runs","Bait_H2","E_Ratio_H2","E_Absolute_H2","E_Accumulation_H2"])
 X=[X,D.LagChoice];n=[n;"PreviousChoice"];
end
if ismember(label,["H2_ChoiceTarget","H_Lags3","H_Runs","Bait_H2","E_Ratio_H2","E_Absolute_H2","E_Accumulation_H2"])
 X=[X,D.LagTarget];n=[n;"PreviousTarget_equiv_ChoiceCorrect"];
end
if label=="H_Lags3"
 % zero padding + common availability controls for deeper lags
 X=[X,F.ChoiceLag(:,2:3),F.TargetLag(:,2:3),F.Available(:,2:3)];
 n=[n;"ChoiceLag2";"ChoiceLag3";"TargetLag2";"TargetLag3";"Lag2Available";"Lag3Available"];
end
if label=="H_Runs"
 X=[X,F.ChoiceRun-D.LagChoice,F.TargetRun-D.LagTarget];
 n=[n;"AdditionalChoiceRun";"AdditionalTargetRun"];
end
for k=1:numel(F.Decays)
 tag=string(round(F.Decays(k)*100));
 if label=="H_ChoiceDecay"+tag
  X=[X,F.Choice(:,k)];n=[n;"ChoiceTrace"];
 elseif label=="H_DualDecay"+tag
  X=[X,F.Choice(:,k),F.Target(:,k)];n=[n;"ChoiceTrace";"TargetTrace_equiv_CorrectnessWeightedChoice"];
 end
end
if label=="Bait_H2"
 % Only enabled by driver after explicit confirmation of the field meaning.
 raw=strtrim(string(D.BaitStartingSideRaw));assert(all(ismember(raw,["Left","Right"])));
 first=2*double(raw=="Right")-1; % experimenter right = dog left
 X=[X,J.*first]; % main starting-side association only
 n=[n;"FirstBaitSide_"+levels];
 % first-is-target modulates sensitivity; signed product is exactly first,
 % therefore cannot also estimate this interaction independently.
end
assert(size(X,2)==numel(n)&&all(isfinite(X(:))));
end
