function [X,n,C]=a2_stage2_design(D,F,label)
label=string(label);
if ismember(label,["E_Target","H1_Choice","H2_ChoiceTarget","H_Runs","H_DualDecay60"])
 [X,n,C]=a2_extended_design(D,F,label);return
end
if startsWith(label,"H_Outcome")
 [X,n,C]=a2_extended_design(D,F,"E_Target");a=sscanf(char(label),'H_Outcome%d_%d');assert(numel(a)==2);[ok,k]=ismember(a'/100,F.Decays);assert(all(ok));
 X=[X,F.Win(:,k(1)),F.Loss(:,k(2))];n=[n;"CorrectChoiceTrace";"IncorrectChoiceTrace"];
elseif startsWith(label,"H_Run")||ismember(label,["H_ChoiceRunOnly","H_TargetRunOnly"])
 [X,n,C]=a2_extended_design(D,F,"H2_ChoiceTarget");
 r=F.ChoiceRun;s=F.TargetRun;
 if label=="H_RunCap3",r=sign(r).*min(abs(r),3);end
 if label=="H_RunCap5",r=sign(r).*min(abs(r),5);end
 if label=="H_RunLog",r=sign(r).*log(max(1,abs(r)));end
 if label~="H_TargetRunOnly"
  if label~="H_RunLog",r=r-D.LagChoice;end
  X=[X,r];n=[n;"AdditionalChoiceRun"];
 end
 if label~="H_ChoiceRunOnly",X=[X,s-D.LagTarget];n=[n;"AdditionalTargetRun"];end
else
 [X,n,C]=a2_extended_design(D,F,"H_Runs");r=F.ChoiceRun-D.LagChoice;
 switch label
 case "M_Age",g=D.AgeZ;tag="AgeZ";
 case "M_Sex",g=D.Male;tag="Male";
 case "M_Head",g=[D.Brachy,D.Dolicho];tag=["Brachy";"Dolicho"];
 case "M_BrachyAV",g=D.Brachy.*double(C==3);tag="BrachyAV";
 case "M_FCI",g=double(D.FCI==[3 5 9]);tag=["FCI3";"FCI5";"FCI9"];
 case "Bait_Runs"
  raw=strtrim(string(D.BaitStartingSideRaw));assert(all(ismember(raw,["Left","Right"])));first=2*double(raw=="Right")-1;
  X=[X,double(C==(1:3)).*first];n=[n;"FirstBaitSide_Vis";"FirstBaitSide_Aud";"FirstBaitSide_AudVis"];return
 otherwise,error('Unknown Stage 2 model %s',char(label));
 end
 X=[X,g,g.*D.Target,g.*r];n=[n;tag+"_SignedBias";tag+"_Sensitivity";tag+"_ChoiceRun"];
end
assert(size(X,2)==numel(n)&&all(isfinite(X(:))));
end
