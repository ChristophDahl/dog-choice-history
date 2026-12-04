function [X,n,C]=a2_individual_design(D,F,lab,baitConfirmed)
lab=string(lab);ref="H_ChoiceRunOnly";if lab=="I_Static",ref="E_Target";elseif lab=="I_Immediate",ref="H2_ChoiceTarget";end
[X,n,C]=a2_stage2_design(D,F,ref);J=double(C==(1:3));
if baitConfirmed
 raw=strtrim(string(D.BaitStartingSideRaw));assert(all(ismember(raw,["Left","Right"])));first=2*double(raw=="Right")-1;
 X=[X,J.*first];n=[n;"FirstBaitSide_Vis";"FirstBaitSide_Aud";"FirstBaitSide_AudVis"];
end
r=F.ChoiceRun-D.LagChoice;u=abs(r);s=D.Target;
if ismember(lab,["I_Progress","I_RunSensProgress"]),X=[X,D.Progress,D.Progress.*s];n=[n;"ProgressBias";"ProgressSensitivity"];end
if ismember(lab,["I_RunSens","I_RunSensProgress","I_RunSensCap5"])
 if lab=="I_RunSensCap5",u=min(u,4);end
 X=[X,u.*s];n=[n;"RunLengthSensitivity"];
end
if ismember(lab,["I_ModalityRun","I_ModalityRunSens"])
 X=[X,J(:,2:3).*r];n=[n;"RunDeviation_Aud";"RunDeviation_AudVis"];
end
if lab=="I_ModalityRunSens",X=[X,J.*(u.*s)];n=[n;"RunLengthSensitivity_Vis";"RunLengthSensitivity_Aud";"RunLengthSensitivity_AudVis"];end
assert(ismember(lab,["I_Static","I_Immediate","I_Base","I_RunSens","I_RunSensCap5","I_Progress","I_RunSensProgress","I_ModalityRun","I_ModalityRunSens"]));
assert(size(X,2)==numel(n)&&all(isfinite(X(:))));
end
