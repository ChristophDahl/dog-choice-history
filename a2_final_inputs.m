function [D,P,CF,RQ,RM,SC,SP,MP,MM,paths]=a2_final_inputs(root,evidenceDir,modalityDir,sequenceDir)
% Refuse stale/ambiguous snapshots. Pass explicit evidence result directory if needed.
evidenceDir=locate(evidenceDir,fullfile(root,'results','evidence_v2'));
qdir=locate(modalityDir,fullfile(root,'combined_analysis','results_quantity_modality'));
seqdir=locate(sequenceDir,fullfile(root,'results','sequential_v1'));
paths={evidenceDir,qdir,seqdir};
read=@(p)readtable(p,'TextType','string');D=read(fullfile(evidenceDir,'01_trials.csv'));P=read(fullfile(evidenceDir,'04_cv_predictions.csv'));CF=read(fullfile(evidenceDir,'02_coefficients.csv'));
Q=read(fullfile(root,'data','analysis','quantity_trials_enriched.csv'));
D.Dog=string(D.Dog);D.Condition=string(D.Condition);D.Comparison=string(D.Comparison);Q.Dog=string(Q.Dog);Q.Condition=string(Q.Condition);Q.Comparison=string(Q.Comparison);
cols={'Dog','Condition','SourceTrial','Fold','Y','Target','Evidence','Difference','Small','Large','Comparison','Correct'};keys={'Dog','SourceTrial'};D=sortrows(D,keys);Q=sortrows(Q,keys);assert(height(D)==height(Q)&&height(unique(D(:,keys)))==height(D),'Trial count or key mismatch');
assertmatch(D,Q,cols);
assert(all(ismember(D.Target,[-1 1]))&&all(ismember(D.Y,[0 1]))&&all(D.Correct==double(D.Y==(D.Target==1))));assert(all(abs(D.Evidence-log2(D.LeftQuantity./D.RightQuantity))<1e-10)&&all(D.Difference==D.Target.*(D.Large-D.Small)));
E=read(fullfile(evidenceDir,'02_diagnostics.csv'));assert(height(E)==4*(numel(unique(D.Fold))+1)&&all(E.Accepted==1),'Evidence fits not all accepted');
P.Dog=string(P.Dog);P.Condition=string(P.Condition);P.Model=string(P.Model);CF.Model=string(CF.Model);CF.Parameter=string(CF.Parameter);
models=["Target";"LogRatio";"AbsDifference";"Combined"];
assert(isequal(sort(unique(P.Model)),sort(models))&&height(P)==4*height(D),'Unexpected CV models or trial counts');
for m=models'
 Z=sortrows(P(P.Model==m,:),keys);assertmatch(Z,D,{'Dog','Condition','SourceTrial','Fold','Y'});assert(all(isfinite(Z.PredictedLeft)&Z.PredictedLeft>=0&Z.PredictedLeft<=1&isfinite(Z.LogLoss)));p=max(1e-12,min(1-1e-12,Z.PredictedLeft));assert(max(abs(Z.LogLoss+Z.Y.*log(p)+(1-Z.Y).*log1p(-p)))<1e-7,'Log-loss mismatch');
end
DG=read(fullfile(qdir,'02_full_diagnostics.csv'));MG=read(fullfile(qdir,'05_matched_diagnostics.csv'));assert(height(DG)==8&&height(MG)==4&&all(DG.Accepted==1)&&all(MG.Accepted==1),'Modality full fits not accepted');Q=read(fullfile(qdir,'01_trials.csv'));Q.Dog=string(Q.Dog);Q.Condition=string(Q.Condition);Q=sortrows(Q,keys);assertmatch(Q,D,{'Dog','Condition','SourceTrial','Y','Target','Evidence','Fold'});
RQ=read(fullfile(qdir,'02_coefficients.csv'));RM=read(fullfile(qdir,'05_matched_coefficients.csv'));RQ.Model=string(RQ.Model);RQ.Parameter=string(RQ.Parameter);RM.Model=string(RM.Model);RM.Parameter=string(RM.Parameter);assert(all(RQ.Accepted==1)&&all(RM.Accepted==1),'Reference modality fits not accepted');
MGCV=read(fullfile(qdir,'04_cv_diagnostics.csv'));assert(height(MGCV)==28&&all(MGCV.Accepted==1),'Modality CV fits not accepted');
MM=read(fullfile(qdir,'05_matched_membership.csv'));MM.Dog=string(MM.Dog);MM.Cohort=string(MM.Cohort);
MP=read(fullfile(qdir,'04_cv_predictions.csv'));MP.Model=string(MP.Model);assert(numel(unique(MP.Model))==7&&height(MP)==7*height(D),'Unexpected modality prediction count');
for m=unique(MP.Model)'
 Z=sortrows(MP(MP.Model==m,:),keys);assertmatch(Z,D,{'Dog','Condition','SourceTrial','Fold','Y'});checkloss(Z);
end
[DS,~]=a2_sequence_data(root);DS=sortrows(DS,keys);assertmatch(DS,D,[cols,{'Trial','PreviousY','PreviousCorrect','PreviousTarget','PreviousTrial'}]);
QS=sortrows(read(fullfile(seqdir,'01_trials.csv')),keys);lag={'LagEligible','LagChoice','LagTarget','LagCorrect','Progress','Reset'};assertmatch(QS,DS,[cols,{'Trial'},lag]);
for k=1:numel(lag),D.(lag{k})=DS.(lag{k});end
SC=read(fullfile(seqdir,'02_coefficients.csv'));SC.Model=string(SC.Model);SC.Parameter=string(SC.Parameter);
SG=read(fullfile(seqdir,'02_diagnostics.csv'));assert(height(SG)==24&&all(SG.Accepted==1),'Sequential fits not accepted');
SP=read(fullfile(seqdir,'03_cv_predictions.csv'));SP.Model=string(SP.Model);assert(numel(unique(SP.Model))==8,'Unexpected sequence models');
I=D.LagEligible&D.Trial>10;U=D(I,:);assert(height(SP)==8*height(U),'Unexpected sequential prediction count');
for m=unique(SP.Model)'
 Z=sortrows(SP(SP.Model==m,:),keys);assertmatch(Z,U,{'Dog','Condition','SourceTrial','Trial','Y','Target','LagChoice','LagTarget','LagCorrect'});assert(all(Z.TrainingThroughTrial==10+10*(Z.Trial>20)),'Wrong chronology cutoffs');checkloss(Z);
end
end
function p=locate(p,parent)
if isempty(p),a=dir(fullfile(parent,'*','02_coefficients.csv'));assert(numel(a)==1,'Missing or ambiguous results in %s; pass explicit directory',parent);p=a(1).folder;end
end
function checkloss(Z)
assert(all(isfinite(Z.PredictedLeft)&Z.PredictedLeft>=0&Z.PredictedLeft<=1&isfinite(Z.LogLoss)));p=max(1e-12,min(1-1e-12,Z.PredictedLeft));assert(max(abs(Z.LogLoss+Z.Y.*log(p)+(1-Z.Y).*log1p(-p)))<1e-7,'Log-loss mismatch');
end
function assertmatch(A,B,cols)
assert(height(A)==height(B),'Snapshot row counts differ');for k=1:numel(cols),n=cols{k};a=A.(n);b=B.(n);if (isnumeric(a)||islogical(a))&&(isnumeric(b)||islogical(b)),a=double(a);b=double(b);ok=all(abs(a-b)<1e-10|(isnan(a)&isnan(b)));else,ok=isequal(string(a),string(b));end;assert(ok,'Snapshot mismatch: %s',n);end
end
