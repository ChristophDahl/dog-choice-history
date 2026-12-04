function run_a2_extended(workspace,allowProvisional,baitConfirmed,nq,maxq)
% Stage 1 exploratory evidence + multi-trial history. No original files changed.
root=fileparts(mfilename('fullpath'));
if nargin<1||isempty(workspace),workspace=fullfile(root,'outputs','recompute','all');end
if nargin<2||isempty(allowProvisional),allowProvisional=false;end
if nargin<3||isempty(baitConfirmed),baitConfirmed=false;end
if nargin<4||isempty(nq),nq=9;end
if nargin<5||isempty(maxq),maxq=33;end
assert(allowProvisional==true,'Explicitly opt in to provisional recorded chronology: run_a2_extended([],true,false). Session boundaries not verified.');
addpath(fullfile(workspace,'shared'),fullfile(workspace,'combined_analysis','programs'));
run_a2_extended_checks;
[D,A]=a2_extended_sequence_data(workspace); F=a2_extended_history_features(D);
labels=["E_Target";"E_Ratio";"E_Absolute";"E_Accumulation";"E_Fraction";"E_Combined";"H1_Choice";"H2_ChoiceTarget";"H_Lags3";"H_Runs";"H_ChoiceDecay30";"H_ChoiceDecay60";"H_ChoiceDecay85";"H_DualDecay30";"H_DualDecay60";"H_DualDecay85";"E_Ratio_H2";"E_Absolute_H2";"E_Accumulation_H2"];
if baitConfirmed,labels=[labels;"Bait_H2"];end
cutoffs=[30 10 20];config=struct('version',1,'D',D,'F',F,'labels',labels,'nq',nq,'maxq',maxq,'cutoffs',cutoffs,'baitConfirmed',baitConfirmed);
parent=fullfile(workspace,'results','extended_exploratory_v1');if ~exist(parent,'dir'),mkdir(parent);end
stem=sprintf('dogs%d_trials%d_q%d_%d_bait%d',numel(unique(D.Dog)),height(D),nq,maxq,baitConfirmed);out=fullfile(parent,stem);suffix=0;
while exist(out,'dir')
 cp=fullfile(out,'checkpoint.mat');if isfile(cp),z=load(cp,'config');if isequaln(z.config,config),break;end,end
 suffix=suffix+1;out=fullfile(parent,sprintf('%s_%d',stem,suffix));
end
if ~exist(out,'dir'),mkdir(out);end;cp=fullfile(out,'checkpoint.mat');
if isfile(cp),z=load(cp,'S');S=z.S;else,S=cell(numel(labels),3);end
writetable(A,fullfile(out,'01_cell_audit.csv'));
T=D(:,{'Dog','Condition','Trial','SourceTrial','Y','Target','Correct','LagEligible','LagChoice','LagTarget','LagCorrect','BaitStartingSideRaw'});
T.ChoiceRun=F.ChoiceRun;T.TargetRun=F.TargetRun;T.ChoiceLag2=F.ChoiceLag(:,2);T.ChoiceLag3=F.ChoiceLag(:,3);T.TargetLag2=F.TargetLag(:,2);T.TargetLag3=F.TargetLag(:,3);T.ChoiceTrace60=F.Choice(:,2);T.TargetTrace60=F.Target(:,2);T.WinTrace60=F.Win(:,2);T.LossTrace60=F.Loss(:,2);T.Repeat=double(2*D.Y-1==D.LagChoice);T.TargetSwitch=double(D.Target~=D.LagTarget);T.Repeat(~D.LagEligible)=nan;T.TargetSwitch(~D.LagEligible)=nan;
writetable(T,fullfile(out,'01_history_features.csv'));
DG=table;CF=table;P=table;RF=table;DESC=table;
for c=["Vis","Aud","AudVis","All"]
 for kind=["Choice","Target"]
  if kind=="Choice",r=F.ChoiceRun;else,r=F.TargetRun;end
  for len=1:4
   if len==4,idx=abs(r)>=4;else,idx=abs(r)==len;end
   idx=idx&D.LagEligible&(D.Condition==c|c=="All");
   for sw=0:1
    j=idx&(T.TargetSwitch==sw); if ~any(j),continue;end
    stay=(2*D.Y(j)-1)==sign(r(j));
    DESC=[DESC;table(c,kind,len,sw,sum(j),numel(unique(D.Dog(j))),mean(stay),'VariableNames',{'Modality','RunType','RunLength_4Means4Plus','TargetSwitch','Trials','Dogs','FractionFollowingRun'})]; %#ok<AGROW>
   end
  end
 end
end
writetable(DESC,fullfile(out,'01_run_descriptives.csv'));
for m=1:numel(labels)
 lab=labels(m);[X,n,C]=a2_extended_design(D,F,lab);
 for k=1:3
  cutoff=cutoffs(k);tr=D.Trial<=cutoff;te=D.Trial>cutoff&D.Trial<=cutoff+10&D.LagEligible;
  if isempty(S{m,k})||~S{m,k}.Accepted
   S{m,k}=fitone(D,X,C,tr,nq,maxq,k==1);
   tmp=fullfile(out,'checkpoint_tmp.mat');save(tmp,'S','config','-v7');[ok,msg]=movefile(tmp,cp,'f');assert(ok,'%s',msg);
  end
  R=S{m,k};fprintf('%s cutoff %d accepted=%d boundary=%d (%s)\n',char(lab),cutoff,R.Accepted,R.Boundary,char(R.Message));
  DG=[DG;table(lab,cutoff,sum(tr),sum(te),rank(X(tr,:)),size(X,2),R.Accepted,R.Boundary,R.Objective,R.FineGradient,R.Difference,R.GradientDifference,R.CheckOrder,R.Message,'VariableNames',{'Model','TrainingThroughTrial','TrainingN','TestN','DesignRank','DesignColumns','Accepted','Boundary','Objective','FineGradient','FineObjectiveDifference','GradientDifference','CheckOrder','Message'})]; %#ok<AGROW>
  if k==1
   v=R.Values;if ~R.Accepted,v(:)=nan;end;names=[n;"SD_dog";"SD_dog_modality"];CF=[CF;table(repmat(lab,numel(v),1),names,v,'VariableNames',{'Model','Parameter','Estimate'})]; %#ok<AGROW>
   if ~isempty(R.Ref),Z=R.Ref;Z.Model=repmat(lab,height(Z),1);RF=[RF;Z];end %#ok<AGROW>
  else
   Z=D(te,{'Dog','Condition','Trial','SourceTrial','Y','Target','LagChoice','LagTarget','LagCorrect'});Z.Model=repmat(lab,height(Z),1);Z.TrainingThroughTrial=repmat(cutoff,height(Z),1);Z.PredictedLeft=R.Pred(te);if ~R.Accepted,Z.PredictedLeft(:)=nan;end
   p=max(1e-12,min(1-1e-12,Z.PredictedLeft));Z.LogLoss=-Z.Y.*log(p)-(1-Z.Y).*log1p(-p);Z.LogLoss(~isfinite(Z.PredictedLeft))=nan;P=[P;Z]; %#ok<AGROW>
  end
 end
end
writetable(DG,fullfile(out,'02_diagnostics.csv'));writetable(CF,fullfile(out,'02_coefficients.csv'));if ~isempty(RF),writetable(RF,fullfile(out,'02_reference.csv'));end
writetable(P,fullfile(out,'03_cv_predictions.csv'));
[CS,Delta]=a2_extended_scores(P,labels,5000);writetable(CS,fullfile(out,'03_cv_summary.csv'));writetable(Delta,fullfile(out,'03_paired_score_differences.csv'));
fid=fopen(fullfile(out,'README_results.txt'),'w');assert(fid>=0);fprintf(fid,['Exploratory Stage 1. Recorded chronology provisional; no histories across invalid choices or dog-modality boundaries. Session boundaries not independently available. Correctness is a reward proxy only. Decays fixed at 0.3, 0.6, 0.85; all alternatives reported, not confirmatory inference after selection. Common known-dog chronological one-step score (prefixes 1-10,1-20); predictions conditional on observed earlier responses, no full sequence forecast. Score intervals resample existing dog scores, not refits. No parameter bootstrap in this screening stage. Bait meaning explicitly confirmed by caller: %d.\n'],baitConfirmed);fclose(fid);
fprintf('Extended results: %s\n',out);
end
function R=fitone(D,X,C,tr,nq,maxq,ref)
p=size(X,2);R=struct('Values',nan(p+2,1),'Pred',nan(height(D),1),'Accepted',false,'Boundary',false,'Objective',nan,'FineGradient',nan,'Difference',nan,'GradientDifference',nan,'CheckOrder',nan,'Message',"",'Ref',table);
try
 H=bd_emp_prepare(D,X,C,3,nq);[z,f,ok,~,~,Q,Hf]=bd4_emp_fit(H,tr,5,[],maxq);s=bd_scale(z(p+1:end));R.Values=[z(1:p);s];R.Boundary=any(s<=.026|s>=5.99);R.Objective=f;R.FineGradient=Q.FineGradient;R.Difference=Q.Difference;R.GradientDifference=Q.GradientDifference;R.CheckOrder=Q.CheckOrder;
 if ref,R.Ref=bd4_emp_reference(z,Hf,tr,5);ok=ok&&all(R.Ref.Passed);else,[v,g,R.Pred]=bdq_predict(z,Hf,tr,5);[v0,g0]=bd4_emp_eval(z,Hf,tr,5,false);ok=ok&&abs(v-v0)<1e-8&&max(abs(g-g0))<1e-8&&all(isfinite(R.Pred));
  % Masking test: with design frozen, changing held-out outcomes must not
  % affect training likelihood or predictions. (Actual lagged test inputs
  % may legitimately depend on already observed earlier test choices.)
  U=D;U.Y(~tr)=1-U.Y(~tr);Htest=bd_emp_prepare(U,X,C,3,Q.CheckOrder);[v1,g1,p1]=bdq_predict(z,Htest,tr,5);
  ok=ok&&abs(v-v1)<1e-8&&max(abs(g-g1))<1e-8&&max(abs(R.Pred-p1))<1e-8;
 end
 R.Accepted=ok&&all(isfinite(R.Values));if R.Accepted,R.Message="OK";else,R.Message="Numerical validation failed";end
catch ME,R.Message=string(ME.message);end
end
