function run_quantity_modality(B,trialFile,nq,maxq)
% Quantity-only analysis; R2020a/base MATLAB; V4 shared dependencies.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));addpath(fullfile(root,'shared'));
if nargin<1||isempty(B),B=0;end
if nargin<2||isempty(trialFile),trialFile=fullfile(root,'data','derived','quantity_standardized_v4.csv');end
if nargin<3||isempty(nq),nq=9;end
if nargin<4||isempty(maxq),maxq=33;end
assert(isscalar(B)&&B>=0&&B==floor(B),'Invalid bootstrap count');
D=readtable(trialFile,'TextType','string','PreserveVariableNames',true);D=D(string(D.Task)=="quantity",:);D.Dog=string(D.Dog);D.Condition=string(D.Condition);
levels=["Vis";"Aud";"AudVis"];
assert(~isempty(D)&&all(ismember(D.Condition,levels))&&all(ismember(D.Y,[0 1]))&&all(ismember(D.Target,[-1 1]))&&all(isfinite(D.Evidence))&&all(sign(D.Evidence)==D.Target),'Invalid quantity trial coding');
assert(all(~ismissing(D.Dog))&&all(strlength(D.Dog)>0)&&height(unique(D(:,{'Dog','SourceTrial'})))==height(D),'Invalid dog or duplicate trial');
assert(all(ismember(D.Fold,1:max(D.Fold)))&&numel(unique(D.Fold))>=2,'Invalid CV folds');
[dogs,~,di]=unique(D.Dog);[~,C]=ismember(D.Condition,levels);N=numel(dogs);counts=accumarray([di C],1,[N 3]);assert(all(sum(counts,1)>0),'Missing modality');
parent=fullfile(root,'combined_analysis','results_quantity_modality');if ~exist(parent,'dir'),mkdir(parent);end
config=struct('version',1,'D',D,'nq',nq,'maxq',maxq);stem=sprintf('dogs%d_trials%d_q%d_%d',N,height(D),nq,maxq);out=fullfile(parent,stem);suffix=0;
while exist(out,'dir')
 cp=fullfile(out,'checkpoint.mat');if exist(cp,'file')==2,old=load(cp,'config');if isequaln(old.config,config),break;end,end
 suffix=suffix+1;out=fullfile(parent,sprintf('%s_%d',stem,suffix));
end
if ~exist(out,'dir'),mkdir(out);end
cp=fullfile(out,'checkpoint.mat');if exist(cp,'file')==2,a=load(cp,'S');S=a.S;else,S=struct('fits',{{}},'cv',{{}},'paired',{{}},'boot',{{}});end
labels=["Q0_constant";"Q1_modality_sensitivity";"Q2_modality_bias";"Q3_both";"Q4_strength_bias";"Q5_fractional_evidence";"Q6_target_only";"Q7_random_sensitivity"];
P=array2table(counts,'VariableNames',cellstr(levels));P=addvars(P,dogs,'Before',1,'NewVariableNames','Dog');writetable(P,fullfile(out,'01_participation.csv'));
O=double(counts>0)'*double(counts>0);writetable(array2table(O,'VariableNames',cellstr(levels),'RowNames',cellstr(levels)),fullfile(out,'01_overlap.csv'),'WriteRowNames',true);
writetable(D,fullfile(out,'01_trials.csv'));writetable(describe(D,levels,false),fullfile(out,'01_modality_counts.csv'));writetable(describe(D,levels,true),fullfile(out,'01_dog_modality_counts.csv'));
for m=0:7
 if numel(S.fits)<m+1||isempty(S.fits{m+1})||~S.fits{m+1}.Accepted
  % Q7 is the expensive random slope robustness fit; finer-grid check, no nested independent reference.
  S.fits{m+1}=fitone(D,m,levels,true(height(D),1),nq,maxq,m~=7,false);savecp(cp,config,S);
 end
 r=S.fits{m+1};fprintf('%s full accepted=%d boundary=%d\n',char(labels(m+1)),r.Accepted,r.Boundary);
end
folds=unique(D.Fold);F=numel(folds);
% Same folds as V4; prediction is of new trials for known dogs/contexts.
for m=0:6
 for f=1:F
  k=m*F+f;if numel(S.cv)>=k&&~isempty(S.cv{k})&&S.cv{k}.Accepted,continue;end
  tr=D.Fold~=folds(f);A=unique(D(tr,{'Dog','Condition'}));T=unique(D(~tr,{'Dog','Condition'}));assert(all(ismember(T,A)),'A held-out dog/modality lacks training data');
  r=fitone(D,m,levels,tr,nq,maxq,false,true);r.Fold=folds(f);r.Model=m;S.cv{k}=r;savecp(cp,config,S);fprintf('%s fold %d accepted=%d\n',char(labels(m+1)),folds(f),r.Accepted);
 end
end
% Pairwise common cohorts and complete-three-modality cohort, never impute missing data.
sets={ [1 2],[1 3],[2 3],[1 2 3] };plabs=["Matched_Vis_Aud";"Matched_Vis_AudVis";"Matched_Aud_AudVis";"Complete_three"];
for k=1:4
 if numel(S.paired)>=k&&~isempty(S.paired{k})&&S.paired{k}.Accepted,continue;end
 ids=find(all(counts(:,sets{k})>0,2));T=D(ismember(di,ids)&ismember(C,sets{k}),:);lev=levels(sets{k});
 if numel(ids)<2,r=emptyfit(T,3,lev);r.Message="Fewer than two matched dogs";else,r=fitone(T,3,lev,true(height(T),1),nq,maxq,true,false);end
 r.Cohort=plabs(k);r.Dogs=dogs(ids);r.Levels=lev;S.paired{k}=r;savecp(cp,config,S);fprintf('%s dogs=%d accepted=%d\n',char(plabs(k)),numel(ids),r.Accepted);
end
export(S,D,labels,levels,out,B);
for k=1:B
 if k<=numel(S.boot)&&~isempty(S.boot{k}),continue;end
 rng(271127+k,'twister');draw=randi(N,N,1);parts=cell(N,1);for j=1:N,T=D(di==draw(j),:);T.Dog=repmat("Boot_"+string(j),height(T),1);parts{j}=T;end
 T=vertcat(parts{:});r=fitone(T,3,levels,true(height(T),1),nq,maxq,false,false);r.Draw=draw;S.boot{k}=r;savecp(cp,config,S);fprintf('Bootstrap %d/%d accepted=%d\n',k,B,r.Accepted);if mod(k,10)==0,export(S,D,labels,levels,out,B);end
end
export(S,D,labels,levels,out,B);
fid=fopen(fullfile(out,'run_info.txt'),'w');fprintf(fid,'MATLAB %s\nDogs %d\nValid choices %d\nBootstrap requested %d\nQ0-Q6 share stable dog and dog-modality normal intercepts; Q7 adds dog-modality random slope, full fit only.\nFixed penalty SD 5; random SD [.025,6], log SD penalty as V4.\nReference evidence magnitude 1 = ratio 2:1; Q5 normalized fractional difference; Q6 sign only.\nQ0-Q6 known dog/modality CV, original random folds, not chronological.\nMatched cohorts are sensitivity analyses, not causal comparisons.\nNo absolute difference model: exact quantities absent in standardized export.\nAll valid quantity trials only, no detection/nonresponse; no new exclusions.\nQ7 independent reference not requested. Bootstrap percentile intervals exploratory, conditional on accepted nonboundary fits; failed/boundary draws reported.\n',version,N,height(D),B);fclose(fid);fprintf('Results: %s\n',out);
end
function r=emptyfit(D,m,levels)
[X,n]=bdq_design(D,m,levels);sdnames=["SD_dog";"SD_dog_modality"];if m==7,sdnames=[sdnames;"SD_dog_modality_sensitivity"];end
r=struct('Names',[n;sdnames],'Values',nan(numel(n)+numel(sdnames),1),'Pred',nan(height(D),1),'Accepted',false,'Boundary',false,'ReferencePassed',false,'ReferenceRequested',false,'Ref',table,'Rank',0,'P',size(X,2),'N',height(D),'NDogs',numel(unique(D.Dog)),'FineGradient',nan,'Difference',nan,'GradientDifference',nan,'CheckOrder',nan,'Objective',nan,'Message',"");
end
function r=fitone(D,m,levels,tr,nq,maxq,ref,pred)
% Uses existing V4 evaluator for fitting and a generic prediction-only adapter.
r=emptyfit(D,m,levels);r.ReferenceRequested=ref;[X,~,C]=bdq_design(D,m,levels);r.Rank=rank(X(tr,:));if r.Rank<r.P,r.Message="Rank deficient";return;end
try
 hmodel=3+double(m==7);H=bd_emp_prepare(D,X,C,hmodel,nq);[z,f,ok,~,~,Q,Hfit]=bd4_emp_fit(H,tr,5,[],maxq);[s,~]=bd_scale(z(r.P+1:end));r.Values=[z(1:r.P);s];r.Boundary=any(s<=.026|s>=5.99);r.FineGradient=Q.FineGradient;r.Difference=Q.Difference;r.GradientDifference=Q.GradientDifference;r.CheckOrder=Q.CheckOrder;r.Objective=f;
 if ref,r.Ref=bd4_emp_reference(z,Hfit,tr,5);r.ReferencePassed=all(r.Ref.Passed);end
 if pred,[v,g,r.Pred]=bdq_predict(z,Hfit,tr,5);[v0,g0]=bd4_emp_eval(z,Hfit,tr,5,false);ok=ok&&abs(v-v0)<1e-8&&max(abs(g-g0))<1e-8&&all(isfinite(r.Pred));end
 r.Accepted=ok&&all(isfinite(r.Values))&&(~ref||r.ReferencePassed);if r.Accepted,r.Message="OK";else,r.Message="Numerical validation failed";end
catch ME,r.Message=string(ME.message);end
end
function T=describe(D,levels,byDog)
T=table;dogs=unique(D.Dog);if ~byDog,dogs="All";end
for i=1:numel(dogs),for c=levels(:)'
 j=D.Condition==c;if byDog,j=j&D.Dog==dogs(i);end;if ~any(j),continue;end
 L=j&D.Target==1;R=j&D.Target==-1;pL=mean(D.Y(L));pR=mean(D.Y(R));T=[T;table(dogs(i),c,sum(j),sum(L),sum(R),sum(D.Y(L)),sum(D.Y(R)),mean(D.Y(j)),mean(D.Y(j)==(D.Target(j)==1)),pL+pR-1,(pL+1-pR)/2,'VariableNames',{'Dog','Modality','N','TargetLeft','TargetRight','LeftGivenTargetLeftCount','LeftGivenTargetRightCount','LeftProportion','Accuracy','BalancedLI','BalancedAccuracy'})];
end,end
end
function savecp(cp,config,S)
tmp=[cp '.tmp.mat'];save(tmp,'S','config','-v7');[ok,msg]=movefile(tmp,cp,'f');assert(ok,'%s',msg);
end
function T=diagrow(r,lab,fold)
T=table(lab,fold,r.NDogs,r.N,r.Accepted,r.Boundary,r.ReferenceRequested,r.ReferencePassed,r.Rank,r.P,r.Objective,r.FineGradient,r.Difference,r.GradientDifference,r.CheckOrder,r.Message,'VariableNames',{'Model','Fold','Dogs','Trials','Accepted','Boundary','ReferenceRequested','ReferencePassed','Rank','FixedParameters','Objective','FineGradient','FineObjectiveDifference','GradientDifference','CheckOrder','Message'});
end
function T=coefrow(r,lab)
K=numel(r.Names);v=r.Values;if ~r.Accepted,v(:)=nan;end;T=table(repmat(lab,K,1),r.Names,v,repmat(r.Accepted,K,1),'VariableNames',{'Model','Parameter','Estimate','Accepted'});
end
function T=surface(r,lab,m,levels,mag)
% Conditional probabilities at zero random effects; equal target-side weighting.
K=numel(levels)*numel(mag);c=repelem(levels(:),numel(mag));a=repmat(mag(:),numel(levels),1);A=table(c,a,'VariableNames',{'Condition','Evidence'});Xp=bdq_design(A,m,levels);A.Evidence=-a;Xm=bdq_design(A,m,levels);b=r.Values(1:r.P);B=(Xp+Xm)*b/2;W=(Xp-Xm)*b/2;lp=bd_sig(B+W);lm=bd_sig(B-W);if ~r.Accepted,B(:)=nan;W(:)=nan;lp(:)=nan;lm(:)=nan;end
T=table(repmat(lab,K,1),c,a,2.^a,B,W,lp,lm,(lp+lm)/2,(lp+1-lm)/2,bd_sig(W),repmat(r.Accepted,K,1),'VariableNames',{'Model','Modality','Log2RatioMagnitude','LargeSmallRatio','Bias','SensitivitySignal','PLeft_TargetLeft','PLeft_TargetRight','BalancedLeft','BalancedAccuracy','ZeroBiasAccuracy','Accepted'});
end
function T=contrasts(r,lab,m,levels)
A=surface(r,lab,m,levels,1);T=table;for i=1:numel(levels)-1,for j=i+1:numel(levels),T=[T;table(lab,levels(j)+"_minus_"+levels(i),A.Bias(j)-A.Bias(i),A.SensitivitySignal(j)-A.SensitivitySignal(i),r.NDogs,r.Accepted,r.Boundary,'VariableNames',{'Model','Contrast','BiasDifference','SensitivityDifference','Dogs','Accepted','Boundary'})];end,end
end
function export(S,D,labels,levels,out,B)
DG=table;CF=table;SF=table;RF=table;CT=table;CV=table;P=table;CS=table;PD=table;PC=table;PS=table;PT=table;MEM=table;mag=sort(unique(abs(D.Evidence)));mag=unique([mag;1]);
for k=1:numel(S.fits),r=S.fits{k};if isempty(r),continue;end;lab=labels(k);DG=[DG;diagrow(r,lab,0)];CF=[CF;coefrow(r,lab)];SF=[SF;surface(r,lab,k-1,levels,mag)];CT=[CT;contrasts(r,lab,k-1,levels)];if ~isempty(r.Ref),T=r.Ref;T.Model=repmat(lab,height(T),1);RF=[RF;T];end,end
for k=1:numel(S.paired),r=S.paired{k};if isempty(r),continue;end;lab=r.Cohort;PD=[PD;diagrow(r,lab,0)];PC=[PC;coefrow(r,lab)];PS=[PS;surface(r,lab,3,r.Levels,1)];PT=[PT;contrasts(r,lab,3,r.Levels)];MEM=[MEM;table(repmat(lab,numel(r.Dogs),1),r.Dogs,'VariableNames',{'Cohort','Dog'})];if ~isempty(r.Ref),T=r.Ref;T.Model=repmat(lab,height(T),1);RF=[RF;T];end,end
for k=1:numel(S.cv),r=S.cv{k};if isempty(r),continue;end;lab=labels(r.Model+1);CV=[CV;diagrow(r,lab,r.Fold)];j=D.Fold==r.Fold;Q=D(j,{'Dog','Condition','SourceTrial','Y','Target','Evidence','Fold'});Q.Model=repmat(lab,height(Q),1);Q.Accepted=repmat(r.Accepted,height(Q),1);Q.PredictedLeft=r.Pred(j);if ~r.Accepted,Q.PredictedLeft(:)=nan;end;pp=max(1e-12,min(1-1e-12,Q.PredictedLeft));Q.LogLoss=-Q.Y.*log(pp)-(1-Q.Y).*log1p(-pp);Q.LogLoss(~Q.Accepted)=nan;P=[P;Q];end
if ~isempty(P)
 for k=1:7,for c=["All";levels(:)]'
  j=D.Condition==c;if c=="All",j=true(height(D),1);end;T=P(P.Model==labels(k)&(P.Condition==c|c=="All"),:);valid=height(T)==sum(j)&&height(T)>0&&all(T.Accepted)&&all(isfinite(T.LogLoss));dogs=unique(D.Dog(j));dl=nan(numel(dogs),1);tl=nan;if valid,for i=1:numel(dogs),dl(i)=mean(T.LogLoss(T.Dog==dogs(i)));end;tl=mean(T.LogLoss);end
  CS=[CS;table(labels(k),c,valid,sum(isfinite(T.LogLoss)),mean(dl),tl,'VariableNames',{'Model','Context','Complete','ScoredTrials','DogBalancedLogLoss','TrialWeightedLogLoss'})];
 end,end
 writetable(P,fullfile(out,'04_cv_predictions.csv'));writetable(CV,fullfile(out,'04_cv_diagnostics.csv'));writetable(CS,fullfile(out,'04_cv_summary.csv'));
end
writetable(DG,fullfile(out,'02_full_diagnostics.csv'));writetable(CF,fullfile(out,'02_coefficients.csv'));writetable(SF,fullfile(out,'03_evidence_curves.csv'));writetable(CT,fullfile(out,'03_reference_contrasts.csv'));if ~isempty(RF),writetable(RF,fullfile(out,'02_reference_checks.csv'));end
if ~isempty(PD),writetable(PD,fullfile(out,'05_matched_diagnostics.csv'));writetable(PC,fullfile(out,'05_matched_coefficients.csv'));writetable(PS,fullfile(out,'05_matched_estimates.csv'));writetable(PT,fullfile(out,'05_matched_contrasts.csv'));writetable(MEM,fullfile(out,'05_matched_membership.csv'));end
if isempty(S.boot)||B==0,return;end
BT=table;BC=table;BD=table;DR=table;dogs=unique(D.Dog);
for k=1:min(B,numel(S.boot)),r=S.boot{k};if isempty(r),continue;end;lab="Q3_bootstrap";T=coefrow(r,lab);T.Replicate=repmat(k,height(T),1);BT=[BT;T];T=contrasts(r,lab,3,levels);T.Replicate=repmat(k,height(T),1);BC=[BC;T];BD=[BD;diagrow(r,lab,k)];DR=[DR;table(repmat(k,numel(r.Draw),1),(1:numel(r.Draw))',dogs(r.Draw),'VariableNames',{'Replicate','CopyIndex','OriginalDog'})];end
writetable(BT,fullfile(out,'06_bootstrap_coefficients.csv'));writetable(BC,fullfile(out,'06_bootstrap_contrasts.csv'));writetable(BD,fullfile(out,'06_bootstrap_diagnostics.csv'));writetable(DR,fullfile(out,'06_bootstrap_draws.csv'));
Z=table;for c=unique(BC.Contrast,'stable')',for p=["BiasDifference","SensitivityDifference"],j=BC.Contrast==c&BC.Accepted&~BC.Boundary;v=BC.(char(p));v=sort(v(j&isfinite(v)));lo=nan;hi=nan;med=nan;if ~isempty(v),med=median(v);end;ready=numel(v)>=100&&numel(v)/B>=.95&&height(BD)==B;if ready,lo=quant(v,.025);hi=quant(v,.975);end;Z=[Z;table(c,p,numel(v),B,med,lo,hi,ready,'VariableNames',{'Contrast','Parameter','AcceptedNonboundary','Requested','Median','P025','P975','PercentilesReported'})];end,end;writetable(Z,fullfile(out,'06_bootstrap_summary.csv'));
end
function y=quant(z,p)
x=1+(numel(z)-1)*p;k=floor(x);j=ceil(x);y=z(k)+(x-k)*(z(j)-z(k));
end
