function run_a2_break_sensitivity(workspace,B,nq,maxq)
% R2020a. Existing A2 validated nested-AGHQ estimator; no existing files overwritten.
% workspace = repository-local analysis workspace from setup_repository.
% B=0: full fits + chronological CV; B=200: optional paired dog refits (reset only).
if nargin<1||isempty(workspace),error('Pass the existing validated A2 all-trials workspace.');end
if nargin<2||isempty(B),B=0;end
if nargin<3||isempty(nq),nq=9;end
if nargin<4||isempty(maxq),maxq=33;end
assert(B>=0&&B==floor(B));
root=fileparts(mfilename('fullpath'));addpath(root,fullfile(workspace,'shared'),fullfile(workspace,'combined_analysis','programs'));
for f={'a2_extended_sequence_data','a2_extended_history_features','a2_individual_design','bd_emp_prepare','bd4_emp_fit','bd4_emp_reference','bdq_predict','bd4_emp_eval','bd_scale'}
 assert(~isempty(which(f{1})),['Missing dependency: ' f{1}]);
end
[D,~]=a2_extended_sequence_data(workspace);
assert(height(D)==1813&&numel(unique(D.Dog))==35&&height(unique(D(:,{'Dog','Condition'})))==61&&sum(D.LagEligible)==1752,'Unexpected data snapshot');
U=resetScheduled(D);assert(sum(U.LagEligible)==1631&&sum(D.LagEligible&D.Trial>10)==1203&&sum(U.LagEligible&U.Trial>10)==1082);
assert(isequal(D(:,{'Dog','Condition','Trial','SourceTrial','Y','Target','Correct','BaitStartingSideRaw'}),U(:,{'Dog','Condition','Trial','SourceTrial','Y','Target','Correct','BaitStartingSideRaw'})));
labels=["I_Static";"I_Immediate";"I_Base"]; modes=["Continuous";"ScheduledReset"]; cutoffs=[30 10 20];
config=struct('version',1,'D',D,'labels',labels,'modes',modes,'nq',nq,'maxq',maxq);
out=fullfile(workspace,'results','scheduled_break_sensitivity_v1',sprintf('q%d_%d',nq,maxq));if ~exist(out,'dir'),mkdir(out);end
cp=fullfile(out,'checkpoint.mat'); S=cell(2,3,3);
if isfile(cp),z=load(cp);assert(isequaln(z.config,config),'Checkpoint mismatch');S=z.S;end
DG=table;CF=table;P=table;DESC=table;RF=table;
for h=1:2
 if h==1,V=D;else,V=U;end
 F=a2_extended_history_features(V);
 for b=1:4
  for c=0:2
   q=V.LagEligible & (abs(F.ChoiceRun)==b | (b==4 & abs(F.ChoiceRun)>=4));
   if c==1,q=q & V.Target~=V.LagChoice;elseif c==2,q=q & V.Target==V.LagChoice;end
   rel=["All","TargetOpposes","TargetAgrees"]; repeat=2*V.Y(q)-1==V.LagChoice(q);
   DESC=[DESC;table(modes(h),b,rel(c+1),sum(q),sum(repeat),mean(repeat),'VariableNames',{'History','RunBin4Plus','TargetRelationship','N','Repeated','Fraction'})]; %#ok<AGROW>
  end
 end
 for m=1:3
  [X,n,C]=a2_individual_design(V,F,labels(m),true);
  for k=1:3
   cutoff=cutoffs(k);tr=V.Trial<=cutoff;
   % Include originally eligible post-break observations in the secondary
   % evaluation; flag the common within-block subset for primary comparison.
   te=V.Trial>cutoff&V.Trial<=cutoff+10&D.LagEligible;
   assert(rank(X(tr,:))==size(X,2),'Rank-deficient design');
   if isempty(S{h,m,k})||~S{h,m,k}.Accepted
    S{h,m,k}=fitone(V,X,C,tr,nq,maxq,k==1);
    tmp=fullfile(out,'checkpoint_tmp.mat');save(tmp,'S','config','-v7');[ok,msg]=movefile(tmp,cp,'f');assert(ok,'%s',msg);
   end
   R=S{h,m,k};fprintf('%s %s cutoff %d accepted=%d boundary=%d\n',char(modes(h)),char(labels(m)),cutoff,R.Accepted,R.Boundary);
   DG=[DG;table(modes(h),labels(m),cutoff,sum(tr),sum(te),R.Accepted,R.Boundary,R.Objective,R.FineGradient,R.Difference,R.GradientDifference,R.CheckOrder,R.Message,'VariableNames',{'History','Model','TrainingThroughTrial','TrainingN','TestN','Accepted','Boundary','Objective','FineGradient','FineObjectiveDifference','GradientDifference','CheckOrder','Message'})]; %#ok<AGROW>
   writetable(DG,fullfile(out,'02_diagnostics.csv'));
   assert(R.Accepted,'Numerical check failed; inspect diagnostics.');
   if k==1
    v=R.Values;CF=[CF;table(repmat(modes(h),numel(v),1),repmat(labels(m),numel(v),1),[n;"SD_dog";"SD_dog_modality"],v,'VariableNames',{'History','Model','Parameter','Estimate'})]; %#ok<AGROW>
    if ~isempty(R.Ref),Z=R.Ref;Z.History=repmat(modes(h),height(Z),1);Z.Model=repmat(labels(m),height(Z),1);RF=[RF;Z];end %#ok<AGROW>
   else
    Z=V(te,{'Dog','Condition','Trial','SourceTrial','Y','Target'});Z.CommonWithinBlock=U.LagEligible(te);Z.History=repmat(modes(h),height(Z),1);Z.Model=repmat(labels(m),height(Z),1);Z.TrainingThroughTrial=repmat(cutoff,height(Z),1);Z.PredictedLeft=R.Pred(te);
    p=max(1e-12,min(1-1e-12,Z.PredictedLeft));Z.LogLoss=-Z.Y.*log(p)-(1-Z.Y).*log1p(-p);P=[P;Z]; %#ok<AGROW>
   end
  end
 end
end
writetable(DESC,fullfile(out,'01_run_descriptives.csv'));writetable(CF,fullfile(out,'02_coefficients.csv'));writetable(RF,fullfile(out,'02_reference.csv'));writetable(P,fullfile(out,'03_cv_predictions.csv'));
[CS,Delta]=score(P,modes,labels);writetable(CS,fullfile(out,'03_cv_summary.csv'));writetable(Delta,fullfile(out,'03_paired_score_differences.csv'));
% Independent comparison with previously completed A2 model scores.
if nq==9&&maxq==33
 r=CS(CS.Evaluation=="OriginalEligible"&CS.History=="Continuous",:);
 expected=[.658055051698285;.649781;.637024279998594];
 for m=1:3,assert(abs(r.DogBalancedLogLoss(r.Model==labels(m))-expected(m))<2e-5,'Original scores failed to reproduce');end
end
% Paired full-data reductions in random-effect SDs (point estimates).
CSD=table;
for h=1:2
 for par=["SD_dog","SD_dog_modality"]
  q=CF.History==modes(h)&CF.Parameter==par;v=nan(3,1);for m=1:3,v(m)=CF.Estimate(q&CF.Model==labels(m));end
  CSD=[CSD;table(modes(h),par,v(1),v(2),v(3),v(1)-v(3),v(2)-v(3),'VariableNames',{'History','Parameter','Static','Immediate','Run','StaticMinusRun','ImmediateMinusRun'})]; %#ok<AGROW>
 end
end
writetable(CSD,fullfile(out,'04_spatial_preference_changes.csv'));
if B>0,bootstrapReset(U,labels,B,nq,maxq,out,config);end
disp(CS);disp(Delta);disp(CSD);fprintf('Break sensitivity results: %s\n',out);
end

function U=resetScheduled(D)
% Scheduled boundaries only; actual breaks may differ. No changes to responses.
U=D;idx=ismember(D.Trial,[11 21]);U.LagEligible(idx)=false;U.LagChoice(idx)=0;U.LagTarget(idx)=0;U.LagCorrect(idx)=nan;U.Reset=double(~U.LagEligible);
for f={'PreviousY','PreviousTarget','PreviousCorrect','PreviousTrial'}
 if ismember(f{1},U.Properties.VariableNames),U.(f{1})(idx)=nan;end
end
end

function [CS,Delta]=score(P,modes,labels)
CS=table;Delta=table;rng(291129,'twister');B=5000;
for ev=["CommonWithinBlock","OriginalEligible"]
 Q=P;if ev=="CommonWithinBlock",Q=Q(Q.CommonWithinBlock,:);end
 ref=sortrows(Q(Q.History==modes(1)&Q.Model==labels(1),:),'SourceTrial');assert(height(ref)==1082+121*(ev=="OriginalEligible"));assert(numel(unique(ref.SourceTrial))==height(ref));
 dogs=unique(ref.Dog);N=numel(dogs);A=nan(N,3,2);ids=randi(N,N,B);
 for h=1:2
  for m=1:3
   Z=sortrows(Q(Q.History==modes(h)&Q.Model==labels(m),:),'SourceTrial');assert(isequal(Z.SourceTrial,ref.SourceTrial)&&isequal(Z.Y,ref.Y)&&all(isfinite(Z.LogLoss)));
   for j=1:N,A(j,m,h)=mean(Z.LogLoss(Z.Dog==dogs(j)));end
   CS=[CS;table(ev,modes(h),labels(m),N,height(Z),mean(A(:,m,h)),mean(Z.LogLoss),'VariableNames',{'Evaluation','History','Model','Dogs','Trials','DogBalancedLogLoss','TrialWeightedLogLoss'})]; %#ok<AGROW>
  end
  for r=1:2
   d=A(:,r,h)-A(:,3,h);Delta=[Delta;contrast(ev,modes(h),labels(r),labels(3),d,ids)]; %#ok<AGROW>
  end
 end
 % Paired difference in the run-model advantage between history definitions.
 for r=1:2
  d=(A(:,r,2)-A(:,3,2))-(A(:,r,1)-A(:,3,1));Delta=[Delta;contrast(ev,"ResetMinusContinuousGain",labels(r),labels(3),d,ids)]; %#ok<AGROW>
 end
end
end
function T=contrast(ev,h,ref,m,d,ids)
N=numel(d);B=size(ids,2);v=sort(mean(reshape(d(ids),N,B),1));ci=interp1(1:B,v,1+(B-1)*[.025 .975]);T=table(ev,h,ref,m,N,mean(d),ci(1),ci(2),sum(d>0),'VariableNames',{'Evaluation','History','Reference','Model','Dogs','LogLossReduction','Lower95','Upper95','DogsWithPositiveContrast'});
end

function bootstrapReset(U,labels,B,nq,maxq,out,config)
% Optional paired whole-dog full-data refits. Each draw preserves all cells.
dogs=unique(U.Dog);N=numel(dogs);rng(301126,'twister');draw=randi(N,N,B);dest=fullfile(out,sprintf('bootstrap_B%d',B));if ~exist(dest,'dir'),mkdir(dest);end
R=table;DG=table;done=0;cp=fullfile(dest,'checkpoint.mat');
if isfile(cp),z=load(cp);assert(isequaln(config,z.config)&&isequal(draw,z.draw));R=z.R;DG=z.DG;done=z.done;end
for r=done+1:B
 V=U([],:);for j=1:N,Z=U(U.Dog==dogs(draw(j,r)),:);Z.Dog=repmat("Boot_"+string(j),height(Z),1);V=[V;Z];end %#ok<AGROW>
 F=a2_extended_history_features(V);
 for m=1:3
  [X,n,C]=a2_individual_design(V,F,labels(m),true);v=nan(numel(n)+2,1);ok=false;boundary=false;msg="";
  try
   assert(rank(X)==size(X,2));H=bd_emp_prepare(V,X,C,3,nq);[z,~,ok,~,~,~,~]=bd4_emp_fit(H,true(height(V),1),5,[],maxq);sd=bd_scale(z(size(X,2)+1:end));v=[z(1:size(X,2));sd];boundary=any(sd<=.026|sd>=5.99);ok=ok&&all(isfinite(v));
  catch ME,msg=string(ME.message);ok=false;end
  if ~ok,v(:)=nan;end
  R=[R;table(repmat(r,numel(v),1),repmat(labels(m),numel(v),1),[n;"SD_dog";"SD_dog_modality"],v,'VariableNames',{'Replicate','Model','Parameter','Estimate'})]; %#ok<AGROW>
  DG=[DG;table(r,labels(m),ok,boundary,msg,'VariableNames',{'Replicate','Model','Accepted','Boundary','Message'})]; %#ok<AGROW>
 end
 done=r;tmp=fullfile(dest,'checkpoint_tmp.mat');save(tmp,'R','DG','done','draw','config','-v7');[ok,msg]=movefile(tmp,cp,'f');assert(ok,'%s',msg);fprintf('Reset bootstrap %d/%d\n',r,B);
end
writetable(R,fullfile(dest,'parameter_draws.csv'));writetable(DG,fullfile(dest,'diagnostics.csv'));
T=table;for m=1:3
 for par=unique(R.Parameter(R.Model==labels(m)))'
  q=R.Model==labels(m)&R.Parameter==par;v=R.Estimate(q);T=[T;interval(labels(m),par,v)]; %#ok<AGROW>
 end
end
for par=["SD_dog","SD_dog_modality"]
 for m=1:2
  a=sortrows(R(R.Model==labels(m)&R.Parameter==par,:),'Replicate');b=sortrows(R(R.Model==labels(3)&R.Parameter==par,:),'Replicate');assert(isequal(a.Replicate,b.Replicate));T=[T;interval(labels(m)+"_Minus_Run",par,a.Estimate-b.Estimate)]; %#ok<AGROW>
 end
end
writetable(T,fullfile(dest,'parameter_intervals.csv'));
end
function T=interval(m,par,v)
v=sort(v(isfinite(v)));n=numel(v);ci=[nan nan];if n>=2,ci=interp1(1:n,v,1+(n-1)*[.025 .975]);end
T=table(m,par,n,ci(1),ci(2),'VariableNames',{'Model','Parameter','AcceptedDraws','Lower95','Upper95'});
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
