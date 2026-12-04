function run_a2_final_uncertainty(B,workspace,nq,maxq,evidenceDir,modalityDir,sequenceDir)
% A2 final uncertainty module. MATLAB R2020a, base MATLAB only.
% B=number of cluster-bootstrap draws per model/cohort (resumable).
root=fileparts(mfilename('fullpath'));
if nargin<2||isempty(workspace),workspace=fullfile(root,'outputs','recompute','all');end
addpath(fullfile(workspace,'shared'),fullfile(workspace,'combined_analysis','programs'));
if nargin<5,evidenceDir='';end;if nargin<6,modalityDir='';end;if nargin<7,sequenceDir='';end
root=workspace;
if nargin<1||isempty(B),B=5;end
if nargin<3||isempty(nq),nq=9;end
if nargin<4||isempty(maxq),maxq=33;end
assert(isscalar(B)&&isfinite(B)&&B>=0&&B==floor(B),'B must be a nonnegative integer');
[D,P,CF,RQ,RM,SC,SP,MP,MM,paths]=a2_final_inputs(root,evidenceDir,modalityDir,sequenceDir);
lev=["Vis";"Aud";"AudVis"];sets={1:3,1:3,1:3,[1 2],[1 3],[2 3],1:3,1:3,1:3,1:3,1:3};
labels=["Combined";"Target";"Q3_all";"Matched_Vis_Aud";"Matched_Vis_AudVis";"Matched_Aud_AudVis";"Complete_three";"H0_Target";"H1_Choice";"H2_ChoiceTarget";"H5_Combined"];
Ds=cell(11,1);Ls=cell(11,1);spec=cell(11,1);members=table;
for k=1:11
 Ls{k}=lev(sets{k}(:));Ds{k}=D;
 if k>=4&&k<=7
  dogs=unique(D.Dog);keep=false(numel(dogs),1);for j=1:numel(dogs),keep(j)=all(ismember(Ls{k},D.Condition(D.Dog==dogs(j))));end
  Ds{k}=D(ismember(D.Dog,dogs(keep))&ismember(D.Condition,Ls{k}),:);
 end
 dogs=unique(Ds{k}.Dog);if k>=4&&k<=7,assert(isequal(sort(dogs),sort(MM.Dog(MM.Cohort==labels(k)))),'Matched membership mismatch');end;assert(numel(dogs)>=2,'Cohort too small');members=[members;table(repmat(labels(k),numel(dogs),1),dogs,'VariableNames',{'Analysis','Dog'})];
 if k==1,src=CF(CF.Model==labels(k),:);elseif k==2,src=CF(CF.Model==labels(k),:);elseif k==3,src=RQ(RQ.Model=="Q3_both",:);elseif k<=7,src=RM(RM.Model==labels(k),:);else,src=SC(SC.Model==labels(k),:);end
 [X,n]=design(Ds{k},k,Ls{k});assert(rank(X)==size(X,2),'Full design rank deficient');names=[n;"SD_dog";"SD_dog_modality"];[ok,idx]=ismember(names,src.Parameter);assert(all(ok)&&numel(unique(src.Parameter))==height(src),'Reference coefficients missing or duplicated');v=src.Estimate(idx);assert(all(isfinite(v))&&all(v(end-1:end)>.025&v(end-1:end)<6));
 spec{k}=struct('Names',names,'Reference',v,'Start',[v(1:end-2);log((v(end-1:end)-.025)./(6-v(end-1:end)))]);
end
config=struct('Version',3,'D',D,'P',P,'CF',CF,'RQ',RQ,'RM',RM,'SC',SC,'SP',SP,'MP',MP,'MM',MM,'nq',nq,'maxq',maxq);parent=fullfile(root,'results','uncertainty_final_v1');if ~exist(parent,'dir'),mkdir(parent);end
stem=sprintf('dogs%d_trials%d_q%d_%d',numel(unique(D.Dog)),height(D),nq,maxq);out=fullfile(parent,stem);j=0;
while exist(out,'dir')
 cp=fullfile(out,'checkpoint.mat');if exist(cp,'file')==2,z=load(cp,'config');if isequaln(z.config,config),break;end,end
 j=j+1;out=fullfile(parent,sprintf('%s_%d',stem,j));
end
if ~exist(out,'dir'),mkdir(out);end;cp=fullfile(out,'checkpoint.mat');
if exist(cp,'file')==2,z=load(cp,'S');S=z.S;else,S=cell(11,1);end
writetable(members,fullfile(out,'01_cohort_membership.csv'));writetable(D,fullfile(out,'01_trials.csv'));
% Fast paired descriptive and prediction-score bootstrap (no model refits).
a2_final_scores(D,P,out,5000);
a2_final_prediction_scores(MP,SP,out,5000);
% Full-data checks must pass, and reproduce reference coefficients.
for k=1:11
 if size(S,2)<1||isempty(S{k,1})||~S{k,1}.Accepted
  R=fit(Ds{k},k,Ls{k},spec{k}.Start,nq,maxq,true);R.ReferenceDifference=max(abs(R.Values-spec{k}.Reference));R.Accepted=R.Accepted&&R.ReferenceDifference<=.005;
  if ~R.Accepted,R.Message=R.Message+"; check full fit/reference agreement";end;S{k,1}=R;savecp(cp,config,S);
 end
 fprintf('%s full fit accepted=%d, max reference difference=%.3g\n',char(labels(k)),S{k,1}.Accepted,S{k,1}.ReferenceDifference);
end
export(S,labels,Ls,spec,out,0);
assert(all(cellfun(@(r)r.Accepted,S(:,1))),'Full-data validation failed; inspect diagnostics before bootstrapping');
% Full-data models use the same draw for each b; matched cohorts are separate
% conditional populations. Draws are fixed by seed and stored in the checkpoint.
for b=1:B
 for k=1:11
  if size(S,2)>=b+1&&~isempty(S{k,b+1}),continue;end
  offset=0;if k>=4&&k<=7,offset=k-3;end;seed=20261127+100*b+offset;rng(seed,'twister');dogs=unique(Ds{k}.Dog);draw=dogs(randi(numel(dogs),numel(dogs),1));T=a2_final_resample(Ds{k},draw);
  R=fit(T,k,Ls{k},S{k,1}.Theta,nq,maxq,false);R.Draw=draw;S{k,b+1}=R;savecp(cp,config,S);
  fprintf('Bootstrap %d/%d %s accepted=%d boundary=%d\n',b,B,char(labels(k)),R.Accepted,R.Boundary);
 end
 if mod(b,10)==0,export(S,labels,Ls,spec,out,b);end
end
export(S,labels,Ls,spec,out,B);
fid=fopen(fullfile(out,'run_info.txt'),'w');fprintf(fid,'MATLAB %s\nEvidence: %s\nModality: %s\nSequence: %s\nBootstrap draws requested per analysis: %d\n',version,paths{1},paths{2},paths{3},B);
fprintf(fid,['Master-list quantity trials only; no detection/training adjustment. Full-sample models share dog draws; matched cohorts independently resampled conditional on observed membership.\n' ...
 'Existing V4 E3 random intercepts and prior SD 5. Numerical checks use finer adaptive quadrature; full fits independently checked against reference coefficients.\n' ...
 '95%% marginal percentile intervals conditional on accepted fits; nonboundary sensitivity intervals separately reported. Suppressed if fewer than 100 usable draws or under 95%% accepted. No multiplicity correction.\n' ...
 'Sequential predictors retained as observed within each duplicated dog. Trial numbers assumed chronological within dog-modality; previous correctness not independently verified reward. Previous choice times signed correctness equals previous target.\n' ...
 'Prediction-score resampling uses saved known-dog predictions, not CV refits. Evidence/modality use stratified folds; sequence uses chronological prefix, one-step conditional predictions. Do not compare log-loss across schemes.\n' ...
 'Equal-ratio differences confound absolute difference with total quantity. Model-implied zero-bias accuracy is conditional, not observed or independently validated capacity.\n']);fclose(fid);fprintf('Results: %s\n',out);
end
function [X,n,C]=design(D,k,L)
if k==1,[X,n,C]=a2_evidence_design(D,4,false,L);
elseif k==2,[X,n,C]=a2_evidence_design(D,1,false,L);
elseif k<=7,[X,n,C]=bdq_design(D,3,L);
else,models=[0 1 2 5];[X,n,C]=a2_sequence_design(D,models(k-7));end
end
function R=fit(D,k,L,start,nq,maxq,ref)
[X,~,C]=design(D,k,L);p=size(X,2);R=struct('Theta',nan(p+2,1),'Values',nan(p+2,1),'Accepted',false,'Boundary',false,'FineGradient',nan,'Difference',nan,'GradientDifference',nan,'CheckOrder',nan,'Objective',nan,'ReferenceDifference',nan,'Ref',table,'Message',"",'Draw',strings(0,1),'Dogs',numel(unique(D.Dog)),'Trials',height(D));
if rank(X)<p,R.Message="Rank deficient";return;end
try
 tr=true(height(D),1);H=bd_emp_prepare(D,X,C,3,nq);[z,f,ok,~,~,Q,Hf]=bd4_emp_fit(H,tr,5,start,maxq);
 R.Theta=z;s=bd_scale(z(p+1:end));R.Values=[z(1:p);s];R.Boundary=any(s<=.026|s>=5.99);R.Objective=f;R.FineGradient=Q.FineGradient;R.Difference=Q.Difference;R.GradientDifference=Q.GradientDifference;R.CheckOrder=Q.CheckOrder;
 if ref,R.Ref=bd4_emp_reference(z,Hf,tr,5);ok=ok&&all(R.Ref.Passed);end
 R.Accepted=ok&&all(isfinite(R.Values));if R.Accepted,R.Message="OK";else,R.Message="Numerical validation failed";end
catch ME,R.Message=string(ME.message);end
end
function [names,v]=estimands(R,k,L,spec)
% Fixed coefficients and explicit contrasts; model-implied conditional signals.
names=spec.Names;v=R.Values;p=numel(v)-2;beta=v(1:p);
if k<=2
 if k==1
  for i=1:numel(L)
   Z=table(repmat(L(i),4,1),[1;-1;1;-1],[1;-1;1;-1],[1;-1;2;-2],repmat(.75,4,1),'VariableNames',{'Condition','Target','Evidence','Difference','DetectionBalanced'});
   eta=a2_evidence_design(Z,4,false,L)*beta;w1=(eta(1)-eta(2))/2;w2=(eta(3)-eta(4))/2;
   names=[names;"EqualRatioSignal_"+L(i);"EqualRatioZeroBiasAccuracy_"+L(i)];v=[v;w2-w1;bd_sig(w2)-bd_sig(w1)];
  end
 end
elseif k<=7
 Z=table(L,ones(numel(L),1),'VariableNames',{'Condition','Evidence'});Xp=bdq_design(Z,3,L);Z.Evidence=-Z.Evidence;Xm=bdq_design(Z,3,L);b=(Xp+Xm)*beta/2;w=(Xp-Xm)*beta/2;
 for i=1:numel(L),names=[names;"ReferenceBias_"+L(i);"ReferenceSensitivity_"+L(i)];v=[v;b(i);w(i)];end
 for i=1:numel(L)-1,for j=i+1:numel(L),c=L(j)+"_minus_"+L(i);names=[names;"BiasDifference_"+c;"SensitivityDifference_"+c];v=[v;b(j)-b(i);w(j)-w(i)];end,end
end
if ~R.Accepted,v(:)=nan;end
end
function export(S,labels,Ls,spec,out,B)
DG=table;V=table;DR=table;RF=table;SUM=table;
for k=1:11
 if isempty(S{k,1}),continue;end
 [names,point]=estimands(S{k,1},k,Ls{k},spec{k});M=nan(numel(names),B);A=false(B,1);BD=false(B,1);done=false(B,1);
 for b=0:min(B,size(S,2)-1)
  R=S{k,b+1};if isempty(R),continue;end;[n,v]=estimands(R,k,Ls{k},spec{k});assert(isequal(n,names));
  DG=[DG;table(labels(k),b,R.Dogs,R.Trials,R.Accepted,R.Boundary,R.Objective,R.FineGradient,R.Difference,R.GradientDifference,R.CheckOrder,R.ReferenceDifference,R.Message,'VariableNames',{'Analysis','Replicate','Dogs','Trials','Accepted','Boundary','Objective','FineGradient','FineObjectiveDifference','GradientDifference','CheckOrder','ReferenceDifference','Message'})];
  V=[V;table(repmat(labels(k),numel(n),1),repmat(b,numel(n),1),n,v,repmat(R.Accepted,numel(n),1),repmat(R.Boundary,numel(n),1),'VariableNames',{'Analysis','Replicate','Estimand','Estimate','Accepted','Boundary'})];
  if b==0&&~isempty(R.Ref),Z=R.Ref;Z.Analysis=repmat(labels(k),height(Z),1);RF=[RF;Z];end
  if b>0,M(:,b)=v;A(b)=R.Accepted;BD(b)=R.Boundary;done(b)=true;N=numel(R.Draw);DR=[DR;table(repmat(labels(k),N,1),repmat(b,N,1),(1:N)',R.Draw,'VariableNames',{'Analysis','Replicate','CopyIndex','OriginalDog'})];end
 end
 for i=1:numel(names)
  j=A&isfinite(M(i,:)');t=M(i,j);u=M(i,j&~BD);[lo,hi,ready]=a2_final_interval(t,B,all(done));[l2,h2,r2]=a2_final_interval(u,B,all(done));med=nan;if ~isempty(t),med=median(t);end
  SUM=[SUM;table(labels(k),names(i),point(i),B,sum(done),numel(t),numel(u),sum(A&BD),med,lo,hi,ready,l2,h2,r2,'VariableNames',{'Analysis','Estimand','PointEstimate','Requested','Completed','Accepted','AcceptedNonboundary','BoundaryAccepted','BootstrapMedian','P025','P975','PercentilesReported','NonboundaryP025','NonboundaryP975','NonboundaryPercentilesReported'})];
 end
end
writetable(DG,fullfile(out,'02_fit_diagnostics.csv'));writetable(V,fullfile(out,'03_estimates.csv'));writetable(SUM,fullfile(out,'04_intervals.csv'));if ~isempty(DR),writetable(DR,fullfile(out,'05_bootstrap_draws.csv'));end;if ~isempty(RF),writetable(RF,fullfile(out,'02_reference_checks.csv'));end
paired(S,spec,out,B);
end
function savecp(cp,config,S)
tmp=[cp '.tmp.mat'];save(tmp,'S','config','-v7');[ok,msg]=movefile(tmp,cp,'f');assert(ok,'%s',msg);
end

function paired(S,spec,out,B)
% Paired differences H1 minus H0; the same dog draws are mandatory.
if isempty(S{8,1})||isempty(S{9,1}),return;end
names=["Bias_Vis";"Bias_Aud";"Bias_AudVis";"Target_Vis";"Target_Aud";"Target_AudVis";"SD_dog";"SD_dog_modality"];
[ok,i]=ismember(names,spec{8}.Names);[ok2,j]=ismember(names,spec{9}.Names);assert(all(ok&ok2));
point=S{9,1}.Values(j)-S{8,1}.Values(i);if ~S{8,1}.Accepted||~S{9,1}.Accepted,point(:)=nan;end
M=nan(numel(names),B);BD=false(B,1);done=false(B,1);
for b=1:min(B,size(S,2)-1)
 a=S{8,b+1};c=S{9,b+1};if isempty(a)||isempty(c),continue;end;done(b)=true;assert(isequal(a.Draw,c.Draw),'Unpaired resampling');
 if a.Accepted&&c.Accepted,M(:,b)=c.Values(j)-a.Values(i);BD(b)=a.Boundary||c.Boundary;end
end
T=table;
for k=1:numel(names)
 v=M(k,:);[lo,hi,r]=a2_final_interval(v,B,all(done));[l2,h2,r2]=a2_final_interval(v(~BD),B,all(done));
 T=[T;table(names(k),point(k),B,sum(done),sum(isfinite(v)),lo,hi,r,l2,h2,r2,'VariableNames',{'Parameter','H1MinusH0','Requested','Completed','AcceptedPairs','P025','P975','PercentilesReported','NonboundaryP025','NonboundaryP975','NonboundaryPercentilesReported'})]; %#ok<AGROW>
end
writetable(T,fullfile(out,'10_sequential_paired_parameter_changes.csv'));
end
