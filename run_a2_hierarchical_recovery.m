function run_a2_hierarchical_recovery(B,workspace,allowProvisional,cases,pairedFixed,nq,maxq)
% Final recovery control: estimated hierarchical SDs vs fixed SDs (high case).
% R2020a; uses existing validated AGHQ functions. B is TOTAL per scenario.
if nargin<1||isempty(B),B=5;end
root=fileparts(mfilename('fullpath'));
if nargin<2||isempty(workspace),workspace=fullfile(root,'outputs','recompute','all');end
if nargin<3,allowProvisional=false;end
assert(allowProvisional,'Pass true to accept recorded chronology and unknown session boundaries.');
allCases=["Static";"StaticMid";"StaticHigh";"Runs"];
if nargin<4||isempty(cases),cases=allCases;end
cases=string(cases(:));assert(all(ismember(cases,allCases))&&numel(unique(cases))==numel(cases));
if nargin<5||isempty(pairedFixed),pairedFixed=true;end
if nargin<6||isempty(nq),nq=9;end
if nargin<7||isempty(maxq),maxq=33;end
assert(isscalar(B)&&B>=1&&B==floor(B));assert(isscalar(pairedFixed)&&ismember(pairedFixed,[0 1]));
assert(nq>=5&&mod(nq,2)==1&&maxq>=nq+4&&mod(maxq,2)==1);
addpath(root,fullfile(workspace,'shared'),fullfile(workspace,'combined_analysis','programs'));
for f={'a2_extended_sequence_data','a2_extended_history_features','a2_individual_design','a2_stage2_design','a2_extended_design','bd4_emp_fit','bd4_emp_reference','bd4_emp_eval','bdq_predict','bd4_fit_checked'}
 assert(~isempty(which(f{1})),['Missing dependency: ' f{1}]);
end
[D,A]=a2_extended_sequence_data(workspace);F=a2_extended_history_features(D);
assert(height(D)==1813&&numel(unique(D.Dog))==35&&height(A)==61&&sum(D.LagEligible)==1752,'Unexpected analysis snapshot.');
labels=["I_Static";"I_Base"];[X0,n0,C]=a2_individual_design(D,F,labels(1),true);[X1,n1,C1]=a2_individual_design(D,F,labels(2),true);
assert(isequal(C,C1));[ok,ix]=ismember(n0,n1);assert(all(ok)&&isequal(X0,X1(:,ix)),'Static design not nested');
for cutoff=[10 20 30],tr=D.Trial<=cutoff;assert(rank(X0(tr,:))==size(X0,2)&&rank(X1(tr,:))==size(X1,2));end
assert(sum(D.Trial>10&D.Trial<=20&D.LagEligible)==608&&sum(D.Trial>20&D.Trial<=30&D.LagEligible)==595);
out=fullfile(workspace,'results','hierarchical_recovery_v1',sprintf('dogs35_trials1813_q%d_%d_fixed%d_bait1',nq,maxq,pairedFixed));if ~exist(out,'dir'),mkdir(out);end
config=struct('version',1,'D',D,'n0',n0,'n1',n1,'nq',nq,'maxq',maxq,'pairedFixed',logical(pairedFixed));
% Always use the same designs as the completed baiting-adjusted individual analysis.
cache=fullfile(out,'empirical.mat');
if isfile(cache)
 z=load(cache);assert(isequaln(z.config,config),'Empirical checkpoint configuration mismatch.');G=z.G;EF=z.EF;EP=z.EP;ED=z.ED;ER=z.ER;
else
 G=cell(2,1);ED=table;ER=table;EP=table;
 for m=1:2
  [X,n,C]=a2_individual_design(D,F,labels(m),true);R=fitone(D,X,C,true(height(D),1),nq,maxq,[],true);
  ED=[ED;diagrow(R,labels(m),"Free",30,height(D),0,rank(X),size(X,2))]; %#ok<AGROW>
  ER=[ER;paramrows(R,labels(m),"Free",30,n,nan(numel(n)+2,1))]; %#ok<AGROW>
  writetable(ED,fullfile(out,'01_empirical_diagnostics.csv'));writetable(ER,fullfile(out,'01_empirical_parameters.csv'));
  assert(R.Accepted&&~R.Boundary,'Empirical reference fit failed or boundary: inspect diagnostics.');G{m}=struct('Beta',R.Values(1:numel(n)),'SD',R.Values(end-1:end),'Names',n);
 end
 [EF,PD,P,K]=screen(D,nq,maxq,[],0);ED=[ED;PD];ER=[ER;K];EP=P;
 if pairedFixed
  [EFx,PD,P,K]=screen(D,nq,maxq,G{1}.SD,0);EF=[EF;EFx];ED=[ED;PD];ER=[ER;K];EP=[EP;P];
 end
 writetable(EF,fullfile(out,'01_empirical_scores.csv'));writetable(ED,fullfile(out,'01_empirical_diagnostics.csv'));writetable(ER,fullfile(out,'01_empirical_parameters.csv'));writetable(EP,fullfile(out,'01_empirical_predictions.csv'));
 assert(all(ED.Accepted),'Empirical CV failed: inspect diagnostics.');
 atomic(cache,struct('G',{G},'EF',EF,'EP',EP,'ED',ED,'ER',ER,'config',config));
end
empGain=EF.RunGain(EF.Method=="Free");empFixed=nan;if pairedFixed,empFixed=EF.RunGain(EF.Method=="Fixed");end
% Previous numerical results provide an independent cross-check at standard orders.
if nq==9&&maxq==33
 assert(abs(EF.StaticScore(EF.Method=="Free")-.658055051698285)<2e-5&&abs(EF.RunScore(EF.Method=="Free")-.637024279998594)<2e-5,'Empirical scores do not reproduce the completed individual analysis.');
end
fprintf('Empirical free-variance run gain %.8f; fixed-variance gain %.8f\n',empGain,empFixed);
writetable(A,fullfile(out,'01_cell_audit.csv'));writetable(EF,fullfile(out,'01_empirical_scores.csv'));writetable(ED,fullfile(out,'01_empirical_diagnostics.csv'));writetable(ER,fullfile(out,'01_empirical_parameters.csv'));writetable(EP,fullfile(out,'01_empirical_predictions.csv'));
[Q,QM]=profiles(D,F,nan(height(D),1));writetable(Q,fullfile(out,'01_empirical_cell_profiles.csv'));writetable(QM,fullfile(out,'01_empirical_profile_summary.csv'));
% Synthetic generation is independently checked by reconstructing the complete
% design from the generated choices and comparing all generating probabilities.
rng(9351,'twister');[U,~,~]=simulate(D,X0,n0,G{1},1,false);checkSim(D,U);[U,~,~]=simulate(D,X0,n0,G{2},1,true);checkSim(D,U);
fprintf('Hierarchy, nesting, chronology, simulation reconstruction and empirical score checks passed.\n');
for k=1:numel(cases)
 name=cases(k);g=find(allCases==name);dest=fullfile(out,char(name));if ~exist(dest,'dir'),mkdir(dest);end
 cp=fullfile(dest,'checkpoint.mat');R=table;K=table;DG=table;Cell=table;Profile=table;
 scenario=struct('config',config,'name',name,'generator',{G});
 if isfile(cp),z=load(cp);assert(isequaln(z.scenario,scenario),'Scenario checkpoint mismatch.');R=z.R;K=z.K;DG=z.DG;Cell=z.Cell;Profile=z.Profile;end
 for r=height(R)+1:B
  rng(613021+100000*g+r,'twister');
  scale=1;isRun=name=="Runs";if name=="StaticMid",scale=1.5;elseif name=="StaticHigh",scale=2;end
  gen=G{1+isRun};[U,off,truth]=simulate(D,X0,n0,gen,scale,isRun);checkSim(D,U);
  Fsim=a2_extended_history_features(U);[Z,ZM]=profiles(U,Fsim,off);
  Z.Replicate=repmat(r,height(Z),1);ZM.Replicate=repmat(r,height(ZM),1);Cell=[Cell;Z];Profile=[Profile;ZM]; %#ok<AGROW>
  [V,J,~,T]=screen(U,nq,maxq,[],truth);fixed=nan;fixedOK=false;fixedBoundary=false;fixedS=nan;fixedR=nan;
  if pairedFixed&&name=="StaticHigh"
   [W,J2,~,T2]=screen(U,nq,maxq,G{1}.SD,truth);J=[J;J2];T=[T;T2];fixed=W.RunGain;fixedOK=W.Accepted;fixedBoundary=W.AnyBoundary;fixedS=W.StaticScore;fixedR=W.RunScore;
  end
  J.Replicate=repmat(r,height(J),1);T.Replicate=repmat(r,height(T),1);DG=[DG;J];K=[K;T]; %#ok<AGROW>
  R=[R;table(r,scale,truth.SD(1),truth.SD(2),V.Accepted,V.AnyBoundary,V.StaticScore,V.RunScore,V.RunGain,fixedOK,fixedBoundary,fixedS,fixedR,fixed,'VariableNames',{'Replicate','SDMultiplier','TrueSD_dog','TrueSD_dog_modality','FreeAccepted','FreeBoundary','FreeStaticScore','FreeRunScore','FreeGain','FixedAccepted','FixedBoundary','FixedStaticScore','FixedRunScore','FixedGain'})]; %#ok<AGROW>
  atomic(cp,struct('R',R,'K',K,'DG',DG,'Cell',Cell,'Profile',Profile,'scenario',scenario));
  if mod(r,5)==0||r==B,export(dest,R,K,DG,Cell,Profile,B,empGain,empFixed,QM);end
  fprintf('%s %d/%d free=%d boundary=%d gain=%+.6f fixed=%+.6f\n',char(name),r,B,V.Accepted,V.AnyBoundary,V.RunGain,fixed);
 end
 export(dest,R,K,DG,Cell,Profile,B,empGain,empFixed,QM);
end
fprintf('Hierarchical recovery results: %s\n',out);
end

function [U,off,truth]=simulate(D,X0,n0,gen,mult,isRun)
% Independent normal effects drawn from the fitted generating hierarchy.
% Same scheduled valid rows, stimulus and bait sequence; no bridging gaps.
[~,~,di]=unique(D.Dog);[~,~,ci]=unique(D(:,{'Dog','Condition'}));
sd=mult*gen.SD;off=sd(1)*randn(max(di),1);off=off(di);v=sd(2)*randn(max(ci),1);off=off+v(ci);
[ok,ix]=ismember(n0,gen.Names);assert(all(ok));eta=X0*gen.Beta(ix)+off;
if isRun
 [ok,j]=ismember(["PreviousChoice";"PreviousTarget_equiv_ChoiceCorrect";"AdditionalChoiceRun"],gen.Names);assert(all(ok));b=gen.Beta(j);
else,b=zeros(3,1);end
U=D;rc=0;p=nan(height(D),1);
for t=1:height(D)
 if D.LagEligible(t)
  c=2*U.Y(t-1)-1;s=U.Target(t-1);rc=c*(1+abs(rc)*(sign(rc)==c));q=U.Correct(t-1);
 else,c=0;s=0;rc=0;q=nan;end
 U.LagChoice(t)=c;U.LagTarget(t)=s;U.LagCorrect(t)=q;
 p(t)=bd_sig(eta(t)+[c,s,rc-c]*b);U.Y(t)=double(rand<p(t));U.Correct(t)=double(2*U.Y(t)-1==U.Target(t));
end
% Keep stored history columns coherent as well as the derived ones.
lag=U.LagEligible;U.PreviousY(:)=nan;U.PreviousY(lag)=(U.LagChoice(lag)+1)/2;
U.PreviousTarget(:)=nan;U.PreviousTarget(lag)=U.LagTarget(lag);U.PreviousCorrect(:)=nan;U.PreviousCorrect(lag)=U.LagCorrect(lag);
U.PreviousTrial(:)=nan;U.PreviousTrial(lag)=U.Trial(lag)-1;
F=a2_extended_history_features(U);lab="I_Static";if isRun,lab="I_Base";end
[X,n,~]=a2_individual_design(U,F,lab,true);assert(isequal(n,gen.Names));assert(max(abs(p-bd_sig(X*gen.Beta+off)))<1e-12,'Generator/design mismatch');
truth=struct('Names',gen.Names,'Beta',gen.Beta,'SD',sd);
end
function checkSim(D,U)
assert(isequal(D(:,{'Dog','Condition','Trial','SourceTrial','Target','BaitStartingSideRaw','LagEligible','Reset'}),U(:,{'Dog','Condition','Trial','SourceTrial','Target','BaitStartingSideRaw','LagEligible','Reset'})));
assert(all(ismember(U.Y,[0 1]))&&all(U.Correct==double(U.Y==(U.Target==1))));
ix = find(U.LagEligible);
assert(all(U.LagChoice(ix) == 2*U.Y(ix-1)-1) && ...
       all(U.LagCorrect(ix) == U.Correct(ix-1)) && ...
       all(U.LagTarget(ix) == U.Target(ix-1)));
assert(all(U.LagChoice(~U.LagEligible)==0)&&all(U.LagTarget(~U.LagEligible)==0));
end
function [S,DG,P,K]=screen(D,nq,maxq,fixed,truth)
method="Free";if ~isempty(fixed),method="Fixed";end
F=a2_extended_history_features(D);labels=["I_Static";"I_Base"];DG=table;P=table;K=table;score=nan(2,1);
for m=1:2
 [X,n,C]=a2_individual_design(D,F,labels(m),true);
 tv=nan(numel(n)+2,1);
 if isstruct(truth)
  [ok,j]=ismember(n,truth.Names);tv(find(ok))=truth.Beta(j(ok));
  % Absent history terms are truly zero under a static generator.
  tv(find(~ok))=0;tv(end-1:end)=truth.SD;
  % Static model fitted to dynamic data is misspecified: truth shown only
  % for generating coefficients, not claimed as its pseudo-true parameters.
 end
 for cutoff=[10 20]
  tr=D.Trial<=cutoff;te=D.Trial>cutoff&D.Trial<=cutoff+10&D.LagEligible;
  R=fitone(D,X,C,tr,nq,maxq,fixed,false);
  DG=[DG;diagrow(R,labels(m),method,cutoff,sum(tr),sum(te),rank(X(tr,:)),size(X,2))]; %#ok<AGROW>
  K=[K;paramrows(R,labels(m),method,cutoff,n,tv)]; %#ok<AGROW>
  Z=D(te,{'Dog','Condition','Trial','SourceTrial','Y'});Z.Model=repmat(labels(m),height(Z),1);Z.Method=repmat(method,height(Z),1);Z.Cutoff=repmat(cutoff,height(Z),1);Z.PredictedLeft=R.Pred(te);if ~R.Accepted,Z.PredictedLeft(:)=nan;end
  p=max(1e-12,min(1-1e-12,Z.PredictedLeft));Z.LogLoss=-Z.Y.*log(p)-(1-Z.Y).*log1p(-p);Z.LogLoss(~isfinite(Z.PredictedLeft))=nan;P=[P;Z]; %#ok<AGROW>
 end
 Z=P(P.Model==labels(m),:);assert(height(Z)==1203&&numel(unique(Z.SourceTrial))==1203);dogs=unique(Z.Dog);assert(numel(dogs)==35);d=nan(numel(dogs),1);
 for j=1:numel(dogs),d(j)=mean(Z.LogLoss(Z.Dog==dogs(j)));end;score(m)=mean(d);
end
x=sortrows(P(P.Model==labels(1),:),'SourceTrial');y=sortrows(P(P.Model==labels(2),:),'SourceTrial');assert(isequal(x.SourceTrial,y.SourceTrial)&&isequal(x.Y,y.Y));
accepted=all(DG.Accepted)&&all(isfinite(score));gain=nan;if accepted,gain=score(1)-score(2);end
S=table(method,accepted,any(DG.Boundary),score(1),score(2),gain,'VariableNames',{'Method','Accepted','AnyBoundary','StaticScore','RunScore','RunGain'});
end
function R=fitone(D,X,C,tr,nq,maxq,fixed,ref)
p=size(X,2);R=struct('Values',nan(p+2,1),'Pred',nan(height(D),1),'Accepted',false,'Boundary',false,'Objective',nan,'FineGradient',nan,'Difference',nan,'GradientDifference',nan,'CheckOrder',nan,'Message',"");
if rank(X(tr,:))<p,R.Message="Rank deficient";return;end
try
 H=bd_emp_prepare(D,X,C,3,nq);
 if isempty(fixed)
  [z,f,ok,~,~,Q,Hf]=bd4_emp_fit(H,tr,5,[],maxq);
 else
  assert(numel(fixed)==2&&all(fixed>.025&fixed<6));tau=log((fixed(:)-.025)./(6-fixed(:)));
  [b,f,ok,~,~,Q]=bd4_fit_checked(@(v,q)fixedEval(v,q,H,tr,tau),zeros(p,1),nq,maxq,250);
  z=[b;tau];Hf=H;[Hf.z,Hf.lw]=bd_gh(Q.CheckOrder);
 end
 sd=bd_scale(z(p+1:end));R.Values=[z(1:p);sd];R.Boundary=any(sd<=.026|sd>=5.99);R.Objective=f;R.FineGradient=Q.FineGradient;R.Difference=Q.Difference;R.GradientDifference=Q.GradientDifference;R.CheckOrder=Q.CheckOrder;
 if ref,T=bd4_emp_reference(z,Hf,tr,5);ok=ok&&all(T.Passed);end
 [v,g,R.Pred]=bdq_predict(z,Hf,tr,5);[v0,g0]=bd4_emp_eval(z,Hf,tr,5,false);
 ok=ok&&abs(v-v0)<1e-8&&max(abs(g-g0))<1e-8&&all(isfinite(R.Pred))&&all(R.Pred>=0&R.Pred<=1);
 % Same frozen-design masking test as individual-history analysis. The
 % actual later test features legitimately include already observed choices.
 if ~ref
  U=D;U.Y(~tr)=1-U.Y(~tr);Htest=bd_emp_prepare(U,X,C,3,Q.CheckOrder);[v1,g1,p1]=bdq_predict(z,Htest,tr,5);
  ok=ok&&abs(v-v1)<1e-8&&max(abs(g-g1))<1e-8&&max(abs(R.Pred-p1))<1e-8;
 end
 R.Accepted=ok&&all(isfinite(R.Values));if R.Accepted,R.Message="OK";else,R.Message="Numerical validation failed";end
catch ME,R.Message=string(ME.message);end
end
function [v,g]=fixedEval(b,q,H,tr,tau)
[H.z,H.lw]=bd_gh(q);[v,g]=bd4_emp_eval([b;tau],H,tr,5,false);g=g(1:numel(b));
% SD penalties remain constant. Only fixed coefficients are optimized.
end
function T=diagrow(R,lab,method,cutoff,nt,ne,r,p)
T=table(lab,method,cutoff,nt,ne,r,p,R.Accepted,R.Boundary,R.Objective,R.FineGradient,R.Difference,R.GradientDifference,R.CheckOrder,R.Message,'VariableNames',{'Model','Method','Cutoff','TrainingN','TestN','Rank','Columns','Accepted','Boundary','Objective','FineGradient','FineObjectiveDifference','GradientDifference','CheckOrder','Message'});
end
function T=paramrows(R,lab,method,cutoff,n,tv)
n=[n;"SD_dog";"SD_dog_modality"];p=numel(n);v=R.Values;if ~R.Accepted,v(:)=nan;end
T=table(repmat(lab,p,1),repmat(method,p,1),repmat(cutoff,p,1),n,tv,v,repmat(R.Accepted,p,1),'VariableNames',{'Model','Method','Cutoff','Parameter','GeneratingValue','Estimate','Accepted'});
end
function [T,M]=profiles(D,F,off)
G=unique(D(:,{'Dog','Condition'}));T=table;r=abs(F.ChoiceRun);repeat=2*D.Y-1==D.LagChoice;
for k=1:height(G)
 i=D.Dog==G.Dog(k)&D.Condition==G.Condition(k);j=i&D.LagEligible;lf=mean(D.Y(i));q=j&D.Target~=D.LagChoice;
 T=[T;table(G.Dog(k),G.Condition(k),sum(i),sum(j),lf,abs(2*lf-1),mean(D.Correct(i)),mean(repeat(j)),max([0;r(j)]),mean(r(j)>=4),sum(q),mean(repeat(q)),mean(off(i)),'VariableNames',{'Dog','Condition','ValidN','Transitions','LeftFraction','AbsLI','Accuracy','RepeatFraction','MaxPrecedingRun','Run4PlusFraction','ConflictN','ConflictRepeat','TrueRandomOffset'})]; %#ok<AGROW>
end
M=table;
for c=["All","Vis","Aud","AudVis"]
 i=T.Condition==c|c=="All";x=T.AbsLI(i);mx=T.MaxPrecedingRun(i);
 M=[M;table(c,sum(i),mean(x),qt(x,.5),qt(x,.9),mean(x>=.6),mean(T.Accuracy(i)),mean(T.RepeatFraction(i)),mean(mx),qt(mx,.9),mean(T.Run4PlusFraction(i)),mean(T.ConflictRepeat(i),'omitnan'),'VariableNames',{'Modality','Cells','MeanAbsLI','MedianAbsLI','P90AbsLI','FractionAbsLIge06','MeanAccuracy','MeanRepeat','MeanMaxPrecedingRun','P90MaxPrecedingRun','MeanRun4Plus','MeanConflictRepeat'})]; %#ok<AGROW>
end
end
function q=qt(x,p)
x=sort(x(isfinite(x)));if isempty(x),q=nan;elseif numel(x)==1,q=x(1);else,q=interp1(1:numel(x),x,1+(numel(x)-1)*p);end
end
function export(dest,R,K,DG,Cell,Profile,B,empGain,empFixed,QM)
R=R(R.Replicate<=B,:);K=K(K.Replicate<=B,:);DG=DG(DG.Replicate<=B,:);Cell=Cell(Cell.Replicate<=B,:);Profile=Profile(Profile.Replicate<=B,:);
writetable(R,fullfile(dest,'02_recovery.csv'));writetable(K,fullfile(dest,'02_parameters.csv'));writetable(DG,fullfile(dest,'02_diagnostics.csv'));writetable(Cell,fullfile(dest,'02_cell_profiles.csv'));writetable(Profile,fullfile(dest,'02_profile_summary.csv'));
S=table;
for method=["Free","Fixed"]
 if method=="Free",ok=R.FreeAccepted;boundary=R.FreeBoundary;d=R.FreeGain;emp=empGain;else,ok=R.FixedAccepted;boundary=R.FixedBoundary;d=R.FixedGain;emp=empFixed;if ~any(ok)&&~any(DG.Method=="Fixed"),continue;end,end
 for exclude=[false true]
  ix=ok&isfinite(d)&(~exclude|~boundary);x=d(ix);n=numel(x);wins=sum(x>1e-6);ties=sum(abs(x)<=1e-6);e=sum(x>=emp);tail=nan;fr=nan;lo=nan;hi=nan;
  if n>0,fr=wins/n;tail=(e+1)/(n+1);den=1+1.96^2/n;mid=(fr+1.96^2/(2*n))/den;hw=1.96*sqrt(fr*(1-fr)/n+1.96^2/(4*n^2))/den;lo=max(0,mid-hw);hi=min(1,mid+hw);end
  S=[S;table(method,exclude,height(R),n,sum(ok&boundary),wins,ties,fr,lo,hi,mean(x),qt(x,.025),qt(x,.975),emp,e,tail,'VariableNames',{'Method','ExcludeBoundary','Attempted','Accepted','AcceptedBoundary','RunsWin','NumericalTies','WinFraction','WilsonLow','WilsonHigh','MeanGain','P025Gain','P975Gain','EmpiricalGain','AtLeastEmpirical','PlusOneTailDescriptive'})]; %#ok<AGROW>
 end
end
writetable(S,fullfile(dest,'03_summary.csv'));
ix=R.FreeAccepted&R.FixedAccepted&isfinite(R.FreeGain)&isfinite(R.FixedGain);if any(ix)
 d=R.FixedGain(ix)-R.FreeGain(ix);T=table(sum(ix),mean(d),qt(d,.025),qt(d,.975),sum(d>0),sum(R.FixedGain(ix)>1e-6),sum(R.FreeGain(ix)>1e-6),'VariableNames',{'PairedN','MeanFixedMinusFreeGain','P025','P975','FixedGainLargerN','FixedWinsN','FreeWinsN'});writetable(T,fullfile(dest,'03_paired_fixed_vs_free.csv'));
end
V=table;names=string(QM.Properties.VariableNames(3:end));
for c=["All","Vis","Aud","AudVis"]
 for nm=names
  col=char(nm);a=Profile.(col);a=a(Profile.Modality==c);emp=QM.(col);emp=emp(QM.Modality==c);a=a(isfinite(a));n=numel(a);p=nan;if n>0,p=mean(a<=emp);end
  V=[V;table(c,nm,emp,n,mean(a),qt(a,.025),qt(a,.5),qt(a,.975),p,'VariableNames',{'Modality','Metric','Empirical','Replicates','SimMean','SimP025','SimMedian','SimP975','EmpiricalPercentileFraction'})]; %#ok<AGROW>
 end
end
writetable(V,fullfile(dest,'03_profile_comparison.csv'));
end
function atomic(path,S)
tmp=[path '.tmp.mat'];save(tmp,'-struct','S','-v7');[ok,msg]=movefile(tmp,path,'f');assert(ok,'%s',msg);
end
