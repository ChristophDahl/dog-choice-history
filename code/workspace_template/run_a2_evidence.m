function run_a2_evidence(nq,maxq)
% A2 full-data and known-dog CV, fixed V4 penalized hierarchical structure.
% No external toolboxes. Existing results and data are never modified.
root=fileparts(mfilename('fullpath'));addpath(fullfile(root,'shared'),fullfile(root,'combined_analysis','programs'));
if nargin<1||isempty(nq),nq=9;end;if nargin<2||isempty(maxq),maxq=33;end
D=readtable(fullfile(root,'data','analysis','quantity_trials_enriched.csv'),'TextType','string');
T=readtable(fullfile(root,'data','derived','01_detection_trials.csv'),'TextType','string');
D.Dog=string(D.Dog);D.Condition=string(D.Condition);T.Dog=string(T.Dog);T.Modality=string(T.Modality);
assert(all(ismember(D.Y,[0 1]))&&all(ismember(D.Target,[-1 1]))&&all(D.Difference==D.Target.*(D.Large-D.Small)));
assert(all(abs(D.Evidence-log2(D.LeftQuantity./D.RightQuantity))<1e-10));
assert(height(unique(D(:,{'Dog','SourceTrial'})))==height(D));
assert(all(T.ValidChoice==1)&&all(ismember(T.Correct,[0 1])));
G=unique(D(:,{'Dog','Condition'}));G.N=zeros(height(G),1);G.Accuracy=nan(height(G),1);G.Balanced=G.Accuracy;G.LeftN=G.N;G.RightN=G.N;
D.DetectionBalanced=nan(height(D),1);D.DetectionRaw=D.DetectionBalanced;
for k=1:height(G)
 j=T.Dog==G.Dog(k)&T.Modality==G.Condition(k);l=j&T.Target==1;r=j&T.Target==-1;if ~any(l)||~any(r),continue;end
 G.N(k)=sum(j);G.LeftN(k)=sum(l);G.RightN(k)=sum(r);G.Accuracy(k)=mean(T.Correct(j));G.Balanced(k)=(mean(T.Correct(l))+mean(T.Correct(r)))/2;
 i=D.Dog==G.Dog(k)&D.Condition==G.Condition(k);D.DetectionBalanced(i)=G.Balanced(k);D.DetectionRaw(i)=G.Accuracy(k);
end
levels=["Vis";"Aud";"AudVis"];folds=unique(D.Fold);assert(numel(folds)>=2&&all(isfinite(D.Fold)));
labels=["Target";"LogRatio";"AbsDifference";"Combined"];
config=struct('version',2,'D',D,'G',G,'nq',nq,'maxq',maxq);parent=fullfile(root,'results','evidence_v2');if ~exist(parent,'dir'),mkdir(parent);end
stem=sprintf('dogs%d_trials%d_q%d_%d',numel(unique(D.Dog)),height(D),nq,maxq);out=fullfile(parent,stem);suffix=0;
while exist(out,'dir')
 cp=fullfile(out,'checkpoint.mat');if exist(cp,'file')==2,a=load(cp,'config');if isequaln(a.config,config),break;end,end
 suffix=suffix+1;out=fullfile(parent,sprintf('%s_%d',stem,suffix));
end
if ~exist(out,'dir'),mkdir(out);end;cp=fullfile(out,'checkpoint.mat');
if exist(cp,'file')==2,a=load(cp,'S');S=a.S;else,S=cell(4,numel(folds)+1);end
writetable(G,fullfile(out,'01_detection_cells.csv'));writetable(D,fullfile(out,'01_trials.csv'));
DG=table;CF=table;P=table;W=table;CT=table;RF=table;
for m=1:4
 enc=mod(m-1,4)+1;adj=m>4;lab=labels(enc);if adj,lab=lab+"_Detection";end
 [X,n,C]=a2_evidence_design(D,enc,adj,levels);assert(rank(X)==size(X,2),'Full design rank deficient');
 for k=1:numel(folds)+1
  tr=true(height(D),1);fold=0;if k>1,fold=folds(k-1);tr=D.Fold~=fold;assert(all(ismember(unique(D(~tr,{'Dog','Condition'})),unique(D(tr,{'Dog','Condition'})))),'Missing training dog-modality');end
  assert(rank(X(tr,:))==size(X,2),'CV design rank deficient');
  if isempty(S{m,k})||~S{m,k}.Accepted
   S{m,k}=fitone(D,X,C,tr,nq,maxq,k==1);tmp=[cp '.tmp.mat'];save(tmp,'S','config','-v7');[ok,msg]=movefile(tmp,cp,'f');assert(ok,'%s',msg);
  end
  R=S{m,k};fprintf('%s fold %d accepted=%d boundary=%d\n',char(lab),fold,R.Accepted,R.Boundary);
  DG=[DG;table(lab,fold,R.Accepted,R.Boundary,R.Objective,R.FineGradient,R.Difference,R.GradientDifference,R.CheckOrder,R.Message,'VariableNames',{'Model','Fold','Accepted','Boundary','Objective','FineGradient','FineObjectiveDifference','GradientDifference','CheckOrder','Message'})];
  if k==1
   v=R.Values;if ~R.Accepted,v(:)=nan;end;names=[n;"SD_dog";"SD_dog_modality"];CF=[CF;table(repmat(lab,numel(v),1),names,v,'VariableNames',{'Model','Parameter','Estimate'})];
   if ~isempty(R.Ref),Z=R.Ref;Z.Model=repmat(lab,height(Z),1);RF=[RF;Z];end
   pairs=[1 2;2 4;1 3;2 3;3 4];
   for c=1:3
    for j=1:5
     a=pairs(j,1);b=pairs(j,2);Z=table(repmat(levels(c),2,1),[1;-1],log2(b/a)*[1;-1],(b-a)*[1;-1],[.75;.75],'VariableNames',{'Condition','Target','Evidence','Difference','DetectionBalanced'});XX=a2_evidence_design(Z,enc,adj,levels);eta=XX*v(1:size(X,2));bb=mean(eta);ww=(eta(1)-eta(2))/2;
     W=[W;table(lab,levels(c),a,b,bb,ww,bd_sig(ww),(bd_sig(eta(1))+1-bd_sig(eta(2)))/2,'VariableNames',{'Model','Modality','Small','Large','Bias','SensitivitySignal','ZeroBiasAccuracy','BalancedAccuracy'})];
    end
    j=W.Model==lab&W.Modality==levels(c);Z=W(j,:);CT=[CT;table(lab,levels(c),Z.SensitivitySignal(2)-Z.SensitivitySignal(1),'VariableNames',{'Model','Modality','EqualRatio_2v4_minus_1v2'})];
   end
  else
   Z=D(~tr,{'Dog','Condition','SourceTrial','Fold','Y'});Z.Model=repmat(lab,height(Z),1);Z.PredictedLeft=R.Pred(~tr);if ~R.Accepted,Z.PredictedLeft(:)=nan;end;p=max(1e-12,min(1-1e-12,Z.PredictedLeft));Z.LogLoss=-Z.Y.*log(p)-(1-Z.Y).*log1p(-p);Z.LogLoss(~isfinite(Z.PredictedLeft))=nan;P=[P;Z];
  end
 end
end
CS=table;
for lab=unique(P.Model,'stable')'
 for c=["All";levels]'
  Z=P(P.Model==lab&(P.Condition==c|c=="All"),:);complete=all(isfinite(Z.LogLoss))&&height(Z)==sum(D.Condition==c|c=="All");dogs=unique(Z.Dog);d=nan(numel(dogs),1);if complete,for i=1:numel(dogs),d(i)=mean(Z.LogLoss(Z.Dog==dogs(i)));end,end
  CS=[CS;table(lab,c,complete,height(Z),mean(d),mean(Z.LogLoss),'VariableNames',{'Model','Modality','Complete','Trials','DogBalancedLogLoss','TrialWeightedLogLoss'})];
 end
end
writetable(DG,fullfile(out,'02_diagnostics.csv'));writetable(CF,fullfile(out,'02_coefficients.csv'));if ~isempty(RF),writetable(RF,fullfile(out,'02_reference.csv'));end
writetable(W,fullfile(out,'03_pair_predictions.csv'));writetable(CT,fullfile(out,'03_equal_ratio_contrast.csv'));writetable(P,fullfile(out,'04_cv_predictions.csv'));writetable(CS,fullfile(out,'04_cv_summary.csv'));fprintf('Results: %s\n',out);
end
function R=fitone(D,X,C,tr,nq,maxq,ref)
p=size(X,2);R=struct('Values',nan(p+2,1),'Pred',nan(height(D),1),'Accepted',false,'Boundary',false,'Objective',nan,'FineGradient',nan,'Difference',nan,'GradientDifference',nan,'CheckOrder',nan,'Message',"",'Ref',table);
try
 H=bd_emp_prepare(D,X,C,3,nq);[z,f,ok,~,~,Q,Hf]=bd4_emp_fit(H,tr,5,[],maxq);s=bd_scale(z(p+1:end));R.Values=[z(1:p);s];R.Boundary=any(s<=.026|s>=5.99);R.Objective=f;R.FineGradient=Q.FineGradient;R.Difference=Q.Difference;R.GradientDifference=Q.GradientDifference;R.CheckOrder=Q.CheckOrder;
 if ref,R.Ref=bd4_emp_reference(z,Hf,tr,5);ok=ok&&all(R.Ref.Passed);else,[v,g,R.Pred]=bdq_predict(z,Hf,tr,5);[v0,g0]=bd4_emp_eval(z,Hf,tr,5,false);ok=ok&&abs(v-v0)<1e-8&&max(abs(g-g0))<1e-8&&all(isfinite(R.Pred));end
 R.Accepted=ok&&all(isfinite(R.Values));if R.Accepted,R.Message="OK";else,R.Message="Numerical validation failed";end
catch ME,R.Message=string(ME.message);end
end
