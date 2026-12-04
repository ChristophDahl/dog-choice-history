function [CS,Delta]=a2_stage2_scores(P,labels,B)
% Paired dog-cluster resampling of existing predictions, not model refits.
rng(271129,'twister');CS=table;Delta=table;
for c=["All";"Vis";"Aud";"AudVis"]'
 Q=P(P.Condition==c|c=="All",:);ref=Q(Q.Model==labels(1),:);ref=sortrows(ref,'SourceTrial');assert(numel(unique(ref.SourceTrial))==height(ref));dogs=unique(ref.Dog);N=numel(dogs);scores=nan(N,numel(labels));
 for m=1:numel(labels)
  Z=sortrows(Q(Q.Model==labels(m),:),'SourceTrial');assert(isequal(Z.SourceTrial,ref.SourceTrial)&&isequal(Z.Y,ref.Y),'Unpaired predictions');
  complete=all(isfinite(Z.LogLoss));if complete,for i=1:N,scores(i,m)=mean(Z.LogLoss(Z.Dog==dogs(i)));end,end
  CS=[CS;table(labels(m),c,complete,N,height(Z),mean(scores(:,m)),mean(Z.LogLoss),'VariableNames',{'Model','Modality','Complete','Dogs','Trials','DogBalancedLogLoss','TrialWeightedLogLoss'})]; %#ok<AGROW>
 end
 ids=randi(N,N,B);
 for m=2:numel(labels)
  refs=unique([1,find(labels=="H1_Choice"),find(labels=="H2_ChoiceTarget"),find(labels=="H_Runs"),find(labels=="H_DualDecay60"),find(labels=="Runs")]);refs(refs==m)=[];
  for b=refs(:)'
  d=scores(:,b)-scores(:,m);ok=all(isfinite(d));ci=[nan nan];fav=nan;
  if ok,v=mean(reshape(d(ids),N,B),1);v=sort(v);ci=interp1(1:B,v,1+(B-1)*[.025 .975]);fav=mean(v>0);end
  Delta=[Delta;table(labels(b),labels(m),c,N,ok,mean(d),ci(1),ci(2),fav,'VariableNames',{'Reference','Model','Modality','Dogs','Complete','LogLossReduction','Lower95','Upper95','FractionFavouringModel'})]; %#ok<AGROW>
  end
 end
end
end
