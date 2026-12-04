function a2_final_prediction_scores(MP,SP,out,B)
% Paired existing held-out scores. Never combine different CV designs.
M=table;S=table;
for which=1:2
 if which==1,P=MP;ref="Q0_constant";else,P=SP;ref="H0_Target";end
 models=unique(string(P.Model));assert(any(models==ref));
 for c=["All";"Vis";"Aud";"AudVis"]'
  Q=P(string(P.Condition)==c|c=="All",:);dogs=unique(string(Q.Dog));N=numel(dogs);
  rng(82651+which*100+find(["All";"Vis";"Aud";"AudVis"]==c),'twister');ids=randi(N,N,B);
  for m=models'
   if m==ref||m=="H0_Absolute",continue;end
   b=ref;if m=="H5_Absolute",b="H0_Absolute";end
   d=nan(N,1);
   for i=1:N
    j=string(Q.Dog)==dogs(i);a=Q(j&string(Q.Model)==b,:);z=Q(j&string(Q.Model)==m,:);
    assert(~isempty(a)&&height(a)==height(z),'Unpaired predictions');
    a=sortrows(a,'SourceTrial');z=sortrows(z,'SourceTrial');assert(isequal(a.SourceTrial,z.SourceTrial)&&isequal(a.Y,z.Y),'Prediction key mismatch');
    d(i)=mean(a.LogLoss-z.LogLoss);
   end
   v=mean(reshape(d(ids),N,B),1);[lo,hi,r]=a2_final_interval(v,B,true);assert(r);
   T=table(c,b,m,N,mean(d),lo,hi,mean(v>0),B,'VariableNames',{'Modality','Reference','Alternative','Dogs','LogLossImprovement','P025','P975','FractionFavouringAlternative','Replicates'});
   if which==1,M=[M;T];else,S=[S;T];end %#ok<AGROW>
  end
 end
end
writetable(M,fullfile(out,'11_modality_cv_paired_intervals.csv'));writetable(S,fullfile(out,'12_sequence_cv_paired_intervals.csv'));
end
