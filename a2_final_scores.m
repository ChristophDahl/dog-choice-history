function a2_final_scores(D,P,out,B)
% Conditional paired bootstrap of held-out log losses. Descriptive equal-ratio
% comparison uses the same dogs and target-balanced accuracy, not model fits.
lev=["Vis";"Aud";"AudVis"];models=["Target";"LogRatio";"AbsDifference";"Combined"];
T=table;C=table;V=table;
for k=1:4
 if k==1,c="All";j=true(height(D),1);else,c=lev(k-1);j=D.Condition==c;end
 dogs=unique(D.Dog(j));N=numel(dogs);M=nan(N,4);
 for i=1:N,for m=1:4
  jj=P.Dog==dogs(i)&P.Model==models(m);if c~="All",jj=jj&P.Condition==c;end;assert(any(jj));M(i,m)=mean(P.LogLoss(jj));
 end,end
 rng(39127+k,'twister');draw=randi(N,N,B);base=ones(1,3);alt=2:4;
 for q=1:numel(base)
  a=base(q);b=alt(q);d=M(:,a)-M(:,b);v=mean(d(draw),1);[lo,hi]=a2_final_interval(v,B,true);C=[C;table(c,models(a),models(b),N,mean(d),lo,hi,mean(v>0),B,'VariableNames',{'Modality','Reference','Alternative','Dogs','LogLossImprovement','P025','P975','FractionFavouringAlternative','Replicates'})];
 end
 for i=1:N,T=[T;table(repmat(c,4,1),repmat(dogs(i),4,1),models,M(i,:)','VariableNames',{'Modality','Dog','Model','MeanLogLoss'})];end
end
writetable(T,fullfile(out,'06_cv_dog_scores.csv'));writetable(C,fullfile(out,'07_cv_paired_intervals.csv'));
G=unique(D(:,{'Dog','Condition'}));G.Acc1=nan(height(G),1);G.Acc2=G.Acc1;
for i=1:height(G)
 j=D.Dog==G.Dog(i)&D.Condition==G.Condition(i);a=balanced(D,j&D.Comparison=="1v2");b=balanced(D,j&D.Comparison=="2v4");G.Acc1(i)=a;G.Acc2(i)=b;
end
G.Difference=G.Acc2-G.Acc1;writetable(G,fullfile(out,'08_equal_ratio_dog_scores.csv'));
for k=1:4
 if k==1,c="All";j=true(height(G),1);else,c=lev(k-1);j=G.Condition==c;end
 dogs=unique(G.Dog(j));A=nan(numel(dogs),2);for i=1:numel(dogs),z=j&G.Dog==dogs(i)&isfinite(G.Difference);if any(z),A(i,:)=[mean(G.Acc1(z)),mean(G.Acc2(z))];end,end
 good=all(isfinite(A),2);A=A(good,:);N=size(A,1);assert(N>=2);rng(49127+k,'twister');d=A(:,2)-A(:,1);draw=randi(N,N,B);v=mean(d(draw),1);[lo,hi]=a2_final_interval(v,B,true);
 V=[V;table(c,N,numel(dogs)-N,mean(A(:,1)),mean(A(:,2)),mean(d),lo,hi,B,'VariableNames',{'Modality','Dogs','DogsExcluded','Accuracy1v2','Accuracy2v4','Difference','P025','P975','Replicates'})];
end
writetable(V,fullfile(out,'09_equal_ratio_paired_intervals.csv'));
end
function a=balanced(D,j)
l=j&D.Target==1;r=j&D.Target==-1;a=nan;if any(l)&&any(r),a=(mean(D.Correct(l))+mean(D.Correct(r)))/2;end
end
