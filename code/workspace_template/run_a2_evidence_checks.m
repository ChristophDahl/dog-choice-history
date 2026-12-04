function run_a2_evidence_checks
root=fileparts(mfilename('fullpath'));run_a2_workspace_audit;
D=readtable(fullfile(root,'data','analysis','quantity_trials_enriched.csv'),'TextType','string');T=readtable(fullfile(root,'data','derived','01_detection_trials.csv'),'TextType','string');D.DetectionBalanced=nan(height(D),1);
G=unique(D(:,{'Dog','Condition'}));for k=1:height(G),j=T.Dog==G.Dog(k)&T.Modality==G.Condition(k);l=j&T.Target==1;r=j&T.Target==-1;if ~any(l)||~any(r),continue;end;D.DetectionBalanced(D.Dog==G.Dog(k)&D.Condition==G.Condition(k))=(mean(T.Correct(l))+mean(T.Correct(r)))/2;end
for e=1:4,for a=0,X=a2_evidence_design(D,e,a);assert(rank(X)==size(X,2));for f=unique(D.Fold)',assert(rank(X(D.Fold~=f,:))==size(X,2));end,end,end
Z=table(["Vis";"Vis";"Vis";"Vis"],[1;-1;1;-1],[1;-1;1;-1],[1;-1;2;-2],repmat(.75,4,1),'VariableNames',{'Condition','Target','Evidence','Difference','DetectionBalanced'});
X=a2_evidence_design(Z,2,true);assert(isequal(X(1,:),X(3,:))&&isequal(X(2,:),X(4,:)));X=a2_evidence_design(Z,3,true);assert(X(3,4)==2*X(1,4)&&X(4,4)==2*X(2,4));X=a2_evidence_design(Z,4,true);assert(X(1,10)==0&&X(3,10)==1&&X(4,10)==-1);
fprintf('A2 evidence design checks passed.\n');
end
