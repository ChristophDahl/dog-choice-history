function [D,A]=a2_extended_sequence_data(workspace)
% Read-only snapshot validation; scheduled invalid rows are never bridged.
base=fileparts(workspace);
D=readtable(fullfile(workspace,'data','analysis','quantity_trials_enriched.csv'),'TextType','string','ReadVariableNames',true,'Delimiter',',');
S=readtable(fullfile(base,'01_all_scheduled_trials.csv'),'TextType','string','ReadVariableNames',true,'Delimiter',',');
D.Dog=string(D.Dog);D.Condition=string(D.Condition);S.Dog=string(S.Dog);S.Condition=string(S.Condition);
assert(height(unique(S(:,{'Dog','Condition','Trial'})))==height(S),'Duplicate scheduled trial key');
assert(numel(unique(S.SourceTrial))==height(S)&&numel(unique(D.SourceTrial))==height(D),'Duplicate source IDs');
assert(all(ismember(D.Y,[0 1]))&&all(ismember(D.Target,[-1 1]))&&all(D.Difference==D.Target.*(D.Large-D.Small)),'Invalid valid-choice coding');
assert(all(D.Correct==double(D.Y==(D.Target==1))),'Incorrect correctness coding');
assert(all(abs(D.Evidence-log2(D.LeftQuantity./D.RightQuantity))<1e-10),'Invalid evidence coding');
[ok,j]=ismember(D.SourceTrial,S.SourceTrial);assert(all(ok),'Workspace rows missing from scheduled data');
for nm={'Dog','Condition','Trial','Y','Target','Correct','Small','Large'}
 n=nm{1};v=S.(n);assert(isequaln(D.(n),v(j)),['Workspace/schedule mismatch: ' n]);
end
assert(all(S.ValidChoice(j)==1));
G=unique(D(:,{'Dog','Condition'})); A=table;
D=sortrows(D,{'Dog','Condition','Trial'});
D.LagEligible=false(height(D),1);D.LagChoice=zeros(height(D),1);D.LagTarget=D.LagChoice;D.LagCorrect=nan(height(D),1);
for k=1:height(G)
 i=find(D.Dog==G.Dog(k)&D.Condition==G.Condition(k));
 s=sortrows(S(S.Dog==G.Dog(k)&S.Condition==G.Condition(k),:),'Trial');
 assert(isequal(s.Trial,(1:height(s))'),'Missing scheduled trial row');
 assert(height(s)==30,'Expected 30 scheduled trials per dog-modality cell');
 assert(isequal(D.Trial(i),s.Trial(s.ValidChoice==1)),'Partial cell or missing valid rows');
 for r=2:numel(i)
  p=i(r-1);q=i(r);
  if D.Trial(q)==D.Trial(p)+1
   D.LagEligible(q)=true;D.LagChoice(q)=2*D.Y(p)-1;D.LagTarget(q)=D.Target(p);D.LagCorrect(q)=D.Correct(p);
  end
 end
 n=sum(D.LagEligible(i));A=[A;table(G.Dog(k),G.Condition(k),height(s),numel(i),n,sum(D.Trial(i)<=10),sum(D.Trial(i)<=20),'VariableNames',{'Dog','Condition','Scheduled','Valid','Eligible','Prefix10','Prefix20'})]; %#ok<AGROW>
end
ix=D.LagEligible;
assert(isequal(ix,isfinite(D.PreviousY)),'Stored lag eligibility disagrees with independently reconstructed history');
assert(all(D.LagChoice(ix)==2*D.PreviousY(ix)-1)&&all(D.LagTarget(ix)==D.PreviousTarget(ix))&&all(D.LagCorrect(ix)==D.PreviousCorrect(ix))&&all(D.PreviousTrial(ix)==D.Trial(ix)-1),'Stored lag values disagree');
assert(all(D.LagChoice(ix).*(2*D.LagCorrect(ix)-1)==D.LagTarget(ix)),'Choice-outcome identity violated');
D.Progress=(D.Trial-15.5)/10;D.Reset=double(~ix);
assert(all(A.Prefix10>0),'Every cell must have calibration trials for known-cell CV');
end
