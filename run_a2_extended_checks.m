function run_a2_extended_checks
% Deterministic synthetic checks; no empirical fitting.
Dog=repmat("A",7,1);Condition=repmat("Aud",7,1);Trial=[1;2;3;4;6;7;8];
Y=[1;1;0;1;0;0;1];Target=[1;-1;1;1;-1;1;-1];Correct=double(2*Y-1==Target);
LagEligible=[false;true;true;true;false;true;true];LagChoice=zeros(7,1);LagTarget=LagChoice;LagCorrect=nan(7,1);
for t=find(LagEligible)',LagChoice(t)=2*Y(t-1)-1;LagTarget(t)=Target(t-1);LagCorrect(t)=Correct(t-1);end
D=table(Dog,Condition,Trial,Y,Target,Correct,LagEligible,LagChoice,LagTarget,LagCorrect);
D.Reset=double(~LagEligible);D.Large=2*ones(7,1);D.Small=ones(7,1);D.Difference=Target;D.Evidence=Target;D.BaitStartingSideRaw=repmat("Left",7,1);
F=a2_extended_history_features(D);
assert(abs(F.Choice(3,2)-1.6)<1e-12);assert(abs(F.Target(3,2)+.4)<1e-12);
assert(F.ChoiceRun(3)==2&&F.ChoiceRun(4)==-1&&F.ChoiceRun(5)==0&&F.ChoiceRun(6)==-1);
assert(all(F.Choice(5,:)==0)&&all(F.Target(5,:)==0)&&all(F.Available(5,:)==0));
assert(isequal(F.ChoiceLag(4,:),[-1 1 1]));
assert(all(F.ChoiceLag(6,:)==[-1 0 0]));
for lab=["E_Target","E_Ratio","E_Absolute","E_Accumulation","E_Fraction","E_Combined","H1_Choice","H2_ChoiceTarget","H_Lags3","H_Runs","H_ChoiceDecay30","H_DualDecay60","E_Accumulation_H2","Bait_H2"]
 [X,n,C]=a2_extended_design(D,F,lab);assert(size(X,1)==7&&size(X,2)==numel(n)&&all(C==2));
end
fprintf('Synthetic history, reset, coding and design checks passed.\n');
end
