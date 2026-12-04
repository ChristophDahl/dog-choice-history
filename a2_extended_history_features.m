function F=a2_extended_history_features(D)
% Past-only features; D must be sorted by dog, condition, trial.
% No response information crosses an invalid trial, dog, or condition.
% All histories are correctness proxies, not verified rewards.
N=height(D); F=struct;
F.Decays=[.3 .6 .85]; F.Choice=zeros(N,3); F.Target=zeros(N,3);
F.ChoiceRun=zeros(N,1); F.TargetRun=zeros(N,1);
F.ChoiceLag=zeros(N,3); F.TargetLag=zeros(N,3);
F.Available=zeros(N,3); F.Win=zeros(N,3); F.Loss=zeros(N,3);
for t=1:N
 if ~D.LagEligible(t), continue; end
 assert(t>1 && D.Dog(t)==D.Dog(t-1) && D.Condition(t)==D.Condition(t-1) && D.Trial(t)==D.Trial(t-1)+1,'Nonconsecutive lag');
 c=D.LagChoice(t); s=D.LagTarget(t); q=2*D.LagCorrect(t)-1;
 assert(c*s==q && abs(c)==1 && abs(s)==1,'Lag correctness identity');
 F.Choice(t,:)=c+F.Decays.*F.Choice(t-1,:);
 F.Target(t,:)=s+F.Decays.*F.Target(t-1,:);
 F.Win(t,:)=c*(q==1)+F.Decays.*F.Win(t-1,:);
 F.Loss(t,:)=c*(q==-1)+F.Decays.*F.Loss(t-1,:);
 F.ChoiceLag(t,:)=[c F.ChoiceLag(t-1,1:2)];
 F.TargetLag(t,:)=[s F.TargetLag(t-1,1:2)];
 F.Available(t,:)=[1 F.Available(t-1,1:2)];
 F.ChoiceRun(t)=c*(1+abs(F.ChoiceRun(t-1))*(sign(F.ChoiceRun(t-1))==c));
 F.TargetRun(t)=s*(1+abs(F.TargetRun(t-1))*(sign(F.TargetRun(t-1))==s));
end
assert(max(abs(F.Choice(:)-F.Win(:)-F.Loss(:)))<1e-10);
assert(max(abs(F.Target(:)-F.Win(:)+F.Loss(:)))<1e-10);
assert(isequal(F.ChoiceLag(:,1),D.LagChoice));
assert(isequal(F.TargetLag(:,1),D.LagTarget));
end
