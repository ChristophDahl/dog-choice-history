function run_a2_workspace_audit
root=fileparts(mfilename('fullpath'));a=fullfile(root,'data','analysis');D=readtable(fullfile(a,'quantity_trials_enriched.csv'),'TextType','string');T=readtable(fullfile(root,'data','derived','01_detection_trials.csv'),'TextType','string');
assert(height(unique(D(:,{'Dog','Condition','Trial'})))==height(D));assert(numel(unique(D.SourceTrial))==height(D));
assert(all(ismember(D.Y,[0 1])&ismember(D.Target,[-1 1])));assert(all(D.Correct==double(D.Y==(D.Target==1))));
assert(all(abs(D.Evidence-log2(D.LeftQuantity./D.RightQuantity))<1e-10));assert(all(D.Difference==D.LeftQuantity-D.RightQuantity));assert(all(D.Difference==D.Target.*(D.Large-D.Small)));
S=readtable(fullfile(root,'data','derived','quantity_standardized_v4.csv'),'TextType','string');assert(isequaln(S,D(:,S.Properties.VariableNames)));
assert(all(ismember(D.Fold,1:4))&&numel(unique(D.Fold))==4);G=unique(D(:,{'Dog','Condition'}));
for f=1:4,assert(all(ismember(unique(D(D.Fold==f,{'Dog','Condition'})),unique(D(D.Fold~=f,{'Dog','Condition'})))));end
assert(all(T.ValidChoice==1&T.Correct==double(T.Target==T.Choice)));
fprintf('A2 master workspace audit passed: %d dogs, %d valid choices, %d dog-modality cells.\n',numel(unique(D.Dog)),height(D),height(G));
end
