function run_a2_final_uncertainty_checks(workspace,evidenceDir,modalityDir,sequenceDir)
root=fileparts(mfilename('fullpath'));
if nargin<1||isempty(workspace),workspace=fullfile(root,'outputs','recompute','all');end
if nargin<2,evidenceDir='';end;if nargin<3,modalityDir='';end;if nargin<4,sequenceDir='';end
addpath(fullfile(workspace,'shared'),fullfile(workspace,'combined_analysis','programs'));
[D,P,~,~,~,~,SP,MP]=a2_final_inputs(workspace,evidenceDir,modalityDir,sequenceDir);
% Verify resampling copies full trajectories rather than reconstructing lags.
dogs=unique(D.Dog);N=numel(dogs);T=a2_final_resample(D,[dogs(1);dogs(1);dogs(2)]);
a=T(T.Dog=="Boot_1",:);b=T(T.Dog=="Boot_2",:);cols=setdiff(T.Properties.VariableNames,{'Dog'},'stable');assert(isequaln(a(:,cols),b(:,cols)),'Duplicated trajectory changed');
assert(all(T.LagChoice(T.LagEligible).*(2*T.LagCorrect(T.LagEligible)-1)==T.LagTarget(T.LagEligible)));
assert(numel(unique(T.Dog))==3);
lev=["Vis";"Aud";"AudVis"];sets={1:3,1:3,1:3,[1 2],[1 3],[2 3],1:3,1:3,1:3,1:3,1:3};sm=[0 1 2 5];
for k=1:11
 L=lev(sets{k}(:));Q=D;
 if k>=4&&k<=7
  keep=false(N,1);for j=1:N,keep(j)=all(ismember(L,D.Condition(D.Dog==dogs(j))));end
  Q=D(ismember(D.Dog,dogs(keep))&ismember(D.Condition,L),:);
 end
 if k==1,X=a2_evidence_design(Q,4,false,L);elseif k==2,X=a2_evidence_design(Q,1,false,L);elseif k<=7,X=bdq_design(Q,3,L);else,X=a2_sequence_design(Q,sm(k-7));end
 assert(rank(X)==size(X,2),'Rank deficient full-data design %d',k);
end
[l,h,r]=a2_final_interval(1:100,100,true);assert(r&&abs(l-3.475)<1e-10&&abs(h-97.525)<1e-10);
[l,h,r]=a2_final_interval(1:99,100,true);assert(~r&&isnan(l)&&isnan(h));
fprintf('A2 final uncertainty checks passed: %d dogs, %d valid choices, %d transitions.\n',N,height(D),sum(D.LagEligible));
fprintf('Verified prediction rows: evidence %d; modality %d; sequence %d.\n',height(P),height(MP),height(SP));
end
