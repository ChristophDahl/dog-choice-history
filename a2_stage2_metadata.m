function [D,M]=a2_stage2_metadata(D,folder)
% Join using original source row, not dog names; check every response.
T=readtable(fullfile(folder,'trials_clean.csv'),'TextType','string');M=readtable(fullfile(folder,'dog_metadata.csv'),'TextType','string');
assert(numel(unique(T.SourceRow))==height(T)&&numel(unique(M.Dog))==height(M));
[ok,j]=ismember(D.SourceTrial,T.SourceRow);assert(all(ok));
assert(all(T.ValidChoice(j)==1)&&all(T.Trial(j)==D.Trial)&&all(string(T.Condition(j))==D.Condition)&&all(T.ChoiceDogLeft(j)==D.Y)&&all(T.TargetDogSigned(j)==D.Target)&&all(T.Small(j)==D.Small)&&all(T.Large(j)==D.Large),'Cleaned trial data disagree with validated workspace');
D.PublicDog=string(T.Dog(j));[ok,k]=ismember(D.PublicDog,string(M.Dog));assert(all(ok));
assert(numel(unique(D.PublicDog))==numel(unique(D.Dog))&&height(unique(D(:,{'Dog','PublicDog'})))==numel(unique(D.Dog)),'Dog ID mismatch');
assert(all(isfinite(M.AgeYears))&&all(ismember(string(M.Sex),["Male","Female"]))&&all(ismember(string(M.HeadShape),["Meso","Brachy","Dolicho"])));
D.AgeZ=(M.AgeYears(k)-mean(M.AgeYears))/std(M.AgeYears);D.Male=double(string(M.Sex(k))=="Male");D.Brachy=double(string(M.HeadShape(k))=="Brachy");D.Dolicho=double(string(M.HeadShape(k))=="Dolicho");D.FCI=M.FCIGroup(k);
% FCI groups 3,5,9 each have >=5 dogs; all remaining groups pooled.
M.FCIAnalysisGroup=repmat("Other",height(M),1);for g=[3 5 9],M.FCIAnalysisGroup(M.FCIGroup==g)=string(g);end
M=M(:,{'Dog','AgeYears','Sex','FCIGroup','HeadShape','FCIAnalysisGroup'});
end
