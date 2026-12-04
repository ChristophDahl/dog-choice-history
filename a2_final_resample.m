function T=a2_final_resample(D,draw)
% Each copy of a resampled dog is a distinct random-effect cluster.
parts=cell(numel(draw),1);for j=1:numel(draw),A=D(D.Dog==draw(j),:);assert(~isempty(A),'Unknown bootstrap dog');A.Dog=repmat("Boot_"+string(j),height(A),1);parts{j}=A;end;T=vertcat(parts{:});
end
