function [lo,hi,ready]=a2_final_interval(v,B,complete)
v=sort(v(isfinite(v)));lo=nan;hi=nan;ready=complete&&B>0&&numel(v)>=100&&numel(v)/B>=.95;
if ready,lo=q(v,.025);hi=q(v,.975);end
end
function y=q(v,p)
x=1+(numel(v)-1)*p;k=floor(x);j=ceil(x);y=v(k)+(x-k)*(v(j)-v(k));
end
