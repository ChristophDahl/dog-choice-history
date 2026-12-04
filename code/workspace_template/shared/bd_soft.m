function q=bd_soft(z)
q=max(z,0)+log1p(exp(-abs(z)));
end
