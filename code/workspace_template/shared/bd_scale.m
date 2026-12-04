function [s,ds]=bd_scale(t)
% Smooth bounded SD parameterization; limits prevent quadrature pathologies.
p=bd_sig(t);s=.025+5.975*p;ds=5.975*p.*(1-p);
end
