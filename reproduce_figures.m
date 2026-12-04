function reproduce_figures
% Rebuild publication figures without running any model optimisation.
root=fileparts(mfilename('fullpath'));
workspace=setup_repository('reference');
out=fullfile(root,'figures','publication_final_a2');
run_a2_final_figures(out,out,workspace,fullfile(workspace,'results','uncertainty_final_v1','archived'),fullfile(root,'reference','publication_final_inputs'));
end
