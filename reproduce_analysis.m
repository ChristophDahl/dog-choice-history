function reproduce_analysis(stage)
% Run stages separately (recommended). 'all' executes the complete sequence.
% Full runs can be expensive. Do not mix reference results with recomputation.
if nargin<1,stage='all';end
names={'baseline','sequence','uncertainty','extended','bootstrap','individual','recovery','break'};
assert(strcmp(stage,'all')||any(strcmp(stage,names)),'Unknown analysis stage.');
workspace=setup_repository('recompute');
if any(strcmp(stage,{'all','baseline'}))
    run_a2_evidence_checks;
    run_quantity_modality(0,fullfile(workspace,'data','derived','quantity_standardized_v4.csv'),9,33);
    run_a2_evidence(9,33);
end
if any(strcmp(stage,{'all','sequence'})),run_a2_sequential(workspace,9,33);end
if any(strcmp(stage,{'all','uncertainty'})),run_a2_final_uncertainty(200,workspace,9,33);end
if any(strcmp(stage,{'all','extended'}))
    run_a2_extended(workspace,true,false,9,33);
    run_a2_stage2(workspace,true,true,9,33);
end
if any(strcmp(stage,{'all','bootstrap'}))
    labels=["E_Target";"H2_ChoiceTarget";"H_Runs";"H_ChoiceRunOnly";"H_DualDecay60";"Bait_Runs";"M_Head";"M_BrachyAV"];
    run_a2_stage2_bootstrap(labels,200,workspace,true,true);
end
if any(strcmp(stage,{'all','individual'})),run_a2_individual_history(workspace,true,true,9,33);end
if any(strcmp(stage,{'all','recovery'}))
    run_a2_recovery_controls(100,workspace,true,["Static","StaticLow","StaticHigh","StaticSlope","Runs"],false,1000);
    run_a2_recovery_controls(100,workspace,true,["HMMWeak","HMMStrong"],true,1000);
    run_a2_hierarchical_recovery(100,workspace,true,[],true,9,33);
end
if any(strcmp(stage,{'all','break'})),run_a2_break_sensitivity(workspace,200,9,33);end
end
