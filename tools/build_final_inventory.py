"""Build anonymous publication input tables from exact A2 result archives. No fits.
Usage: python build_final_inventory.py /path/to/archives
Requires pandas and numpy. Archives must retain their original filenames.
"""
from pathlib import Path
import sys, zipfile, numpy as np, pandas as pd
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'reference'/'archives'
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent.parent/'outputs'/'rebuilt_reference_inputs';out.mkdir(parents=True,exist_ok=True)
used=set(); rows=[]
def read(z,n):
    used.add((z,n));return pd.read_csv(zipfile.ZipFile(root/z).open(n))
def save(d,n): d.to_csv(out/n,index=False,float_format='%.12g')
def row(section,label,v,lo,hi,n,kind,source,model='',placement='Main'):
    rows.append(dict(Section=section,Estimand=label,Estimate=v,Lower=lo,Upper=hi,N=n,IntervalType=kind,Source=source,Model=model,Placement=placement))
base='new.zip'; ext='ext.zip'; hist='hist.zip'; boot='bootstrap(1).zip'; hier='hier.zip'; pref='dogs35_trials1813_q9_33_bait1/'
# Overall observed sample counts and anonymous cell-level aggregate distributions.
t=read(base,'01_trials.csv');assert len(t)==1813 and t.Dog.nunique()==35 and t.Correct.sum()==1060
obs=t.groupby('Condition').agg(Dogs=('Dog','nunique'),Trials=('Y','size'),Correct=('Correct','sum'),LeftChoices=('Y','sum'),LeftTargets=('Target',lambda v:(v==1).sum())).reset_index()
obs['Accuracy']=obs.Correct/obs.Trials;obs['LeftFraction']=obs.LeftChoices/obs.Trials;save(obs,'observed_counts.csv')
for _,a in obs.iterrows():
    row('Observed accuracy',a.Condition,a.Accuracy,np.nan,np.nan,a.Trials,'none: trial weighted',base+':01_trials.csv')
    row('Observed left choices',a.Condition,a.LeftFraction,np.nan,np.nan,a.Trials,'none: trial weighted',base+':01_trials.csv')
# Original evidence, modality and uncertainty tables (do not combine CV schemes).
for file,section in [('04_intervals.csv','Original parameter uncertainty'),('07_cv_paired_intervals.csv','Evidence prediction'),('09_equal_ratio_paired_intervals.csv','Equal ratio'),('11_modality_cv_paired_intervals.csv','Modality prediction'),('12_sequence_cv_paired_intervals.csv','Original history prediction'),('10_sequential_paired_parameter_changes.csv','Original history parameter changes')]:
    d=read(base,file);save(d,'original_'+file)
    if file=='04_intervals.csv':
        for _,a in d.iterrows():
            main=(a.Analysis=='Target' and a.Estimand.startswith('Target_')) or (a.Analysis=='Combined' and a.Estimand.startswith('EqualRatioSignal')) or (a.Analysis in ['Q3_all','Complete_three','Matched_Vis_Aud','Matched_Vis_AudVis','Matched_Aud_AudVis'] and ('minus' in a.Estimand or a.Estimand.startswith(('B_','W_'))))
            if main: row(section,a.Estimand,a.PointEstimate,a.P025,a.P975,a.Accepted,'dog bootstrap refits',base+':'+file,a.Analysis)
    elif file=='09_equal_ratio_paired_intervals.csv':
        for _,a in d.iterrows():row(section,a.Modality,a.Difference,a.P025,a.P975,a.Replicates,'dog bootstrap descriptive',base+':'+file,'2v4 minus 1v2')
    elif file=='07_cv_paired_intervals.csv':
        for _,a in d[d.Modality=='All'].iterrows():row(section,a.Alternative,a.LogLossImprovement,a.P025,a.P975,a.Replicates,'paired dog score bootstrap',base+':'+file,a.Reference)
# Stage 1 screening (includes evidence accumulation, lag and decay variants).
for n in ['02_coefficients.csv','03_cv_summary.csv','03_paired_score_differences.csv']:
    save(read('new(1).zip',n),'stage1_'+n)
# Stage 2 full coefficients, diagnostics summaries and all prediction comparisons.
for z,prefix,tag in [(ext,pref,'stage2'),(hist,'','individual')]:
    for name in ['02_coefficients.csv','03_cv_summary.csv','03_paired_score_differences.csv']:
        save(read(z,prefix+name),tag+'_'+name)
    d=read(z,prefix+'02_diagnostics.csv');save(pd.DataFrame([{'Fits':len(d),'Accepted':int(d.Accepted.sum()),'Boundary':int(d.Boundary.sum())}]),tag+'_diagnostic_summary.csv')
# Stage 2 parameter intervals with the same linear percentile convention used in previous review.
b=read(boot,'01_parameter_draws.csv'); bd=read(boot,'01_diagnostics.csv');save(bd.groupby('Model').agg(Fits=('Accepted','size'),Accepted=('Accepted','sum'),Boundary=('Boundary','sum')).reset_index(),'stage2_bootstrap_diagnostics_including_reference.csv')
b=b.merge(bd[['Replicate','Model','Accepted']],on=['Replicate','Model'],validate='many_to_one'); b.loc[b.Accepted!=1,'Estimate']=np.nan
w=b.pivot(index='Replicate',columns=['Model','Parameter'],values='Estimate')
def summarize(s):
    a=s.loc[s.index>0].dropna(); assert len(a)>0
    return [float(s.loc[0]),*np.quantile(a,[.025,.975]),len(a)]
bs=[]
for m,k in w.columns:
    v,l,u,n=summarize(w[m,k]);bs.append([m,k,v,l,u,n])
    if (m,k) in [('H_Runs','AdditionalChoiceRun'),('H_Runs','AdditionalTargetRun'),('H_ChoiceRunOnly','AdditionalChoiceRun'),('Bait_Runs','AdditionalChoiceRun')] or (m=='Bait_Runs' and k.startswith('FirstBaitSide_')) or (m in ['M_Head','M_BrachyAV'] and ('Sensitivity' in k and ('Brachy' in k or 'Dolicho' in k))):row('Stage 2 parameter',k,v,l,u,n,'dog bootstrap refits',boot+':01_parameter_draws.csv',m,'Supplement' if m.startswith('M_') else 'Main')
save(pd.DataFrame(bs,columns=['Model','Parameter','Estimate','Lower','Upper','N']),'stage2_parameter_intervals.csv')
changes=[]
for k,lab in [('Bias_AudVis','AV spatial intercept'),('SD_dog','Dog SD'),('SD_dog_modality','Dog-modality SD')]:
    for ref,alt in [('E_Target','H_Runs'),('H2_ChoiceTarget','H_Runs'),('E_Target','H2_ChoiceTarget')]:
        v,l,u,n=summarize(w[ref,k]-w[alt,k]);changes.append([lab,ref,alt,v,l,u,n]);row('Paired spatial parameter reduction',lab,v,l,u,n,'paired dog bootstrap refits',boot+':01_parameter_draws.csv',ref+' minus '+alt)
save(pd.DataFrame(changes,columns=['Label','Reference','Alternative','Estimate','Lower','Upper','N']),'paired_bias_reductions.csv')
contrasts=[]
for m in ['H2_ChoiceTarget','H_ChoiceRunOnly','H_Runs','Bait_Runs','H_DualDecay60']:
    q='TargetTrace_equiv_CorrectnessWeightedChoice' if m=='H_DualDecay60' else 'PreviousTarget_equiv_ChoiceCorrect'
    c='ChoiceTrace' if m=='H_DualDecay60' else 'PreviousChoice'
    for lab,s in [('Correct',w[m,c]+w[m,q]),('Incorrect',w[m,c]-w[m,q]),('Incorrect minus correct',-2*w[m,q])]:
        v,l,u,n=summarize(s);contrasts.append([m,lab,v,l,u,n]);row('Correctness contrast',lab,v,l,u,n,'paired dog bootstrap refits',boot+':01_parameter_draws.csv',m)
for a in ['Aud','AudVis']:
    v,l,u,n=summarize(w['Bait_Runs','FirstBaitSide_Vis']-w['Bait_Runs','FirstBaitSide_'+a]);row('Baiting contrast','Visual minus '+a,v,l,u,n,'paired dog bootstrap refits',boot+':01_parameter_draws.csv','Bait_Runs')
save(pd.DataFrame(contrasts,columns=['Model','Contrast','Estimate','Lower','Upper','N']),'outcome_contrasts.csv')
# Descriptive run bins: no identifiers exported. Exact counts recovered from per-cell proportions.
d=read(hist,'01_run_bins.csv');d=d[d.N>0].copy();d['RepeatN']=np.rint(d.N*d.RepeatFraction).astype(int);g=d.groupby(['RunBin4Plus','TargetOpposesPreviousChoice'])[['N','RepeatN']].sum().reset_index();g['RepeatFraction']=g.RepeatN/g.N;assert g.N.sum()==1752;save(g,'run_bins.csv')
for _,a in g.iterrows():row('Run descriptives',f'Run {int(a.RunBin4Plus)} (4=4+), target opposes={int(a.TargetOpposesPreviousChoice)}',a.RepeatFraction,np.nan,np.nan,a.N,'none: trial-weighted',hist+':01_run_bins.csv')
# Figure 4: matched comparisons within history validation; all references are immediate history.
comparisons=[]
for z,pre,ref,alt,label in [(ext,pref,'H2_ChoiceTarget','H_TargetRunOnly','Target runs'),(ext,pref,'H2_ChoiceTarget','H_Runs','Both run types'),(ext,pref,'H2_ChoiceTarget','H_ChoiceRunOnly','Choice runs'),(hist,'','I_Immediate','I_Base','Choice runs + bait control')]:
    d=read(z,pre+'03_paired_score_differences.csv');a=d[(d.Reference==ref)&(d.Model==alt)&(d.Modality=='All')].iloc[0];comparisons.append([label,ref,alt,a.LogLossReduction,a.Lower95,a.Upper95]);row('Chronological prediction',label,a.LogLossReduction,a.Lower95,a.Upper95,5000,'paired dog score bootstrap',z+':'+pre+'03_paired_score_differences.csv',ref+' vs '+alt)
save(pd.DataFrame(comparisons,columns=['Label','Reference','Alternative','Estimate','Lower','Upper']),'history_contrasts.csv')
for ref,alt in [('I_Static','I_Base')]:
    d=read(hist,'03_paired_score_differences.csv');a=d[(d.Reference==ref)&(d.Model==alt)&(d.Modality=='All')].iloc[0];row('Chronological prediction','Bait-adjusted extended vs static',a.LogLossReduction,a.Lower95,a.Upper95,5000,'paired dog score bootstrap',hist+':03_paired_score_differences.csv',ref+' vs '+alt)
# Final hierarchical recovery: all individual simulation gains, plus summaries and behavioural profiles.
rs=[]; ps=[]; gains=[]
for case in ['Static','StaticMid','StaticHigh','Runs']:
    d=read(hier,case+'/03_summary.csv');d=d[d.ExcludeBoundary==0].copy();d.insert(0,'Scenario',case);rs.append(d)
    for _,a in d.iterrows():row('Hierarchical recovery',case+' '+a.Method,a.MeanGain,a.P025Gain,a.P975Gain,a.Accepted,'central 95% simulation range',hier+':'+case+'/03_summary.csv',a.Method,'Main' if a.Method=='Free' else 'Supplement')
    d=read(hier,case+'/03_profile_comparison.csv');d.insert(0,'Scenario',case);ps.append(d)
    d=read(hier,case+'/02_recovery.csv');assert len(d)==100 and d.FreeAccepted.sum()==100;d.insert(0,'Scenario',case);gains.append(d)
save(pd.concat(rs),'hierarchical_recovery_summary.csv');save(pd.concat(ps),'hierarchical_profile_comparison.csv');save(pd.concat(gains),'hierarchical_recovery_replicates.csv');save(read(hier,'StaticHigh/03_paired_fixed_vs_free.csv'),'hierarchical_fixed_free.csv');save(read(hier,'01_empirical_scores.csv'),'hierarchical_empirical_scores.csv')
# Prior recovery frameworks, kept separate from final hierarchical results.
for z,cases,tag in [('rec.zip',['Static','StaticLow','StaticHigh','StaticSlope','Runs'],'fixed_regularisation'),('res(20261130-010100).zip',['HMMWeak','HMMStrong'],'hmm')]:
    a=[]
    for case in cases:
        d=read(z,case+'/03_summary.csv');d.insert(0,'Scenario',case);a.append(d)
    save(pd.concat(a),tag+'_recovery_summary.csv');save(read(z,'01_empirical_scores.csv'),tag+'_empirical_scores.csv')
save(pd.DataFrame(rows),'results_inventory.csv');save(pd.DataFrame(sorted(used),columns=['Archive','Member']),'source_manifest.csv')
print(f'{len(rows)} inventory records, {len(used)} source members; all outputs in {out}')
