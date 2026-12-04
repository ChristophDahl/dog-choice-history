"""Check the frozen dataset, archived acceptance diagnostics and rebuilt tables."""
from pathlib import Path
import hashlib
import subprocess
import sys
import tempfile
import zipfile
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
D = pd.read_csv(ROOT/'data/snapshot/quantity_trials_enriched.csv')
S = pd.read_csv(ROOT/'data/snapshot/01_all_scheduled_trials.csv')
M = pd.read_csv(ROOT/'data/cleaned/dog_metadata.csv')
T = pd.read_csv(ROOT/'data/cleaned/trials_clean.csv')
assert len(D)==1813 and len(S)==len(T)==1830 and len(M)==35
assert D.Dog.nunique()==35 and D.groupby(['Dog','Condition']).ngroups==61
assert D.Correct.sum()==1060 and S.ValidChoice.sum()==1813
assert D.Dog.str.fullmatch(r'P\d{3}').all() and set(D.Dog)==set(M.Dog)
assert not D.duplicated(['Dog','Condition','Trial']).any()
assert D.SourceTrial.is_unique and S.SourceTrial.is_unique
J=D.merge(T,left_on='SourceTrial',right_on='SourceRow',validate='one_to_one',suffixes=('','_clean'))
for a,b in [('Dog','Dog_clean'),('Condition','Condition_clean'),('Trial','Trial_clean'),('Y','ChoiceDogLeft'),('Target','TargetDogSigned'),('Correct','Correct_clean'),('Small','Small_clean'),('Large','Large_clean')]:
    assert (J[a]==J[b]).all(), (a,b)
assert np.allclose(D.Evidence,np.log2(D.LeftQuantity/D.RightQuantity))
assert (D.Correct==(D.Y==(D.Target==1))).all()
assert D.Fold.value_counts().to_dict()=={1:484,2:483,3:423,4:423}
D=D.sort_values(['Dog','Condition','Trial']); lag=D.groupby(['Dog','Condition']).Trial.diff().eq(1)
assert lag.sum()==1752 and (lag&(D.Trial>10)).sum()==1203
reset=lag&~D.Trial.isin([11,21]); assert reset.sum()==1631 and (reset&(D.Trial>10)).sum()==1082
assert (lag==D.PreviousY.notna()).all()
print('PASS: dataset, ID joins, quantities, folds, chronology, scheduled-break counts.')

def read(archive,member):
    with zipfile.ZipFile(ROOT/'reference/archives'/archive) as z:
        return pd.read_csv(z.open(member))
for a,m,total,accepted in [('new.zip','02_fit_diagnostics.csv',2211,2211),('bootstrap(1).zip','01_diagnostics.csv',1608,1603),('sens.zip','02_diagnostics.csv',18,18),('sens.zip','bootstrap_B200/diagnostics.csv',600,600)]:
    d=read(a,m);assert len(d)==total and d.Accepted.sum()==accepted and d.Boundary.sum()==0
h=0
for g in ['Static','StaticMid','StaticHigh','Runs']:
    d=read('hier.zip',g+'/02_recovery.csv'); assert len(d)==100; h+=len(d)
assert h==400
print('PASS: archived bootstrap and break acceptance counts; 400 recovery datasets.')
with tempfile.TemporaryDirectory() as out:
    subprocess.run([sys.executable,str(ROOT/'tools/build_final_inventory.py'),str(ROOT/'reference/archives'),out],check=True)
    files=sorted((ROOT/'reference/publication_final_inputs').glob('*.csv'))
    assert {f.name for f in files}=={f.name for f in Path(out).glob('*.csv')}
    for f in files:
        pd.testing.assert_frame_equal(pd.read_csv(f),pd.read_csv(Path(out)/f.name),check_dtype=False,rtol=1e-9,atol=1e-10)
    print(f'PASS: all {len(files)} archived publication input tables reproduced.')
print('These tests verify archived outputs, not a new MATLAB model fit.')
