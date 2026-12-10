from pathlib import Path
import json,sys
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'health_disease_prediction'))
from predict import predict
x=pd.read_csv(root/'Mock_data/genus_relative.csv',index_col=0);h=pd.read_csv(root/'Mock_data/metadata.csv',index_col=0)
m=json.loads((root/'results/feature_sets.json').read_text())
for name in m['active']:
    expected=pd.read_csv(root/f'results/predictions_{name}.csv',index_col=0)
    target=pd.read_csv(root/f'results/regression_predictions_{name}.csv',index_col=0)
    xx=x.loc[expected.index];hh=h.loc[expected.index]
    c,r=predict(root/'results'/f'bundle_{name}',xx,hh)
    np.testing.assert_allclose(c,expected,rtol=1e-6,atol=1e-6)
    np.testing.assert_allclose(r,target,rtol=1e-6,atol=1e-6)
    cc,rr=predict(root/'results'/f'bundle_{name}',xx.iloc[:,::-1],hh.iloc[::-1,::-1])
    np.testing.assert_allclose(cc,c,rtol=0,atol=0);np.testing.assert_allclose(rr,r,rtol=0,atol=0)
    bad=hh.copy();bad['sex']='UNSEEN'
    bad_numeric=hh.copy();bad_numeric['smoking']=2
    for a,b in [(xx.drop(columns=xx.columns[0]),hh),(xx,hh.drop(columns='age')),(xx,bad),(xx,bad_numeric)]:
        try:predict(root/'results'/f'bundle_{name}',a,b)
        except ValueError:pass
        else:raise AssertionError('Invalid input accepted')
print('PASS: saved-model predictions, column alignment and strict input validation.')
