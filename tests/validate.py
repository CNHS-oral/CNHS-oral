from pathlib import Path
import ast,json
import pandas as pd
root=Path(__file__).resolve().parents[1]
for p in root.rglob('*.py'):ast.parse(p.read_text(encoding='utf-8'))
assert not (root/'data_preparation').exists()
d=pd.read_csv(root/'Mock_data/metadata.csv',index_col=0)
assert d.index.str.startswith('SIM').all()
p=pd.read_csv(root/'results/prediction_partitions.csv')
train=set(p.loc[p.partition=='train','sample_id']);test=set(p.loc[p.partition=='test','sample_id'])
assert not train&test and train|test==set(d.index)
r=pd.read_csv(root/'results/regression_metrics.csv')
m=json.loads((root/'results/feature_sets.json').read_text())
expected={(f,t) for f in m['active'] for t in m['targets']}
actual=list(zip(r.features,r.target))
assert len(actual)==len(set(actual)) and set(actual)==expected
assert r[['RMSE','MAE','R2']].notna().all().all()
print('PASS: Python syntax, synthetic inputs, train/test separation and feature-set-specific regression metrics.')
