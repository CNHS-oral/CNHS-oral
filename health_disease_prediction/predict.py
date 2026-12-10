from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
import torch
from model import MultiTaskMLP

def predict(bundle,genus,host):
    bundle=Path(bundle);s=json.loads((bundle/'schema.json').read_text())
    if s['schema_version']!=2:raise ValueError('Unsupported model schema')
    if genus.index.has_duplicates or host.index.has_duplicates:raise ValueError('Duplicate sample identifiers')
    if set(genus.index)!=set(host.index):raise ValueError('Sample identifiers differ')
    missing=set(s['genus_columns'])-set(genus.columns)
    if missing:raise ValueError('Missing genera: '+str(sorted(missing)))
    missing=set(s['host_fields'])-set(host.columns)
    if missing:raise ValueError('Missing host fields: '+str(sorted(missing)))
    x=genus.loc[:,s['genus_columns']].to_numpy(dtype=float)
    if not np.isfinite(x).all() or (x<0).any() or not np.allclose(x.sum(1),1,atol=1e-6):raise ValueError('Expected finite genus proportions summing to one')
    h=host.loc[genus.index,s['host_fields']].copy()
    if h.isna().any().any():raise ValueError('Missing host values')
    for name,levels in s['numeric_categories'].items():
        if not h[name].isin(levels).all():raise ValueError('Unseen category: '+name)
    for name,levels in s['categories'].items():
        if not h[name].isin(levels).all():raise ValueError('Unseen category: '+name)
        h[name]=pd.Categorical(h[name],categories=levels)
    h=pd.get_dummies(h,dtype=float).reindex(columns=s['host_columns'],fill_value=0)
    if s['feature_set']=='stomatotype':
        centers=np.asarray(s['cluster_centers']);labels=((x[:,None,:]-centers[None,:,:])**2).sum(2).argmin(1)
        microbe=(labels!=s['neisseria_cluster']).astype(float)[:,None]
    elif s['feature_set']=='disease_genera':
        z=np.log(x+s['clr_epsilon']);z-=z.mean(1,keepdims=True)
        microbe=z[:,[s['genus_columns'].index(v) for v in s['selected_genera']]]
    elif s['feature_set']=='core_modules':
        microbe=np.column_stack([genus.loc[:,members].sum(axis=1).to_numpy() for members in s['core_dictionary'].values()])
    else:raise ValueError('Unknown feature set')
    raw=np.column_stack([microbe,h.to_numpy(dtype=float)])
    if not np.isfinite(raw).all():raise ValueError('Nonfinite predictor values')
    a=(raw-np.asarray(s['input_mean']))/np.asarray(s['input_scale'])
    model=MultiTaskMLP(s['n_features'],s['architecture']['n_tasks'])
    model.load_state_dict(torch.load(bundle/'weights.pt',map_location='cpu',weights_only=True));model.eval()
    with torch.no_grad():
        o=model(torch.tensor(a,dtype=torch.float32));prob=o[:,:5].numpy();reg=o[:,5:].numpy().copy()
        reg*=np.asarray(s['target_scale']);reg+=np.asarray(s['target_mean'])
    return pd.DataFrame(prob,index=genus.index,columns=s['classification_targets']),pd.DataFrame(reg,index=genus.index,columns=s['regression_targets'])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--bundle',required=True);p.add_argument('--genus',required=True);p.add_argument('--host',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    c,r=predict(a.bundle,pd.read_csv(a.genus,index_col=0),pd.read_csv(a.host,index_col=0))
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True);c.to_csv(out/'classification.csv');r.to_csv(out/'regression.csv')
