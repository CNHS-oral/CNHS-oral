from pathlib import Path
import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score,roc_curve
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import MinMaxScaler
from xgboost import XGBClassifier
from catboost import CatBoostClassifier
from pytorch_tabnet.tab_model import TabNetClassifier
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parents[1]
(root/'results').mkdir(exist_ok=True);(root/'plots').mkdir(exist_ok=True);seed=20261209;torch.set_num_threads(2)
d=pd.read_csv(root/'Mock_data/metadata.csv',index_col=0)
partition=pd.read_csv(root/'results/prediction_partitions.csv',index_col=0).loc[d.index,'partition']
train=partition=='train';test=~train
x=pd.read_csv(root/'Mock_data/genus_relative.csv',index_col=0).loc[d.index]
g=pd.read_csv(root/'results/prediction_stomatotypes.csv',index_col=0).loc[d.index,'stomatotype']
core=pd.read_csv(root/'results/core_modules.csv')
selection=pd.read_csv(root/'results/prediction_feature_selection.csv')
host=pd.get_dummies(d[['age','sex','province','ethnicity','high_salt_fat','smoking','alcohol']],dtype=float)
host=host.reindex(columns=pd.get_dummies(d.loc[train,['age','sex','province','ethnicity','high_salt_fat','smoking','alcohol']],dtype=float).columns,fill_value=0)
sets={'stomatotype':(g=='Prevotella_Veillonella').to_numpy()[:,None].astype(float),
      'core_modules':np.column_stack([x.loc[:,core.loc[core.module==m,'feature']].sum(axis=1) for m in sorted(core.module.unique())])}
selected=selection.loc[selection.selected,'feature'].tolist()
if selected:sets['disease_genera']=np.log(x[selected].to_numpy()+1e-8)-np.log(x.to_numpy()+1e-8).mean(1,keepdims=True)
rows=[];fig,axes=plt.subplots(1,len(sets),figsize=(5*len(sets),5),squeeze=False)
for j,(name,features) in enumerate(sets.items()):
    raw=np.column_stack([features,host]);scaler=MinMaxScaler((-1,1)).fit(raw[train]);a=scaler.transform(raw[train]).astype('float32');b=scaler.transform(raw[test]).astype('float32')
    y=d.MetS.to_numpy().astype(int)
    models={'RandomForest':RandomForestClassifier(n_estimators=200,criterion='entropy',random_state=seed,n_jobs=2),
      'XGBoost':XGBClassifier(n_estimators=200,learning_rate=.3,random_state=seed,n_jobs=2),
      'CatBoost':CatBoostClassifier(auto_class_weights='SqrtBalanced',random_seed=seed,verbose=False,allow_writing_files=False,thread_count=2),
      'TabNet':TabNetClassifier(n_d=32,n_a=32,n_steps=5,lambda_sparse=1e-3,optimizer_params={'lr':.01},scheduler_params={'step_size':10,'gamma':.8},seed=seed,verbose=0)}
    for model_name,model in models.items():
        if model_name=='TabNet':model.fit(a,y[train],eval_set=[(b,y[test])],eval_metric=['auc'],weights=1,batch_size=128,virtual_batch_size=32,num_workers=0)
        else:model.fit(a,y[train])
        pred=model.predict_proba(b)[:,1];auc=roc_auc_score(y[test],pred)
        rows.append(dict(features=name,model=model_name,AUROC=auc));fpr,tpr,_=roc_curve(y[test],pred);axes[0,j].plot(fpr,tpr,label=f'{model_name} {auc:.3f}')
    axes[0,j].plot([0,1],[0,1],'k--');axes[0,j].set(title=name,xlabel='False positive rate',ylabel='True positive rate');axes[0,j].legend(fontsize=7)
pd.DataFrame(rows).to_csv(root/'results/FigureS18_benchmarks.csv',index=False)
fig.suptitle('Prediction benchmarks (synthetic data)');fig.tight_layout();fig.savefig(root/'plots/FigureS18_benchmarks.pdf')
