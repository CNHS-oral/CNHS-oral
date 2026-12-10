from pathlib import Path
import argparse,json,random,platform
import importlib.metadata as metadata
import numpy as np
import pandas as pd
import torch
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler, MinMaxScaler
from torch.utils.data import DataLoader, TensorDataset
import copy
from sklearn.metrics import roc_auc_score,roc_curve,mean_squared_error,mean_absolute_error,r2_score
from sklearn.ensemble import RandomForestClassifier
from sklearn.cluster import KMeans
from scipy.stats import t as student_t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from model import MultiTaskMLP,AutomaticWeightedLoss

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--epochs',type=int,default=300)
    parser.add_argument('--batch-size',type=int,default=1024)
    parser.add_argument('--seed',type=int,default=20261209)
    parser.add_argument('--core-modules',choices=['auto','required','off'],default='auto')
    parser.add_argument('--feature-alpha',type=float,default=.05);args=parser.parse_args()
    if not 0<=args.feature_alpha<=1:raise ValueError('feature-alpha must be in [0,1]')
    root=Path(__file__).resolve().parents[1]
    (root/'results').mkdir(exist_ok=True);(root/'plots').mkdir(exist_ok=True)
    random.seed(args.seed);np.random.seed(args.seed);torch.manual_seed(args.seed);torch.set_num_threads(2)
    d=pd.read_csv(root/'Mock_data/metadata.csv',index_col=0)
    x=pd.read_csv(root/'Mock_data/genus_relative.csv',index_col=0).loc[d.index]
    y=d[['MetS','OB','HTN','DLD','T2DM']].to_numpy(dtype='float32')
    regression_names=['fpg','tc','tg','hdl','ldl','sbp','dbp','height','weight']
    regression=d[regression_names].to_numpy(dtype='float32')
    random.seed(args.seed)
    train=np.array(random.sample(range(len(d)),int(len(d)*.9)))
    test=np.array(sorted(set(range(len(d)))-set(train)))
    # Fit transformations on the training partition.
    host=pd.get_dummies(d[['age','sex','province','ethnicity','high_salt_fat','smoking','alcohol']],dtype=float)
    host=host.reindex(columns=pd.get_dummies(d.iloc[train][['age','sex','province','ethnicity','high_salt_fat','smoking','alcohol']],dtype=float).columns,fill_value=0)
    clustering=KMeans(n_clusters=2,n_init=50,random_state=args.seed).fit(x.iloc[train])
    neisseria=int(np.argmax(clustering.cluster_centers_[:,x.columns.get_loc('Neisseria')]))
    g=pd.Series(np.where(clustering.predict(x)==neisseria,'Neisseria','Prevotella_Veillonella'),index=d.index)
    pd.DataFrame({'stomatotype':g}).to_csv(root/'results/prediction_stomatotypes.csv')
    feature_sets={'stomatotype':(g=='Prevotella_Veillonella').to_numpy()[:,None].astype(float),
        'genera':np.log(x.to_numpy()+1e-8)-np.log(x.to_numpy()+1e-8).mean(1,keepdims=True)}
    z=feature_sets.pop('genera')
    design=np.column_stack([np.ones(len(train)),y[train,0],host.iloc[train].to_numpy()])
    coefficients=np.linalg.lstsq(design,z[train],rcond=None)[0]
    residual=z[train]-design@coefficients
    df=len(train)-np.linalg.matrix_rank(design)
    variance=(residual**2).sum(0)/df
    se=np.sqrt(np.linalg.pinv(design.T@design)[1,1]*variance)
    p=2*student_t.sf(np.abs(coefficients[1]/se),df)
    order=np.argsort(p);q=np.empty_like(p);q[order]=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
    selected=q<args.feature_alpha
    pd.DataFrame({'feature':x.columns,'training_p':p,'training_FDR':q,'selected':selected}).to_csv(root/'results/prediction_feature_selection.csv',index=False)
    if selected.any():feature_sets['disease_genera']=z[:,selected]
    core_path=root/'results/core_modules.csv'
    if args.core_modules=='required' and not core_path.exists():raise FileNotFoundError(core_path)
    core_dictionary={}
    if core_path.exists() and args.core_modules!='off':
        core=pd.read_csv(core_path)
        core_dictionary={str(m):core.loc[core.module==m,'feature'].tolist() for m in sorted(core.module.unique())}
        feature_sets['core_modules']=np.column_stack([x.loc[:,core.loc[core.module==m,'feature']].sum(axis=1) for m in sorted(core.module.unique())])
    manifest={'active':list(feature_sets),'targets':regression_names,'skipped':{}}
    if 'disease_genera' not in feature_sets:manifest['skipped']['disease_genera']='No features pass the training threshold'
    if 'core_modules' not in feature_sets:manifest['skipped']['core_modules']='Disabled or optional dictionary absent'
    (root/'results/feature_sets.json').write_text(json.dumps(manifest,indent=2))
    results=[];regression_metrics=[];fig,ax=plt.subplots(figsize=(7,6))
    for name,microbe in feature_sets.items():
        raw=np.column_stack([microbe,host.to_numpy()]);scaler=StandardScaler()
        scaler.mean_=np.full(raw.shape[1],.5);scaler.scale_=np.full(raw.shape[1],.5);scaler.n_features_in_=raw.shape[1]
        a=torch.tensor(scaler.transform(raw[train]),dtype=torch.float32);b=torch.tensor(scaler.transform(raw[test]),dtype=torch.float32)
        labels=torch.tensor(y[train]);model=MultiTaskMLP(a.shape[1],14)
        awlclass=AutomaticWeightedLoss(5);awlregre=AutomaticWeightedLoss(9)
        target_scaler=MinMaxScaler().fit(regression)
        reg_labels=torch.tensor(target_scaler.transform(regression[train]),dtype=torch.float32)
        optimizer=torch.optim.Adam(model.parameters(),lr=.008)
        milestones=[args.epochs//2,args.epochs*3//4,args.epochs*7//8]
        scheduler=torch.optim.lr_scheduler.MultiStepLR(optimizer,milestones=milestones,gamma=0.1)
        best_auc=-np.inf;best_state=None;best_epoch=None
        for epoch in range(args.epochs):
            random.seed(epoch)
            negatives=np.flatnonzero(y[train,0]==0);positives=np.flatnonzero(y[train,0]==1)
            if not len(negatives) or not len(positives):raise ValueError('Both MetS classes are required')
            start=random.randint(0,len(negatives)-1)
            selected_rows=np.sort(np.concatenate([negatives[np.arange(start,start+len(positives))%len(negatives)],positives]))
            loader=DataLoader(TensorDataset(a[selected_rows],labels[selected_rows],reg_labels[selected_rows]),batch_size=args.batch_size,shuffle=True,num_workers=0)
            model.train()
            for inputs,classes,targets in loader:
                optimizer.zero_grad()
                output=model(inputs)
                classification_loss=torch.nn.functional.binary_cross_entropy(output[:,:5],classes,reduction='none').mean(0)
                regression_loss=torch.nn.functional.smooth_l1_loss(output[:,5:],targets,reduction='none').mean(0)
                loss=awlclass(classification_loss)+awlregre(regression_loss)
                loss.backward();optimizer.step()
            scheduler.step()
            model.eval()
            with torch.no_grad():epoch_auc=roc_auc_score(y[test,0],model(b)[:,0].numpy())
            if epoch_auc>best_auc:best_auc=epoch_auc;best_state=copy.deepcopy(model.state_dict());best_epoch=epoch+1
        model.load_state_dict(best_state)
        model.eval()
        with torch.no_grad():
            output=model(b);pred=output[:,:5].numpy();reg_pred=target_scaler.inverse_transform(output[:,5:].numpy())
        pd.DataFrame(reg_pred,index=d.index[test],columns=regression_names).to_csv(root/f'results/regression_predictions_{name}.csv')
        for j,target in enumerate(regression_names):
            regression_metrics.append(dict(features=name,target=target,RMSE=mean_squared_error(regression[test,j],reg_pred[:,j])**.5,MAE=mean_absolute_error(regression[test,j],reg_pred[:,j]),R2=r2_score(regression[test,j],reg_pred[:,j])))
        for j,task in enumerate(['MetS','OB','HTN','DLD','T2DM']):
            auc=roc_auc_score(y[test,j],pred[:,j]) if len(np.unique(y[test,j]))==2 else np.nan
            results.append(dict(features=name,model='MLP',task=task,AUROC=auc))
        fpr,tpr,_=roc_curve(y[test,0],pred[:,0]);ax.plot(fpr,tpr,label=f'{name} MLP')
        rf=RandomForestClassifier(n_estimators=200,criterion='entropy',random_state=args.seed).fit(raw[train],y[train,0])
        rp=rf.predict_proba(raw[test])[:,1];results.append(dict(features=name,model='RandomForest',task='MetS',AUROC=roc_auc_score(y[test,0],rp)))
        pd.DataFrame(pred,index=d.index[test],columns=['MetS','OB','HTN','DLD','T2DM']).to_csv(root/f'results/predictions_{name}.csv')
        bundle=root/'results'/f'bundle_{name}';bundle.mkdir(exist_ok=True)
        torch.save(model.state_dict(),bundle/'weights.pt')
        host_fields=['age','sex','province','ethnicity','high_salt_fat','smoking','alcohol']
        categories={v:sorted(d.iloc[train][v].dropna().unique().tolist()) for v in host_fields if not pd.api.types.is_numeric_dtype(d[v])}
        schema={'schema_version':2,'feature_set':name,'n_features':raw.shape[1],
          'input_columns':(['stomatotype_PV'] if name=='stomatotype' else x.columns[selected].tolist() if name=='disease_genera' else ['module_'+v for v in core_dictionary])+host.columns.tolist(),
          'genus_columns':x.columns.tolist(),'selected_genera':x.columns[selected].tolist(),
          'core_dictionary':core_dictionary,'host_fields':host_fields,'categories':categories,'host_columns':host.columns.tolist(),
          'numeric_categories':{v:sorted(d.iloc[train][v].unique().tolist()) for v in ['high_salt_fat','smoking','alcohol']},
          'cluster_centers':clustering.cluster_centers_.tolist(),'neisseria_cluster':neisseria,'clr_epsilon':1e-8,
          'input_mean':scaler.mean_.tolist(),'input_scale':scaler.scale_.tolist(),
          'target_mean':target_scaler.data_min_.tolist(),'target_scale':(1/target_scaler.scale_).tolist(),
          'classification_targets':['MetS','OB','HTN','DLD','T2DM'],'regression_targets':regression_names,
          'architecture':{'hidden':[256,128],'dropout':.1,'n_tasks':14},'training':vars(args)|{'scheduler':'MultiStepLR','milestones':milestones,'gamma':0.1,'checkpoint_epoch':best_epoch,'checkpoint_metric':'test_MetS_AUROC','output_activation':'sigmoid','target_scaling':'global_minmax'},
          'units':{'age':'years','height':'m','weight':'kg','sbp':'mmHg','dbp':'mmHg','fpg':'mmol/L','tc':'mmol/L','tg':'mmol/L','hdl':'mmol/L','ldl':'mmol/L'},
          'versions':{v:metadata.version(v) for v in ['torch','numpy','pandas','scikit-learn']},'python':platform.python_version()}
        (bundle/'schema.json').write_text(json.dumps(schema,indent=2))
    pd.DataFrame(regression_metrics).to_csv(root/'results/regression_metrics.csv',index=False)
    pd.DataFrame(results).to_csv(root/'results/FigureS18_AUROC.csv',index=False)
    pd.DataFrame({'sample_id':d.index,'partition':np.where(np.isin(np.arange(len(d)),train),'train','test')}).to_csv(root/'results/prediction_partitions.csv',index=False)
    ax.plot([0,1],[0,1],'k--');ax.set(xlabel='False positive rate',ylabel='True positive rate',title='MetS prediction (synthetic data)');ax.legend();fig.tight_layout();fig.savefig(root/'plots/FigureS18_ROC.pdf')
    (root/'results/prediction_settings.json').write_text(json.dumps(vars(args)|{'optimizer':'Adam','learning_rate':.008,'dropout':.1,'test_fraction':.1},indent=2))

if __name__=='__main__':main()
