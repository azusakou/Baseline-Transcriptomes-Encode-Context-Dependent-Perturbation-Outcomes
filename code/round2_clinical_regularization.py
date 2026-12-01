"""Nested-C clinical sensitivity with independently fitted inner-fold encoders."""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
import torch
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score,average_precision_score
from ispy2_treatment_arm_adjustment import obs,rank_fit,fitenc,ARM_ALIASES
HERE=Path(__file__).resolve().parent

def main(args):
 torch.set_num_threads(1)
 weights=pd.read_csv(args.project_root/'results/intrinsic_fate_axis_mapper_stability/intrinsic_fate_axis_weights.tsv',sep='\t')
 selected=weights.assign(ab=weights.coefficient.abs()).sort_values('ab',ascending=False).groupby('target').head(20).feature.unique().tolist()
 allfeat=weights.feature.unique().tolist();scores=[];choices=[];predictions=[];metrics=[];intervals=[];audit=[]
 for cohort in ['ispy2','beataml']:
  ref=pd.read_csv(args.data_dir/'clinical_predictions.tsv',sep='\t')
  base=ref[(ref.cohort==cohort)&(ref.model=='PFE')].copy().reset_index(drop=True)
  path=args.source_root/('staged/gse194040/ispy2_pretreatment_expression.h5ad' if cohort=='ispy2' else 'staged/aml_ohsu_2022/beataml_multiomics.h5ad')
  meta=obs(path).loc[base.cell_id].copy();y=base.outcome.to_numpy(int);groups=base.patient.to_numpy();foldid=base.fold.to_numpy()
  aa=pd.read_parquet(args.source_root/f'processed/axes/{cohort}_axes.parquet').set_index('cell_id').loc[base.cell_id]
  common=[f for f in allfeat if f in aa];selected_here=[common.index(f) for f in selected if f in common];raw=aa[common].to_numpy(float)
  cats=['hr','her2','arm'] if cohort=='ispy2' else ['ELN2017'];nums=[] if cohort=='ispy2' else ['AGE_AT_DIAGNOSIS']
  cd=meta[cats+nums].copy()
  for c in cats:cd[c]=cd[c].astype(str).replace({'nan':'unknown','<NA>':'unknown'})
  if cohort=='ispy2':cd['arm']=cd.arm.replace(ARM_ALIASES)
  for c in nums:cd[c]=pd.to_numeric(cd[c],errors='coerce')
  def fold_features(tr,te,seed):
   assert not set(groups[tr])&set(groups[te])
   rr=rank_fit(raw[tr],raw[te]);features=[]
   for r in rr:
    potentials=[]
    for _,w in weights.groupby('target',sort=True):
     w=w[w.feature.isin(common)];ix=[common.index(v) for v in w.feature]
     potentials.append(((r[:,ix]-w.rank_reference_mean.to_numpy())/w.rank_reference_scale.to_numpy())@w.coefficient.to_numpy()+w.intercept.iloc[0])
    features.append(np.column_stack([r[:,selected_here],*potentials]))
   tx,vx=rank_fit(*features);sc=StandardScaler().fit(tx);tx,vx=sc.transform(tx),sc.transform(vx)
   net=fitenc(tx,y[tr],seed)
   with torch.no_grad():tz=net(torch.tensor(tx,dtype=torch.float32)).numpy();vz=net(torch.tensor(vx,dtype=torch.float32)).numpy()
   parts=[('cat',OneHotEncoder(handle_unknown='ignore',sparse_output=False),cats)]
   if nums:parts.append(('num',make_pipeline(SimpleImputer(add_indicator=True),StandardScaler()),nums))
   ct=ColumnTransformer(parts);tc,vc=ct.fit_transform(cd.iloc[tr]),ct.transform(cd.iloc[te])
   return {'clinical':(tc,vc),'clinical_plus_PFE':(np.column_stack([tc,tz]),np.column_stack([vc,vz]))}
  grid=[.002,.02,.2,2.,20.];models=['clinical','clinical_plus_PFE'];pp={m:np.zeros(len(y)) for m in models};fixed={m:np.zeros(len(y)) for m in models}
  for fold in sorted(np.unique(foldid)):
   tr=np.flatnonzero(foldid!=fold);te=np.flatnonzero(foldid==fold)
   inner=StratifiedGroupKFold(3,shuffle=True,random_state=20261201+int(fold));sums={m:np.zeros(len(grid)) for m in models}
   for innerfold,(it,iv) in enumerate(inner.split(raw[tr],y[tr],groups[tr]),1):
    designs=fold_features(tr[it],tr[iv],20261201+int(fold)*10+innerfold)
    for model,(xt,xv) in designs.items():
     for j,c in enumerate(grid):
      p=LogisticRegression(C=c,max_iter=2000).fit(xt,y[tr[it]]).predict_proba(xv)[:,1];v=roc_auc_score(y[tr[iv]],p);sums[model][j]+=v/3
      scores.append(dict(cohort=cohort,outer_fold=fold,inner_fold=innerfold,model=model,C=c,auroc=v))
   designs=fold_features(tr,te,20260713+int(fold))
   for model,(xt,xv) in designs.items():
    c=grid[int(np.argmax(sums[model]))];choices.append(dict(cohort=cohort,outer_fold=fold,model=model,selected_C=c,inner_mean_auroc=float(max(sums[model]))))
    pp[model][te]=LogisticRegression(C=c,max_iter=2000).fit(xt,y[tr]).predict_proba(xv)[:,1]
    fixed[model][te]=LogisticRegression(C=.2,max_iter=2000).fit(xt,y[tr]).predict_proba(xv)[:,1]
   print(cohort,'outer fold',fold,'completed',flush=True)
  for model in models:
   for i in range(len(y)):predictions.append(dict(cohort=cohort,patient=groups[i],fold=foldid[i],outcome=y[i],model=model,predicted=pp[model][i],fixed_C_prediction=fixed[model][i]))
   metrics.append(dict(cohort=cohort,model=model,n=len(y),auroc=roc_auc_score(y,pp[model]),AP=average_precision_score(y,pp[model]),fixed_C_auroc=roc_auc_score(y,fixed[model])))
   if cohort=='ispy2':
    reference=pd.read_csv(args.data_dir/'ispy2_arm_adjustment_predictions.tsv',sep='\t',dtype={'patient':str});reference=reference[reference.model==('hr_her2_plus_arm' if model=='clinical' else 'hr_her2_plus_arm_plus_PFE')].set_index('patient').loc[groups]
   else:reference=ref[(ref.cohort==cohort)&(ref.model==model)].set_index('patient').loc[groups]
   delta=np.max(np.abs(reference.predicted.to_numpy()-fixed[model]));assert delta<1e-10,(cohort,model,delta)
   audit.append(dict(cohort=cohort,model=model,max_fixed_C_prediction_difference=delta))
  rng=np.random.default_rng(20261201);vals=[]
  for _ in range(2000):
   ids=rng.integers(len(y),size=len(y))
   if len(np.unique(y[ids]))<2:continue
   vals.append(roc_auc_score(y[ids],pp['clinical_plus_PFE'][ids])-roc_auc_score(y[ids],pp['clinical'][ids]))
  lo,hi=np.quantile(vals,[.025,.975]);intervals.append(dict(cohort=cohort,increment=roc_auc_score(y,pp['clinical_plus_PFE'])-roc_auc_score(y,pp['clinical']),ci_low=lo,ci_high=hi))
 for n,v in [('metrics',metrics),('inner_scores',scores),('selected_C',choices),('predictions',predictions),('paired_intervals',intervals),('fixed_model_fidelity',audit)]:pd.DataFrame(v).to_csv(args.output_dir/f'round2_clinical_C_{n}.tsv',sep='\t',index=False)
 print(pd.DataFrame(metrics).to_string(index=False));print(pd.DataFrame(intervals).to_string(index=False))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--project-root',type=Path,default=HERE.parent);ap.add_argument('--source-root',type=Path,default=Path('source_data'));ap.add_argument('--data-dir',type=Path,default=HERE.parent/'results');ap.add_argument('--output-dir',type=Path,default=HERE.parent/'reproduced/round2');a=ap.parse_args();a.output_dir.mkdir(parents=True,exist_ok=True);main(a)
