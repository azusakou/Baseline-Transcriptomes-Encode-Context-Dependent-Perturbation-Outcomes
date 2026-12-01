"""Paired clone comparisons, lineage-specific errors and matched-case survival.

All resamples use released out-of-fold predictions. No model is selected using
held-out outcomes. Source matrices and clinical annotations remain read-only.
"""
from pathlib import Path
import argparse,json,hashlib
import numpy as np
import pandas as pd
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests
from revision_analysis import obs
HERE=Path(__file__).resolve().parent
SEED=20261201

def paired(data, out):
    macro=[];branch=[];annotation=[]
    for ds in ['in_vitro','cytokine']:
      for mode in ['original','day2','day2_undifferentiated']:
        stem=f'larry_{ds}_{mode}'
        t=pd.read_csv(data/(stem+'_targets.tsv'),sep='\t')
        r=pd.read_parquet(data/(stem+'_ridge_predictions.parquet'))
        k=pd.read_parquet(data/(stem+'_knn_predictions.parquet'))
        keys=['target_id','clone_id','fold'];assert r[keys].equals(k[keys])
        t=t.set_index('target_id').loc[r.target_id]
        cols=[c for c in t if c.startswith('p_branch_')]
        pc=[c.replace('p_branch_','pred_') for c in cols]
        y=t[cols].to_numpy();rp=r[pc].to_numpy();kp=k[pc].to_numpy()
        loss=(y-rp)**2-(y-kp)**2
        groups,codes=np.unique(r.clone_id,return_inverse=True)
        gs=np.zeros((len(groups),len(cols)));np.add.at(gs,codes,loss)
        counts=np.bincount(codes);rng=np.random.default_rng(SEED)
        boot=[]
        for start in range(0,10000,100):
          ids=rng.integers(len(groups),size=(min(100,10000-start),len(groups)))
          boot.append(gs[ids].sum(1)/counts[ids].sum(1)[:,None])
        boot=np.vstack(boot);lo,hi=np.quantile(boot.mean(1),[.025,.975])
        rb=np.mean((y-rp)**2);kb=np.mean((y-kp)**2)
        macro.append(dict(dataset=ds,baseline=mode,n_targets=len(t),n_clones=len(groups),ridge_brier=rb,knn_brier=kb,difference=rb-kb,ci_low=lo,ci_high=hi,relative_reduction=1-rb/kb,bootstrap_reps=10000))
        if mode=='day2_undifferentiated':
          ann=pd.read_parquet(data/(stem+'_earliest_annotation_predictions.parquet'))
          assert ann[keys].equals(r[keys])
          ap=ann[pc].to_numpy();delta=((y-rp)**2-(y-ap)**2).mean(1)
          sums=np.bincount(codes,weights=delta);rng=np.random.default_rng(SEED);aboot=[]
          for _ in range(100):
            ids=rng.integers(len(groups),size=(100,len(groups)))
            aboot.extend(sums[ids].sum(1)/counts[ids].sum(1))
          al,ah=np.quantile(aboot,[.025,.975])
          annotation.append(dict(dataset=ds,baseline=mode,ridge_brier=np.mean((y-rp)**2),annotation_condition_brier=np.mean((y-ap)**2),difference=delta.mean(),ci_low=al,ci_high=ah,n_clones=len(groups),n_targets=len(t)))
          # Simultaneous coverage across all 21 lineage outcomes in both sources.
          low,high=np.quantile(boot,[.025,.975],axis=0)
          fl,fh=np.quantile(boot,[.025/21,1-.025/21],axis=0)
          for j,c in enumerate(cols):
            branch.append(dict(dataset=ds,branch=c.removeprefix('p_branch_'),n_targets=len(t),n_clones=len(groups),mean_fraction=y[:,j].mean(),ridge_brier=np.mean((y[:,j]-rp[:,j])**2),knn_brier=np.mean((y[:,j]-kp[:,j])**2),difference=loss[:,j].mean(),ci_low=low[j],ci_high=high[j],family_low=fl[j],family_high=fh[j]))
    pd.DataFrame(macro).to_csv(out/'round2_larry_paired.tsv',sep='\t',index=False)
    pd.DataFrame(branch).to_csv(out/'round2_larry_branch_specific.tsv',sep='\t',index=False)
    pd.DataFrame(annotation).to_csv(out/'round2_larry_annotation_paired.tsv',sep='\t',index=False)
    print(pd.DataFrame(macro).to_string(index=False),flush=True)
    print(pd.DataFrame(branch).query('mean_fraction>.02').to_string(index=False),flush=True)

def survival(data, source, out):
    p=pd.read_csv(data/'clinical_predictions.tsv',sep='\t')
    p=p[(p.cohort=='beataml')&(p.model=='PFE')].copy()
    m=obs(source/'staged/aml_ohsu_2022/beataml_multiomics.h5ad').loc[p.cell_id].reset_index(drop=True)
    time=pd.to_numeric(m.OS_MONTHS,errors='coerce').to_numpy()
    event=m.OS_STATUS.astype(str).str.startswith('1:').to_numpy(int)
    age=pd.to_numeric(m.AGE_AT_DIAGNOSIS,errors='coerce').to_numpy()
    eln=m.ELN2017.astype(str);prob=p.predicted.to_numpy()
    valid=np.isfinite(time)&(time>0)
    complete=valid&np.isfinite(age)&eln.isin(['Favorable','Intermediate','Adverse']).to_numpy()
    rows=[]
    for label,mask,adjust in [('unadjusted_all',valid,False),('unadjusted_matched',complete,False),('age_ELN_adjusted_matched',complete,True)]:
      score=(prob[mask]-prob[mask].mean())/prob[mask].std(ddof=1)
      x=score[:,None]
      if adjust:x=np.column_stack([score,(age[mask]-age[mask].mean())/age[mask].std(),pd.get_dummies(eln[mask],drop_first=True,dtype=float)])
      fit=PHReg(time[mask],x,status=event[mask]).fit(disp=False)
      rows.append(dict(model=label,n=int(mask.sum()),events=int(event[mask].sum()),estimate=np.exp(fit.params[0]),ci_low=np.exp(fit.params[0]-1.96*fit.bse[0]),ci_high=np.exp(fit.params[0]+1.96*fit.bse[0]),pvalue=fit.pvalues[0],score_sd=prob[mask].std(ddof=1)))
    r=pd.DataFrame(rows);r['qvalue']=np.nan
    r.loc[r.model!='unadjusted_all','qvalue']=multipletests(r.loc[r.model!='unadjusted_all','pvalue'],method='fdr_bh')[1]
    r.to_csv(out/'round2_beataml_survival.tsv',sep='\t',index=False)
    pp=p[['patient','cell_id','outcome','fold','predicted']].copy()
    pp['OS_MONTHS']=time;pp['OS_EVENT']=event;pp['age']=age;pp['ELN']=eln.to_numpy();pp['complete_case']=complete
    pp.to_csv(out/'round2_beataml_survival_inputs.tsv',sep='\t',index=False)
    print(r.to_string(index=False),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--phase',choices=['paired','survival','all'],default='all');ap.add_argument('--data-dir',type=Path,default=HERE.parent/'results');ap.add_argument('--source-root',type=Path,default=Path('source_data'));ap.add_argument('--output-dir',type=Path,default=HERE.parent/'reproduced/round2');args=ap.parse_args();args.output_dir.mkdir(parents=True,exist_ok=True)
    
    if args.phase in ('paired','all'):paired(args.data_dir,args.output_dir)
    if args.phase in ('survival','all'):survival(args.data_dir,args.source_root,args.output_dir)
    provenance={'seed':SEED,'clone_resamples':10000,'clone_bootstrap':'Whole clones resampled with replacement; all clone-condition rows retained. Brier differences are ridge minus kNN on fixed paired OOF predictions.','branch_family':'21 descendant branches across two day-2 undifferentiated benchmarks; Bonferroni percentile tails.','survival':'PFE-only OOF response probability; matched 303-patient models use the same probability standard deviation within the matched sample.','input_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in args.data_dir.glob('larry_*predictions.parquet')}}
    (args.output_dir/'round2_analysis_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
