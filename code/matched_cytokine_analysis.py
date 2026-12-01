"""Within-lineage M-CSF/G-CSF composition contrast from a common day-2 baseline.

The contrast is specified from the named cytokine conditions, and the outcomes
are the source monocyte and neutrophil annotations. It is not a causal assay of
instruction: survival, proliferation and differentiation can all affect the
captured descendant proportions.
"""
from pathlib import Path
import argparse,json,hashlib
import numpy as np,pandas as pd,h5py
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--project-root',type=Path,default=Path.cwd())
parser.add_argument('--targets',type=Path)
parser.add_argument('--assignments',type=Path)
parser.add_argument('--source-h5ad','--metadata-h5ad',dest='source_h5ad',type=Path,help='Source H5AD for eligibility and raw day-6 target verification. Omit when replaying --pairs.')
parser.add_argument('--pairs',type=Path,help='Replay a frozen, source-verified paired-clone table without downloading expression data.')
parser.add_argument('--output-dir',type=Path,default=Path('matched_cytokine_results'))
parser.add_argument('--seed',type=int,default=20261201)
parser.add_argument('--minimum-descendants',type=int,nargs='+',default=[1,2,3])
args=parser.parse_args()
ROOT=args.project_root
OUT=args.output_dir;OUT.mkdir(parents=True,exist_ok=True)
SEED=args.seed
T=args.targets or ROOT/'SpringerV1/reproducibility/data/larry_cytokine_day2_undifferentiated_targets.tsv'
A=args.assignments or ROOT/'tables/larry_cytokine_baseline_assignments.tsv'
H=args.source_h5ad
if args.pairs is None and H is None:parser.error('Supply --source-h5ad for source verification, or --pairs for offline replay')
if args.pairs is None:
 t=pd.read_csv(T,sep='\t');aa=pd.read_csv(A,sep='\t')
 with h5py.File(H) as h:
  g=h['obs']
  def read(k):
   q=g[k]
   if isinstance(q,h5py.Group):
    cats=np.asarray([v.decode() if isinstance(v,bytes) else v for v in q['categories'][:]])
    return pd.Categorical.from_codes(q['codes'][:],cats)
   x=q[:]
   return np.asarray([v.decode() if isinstance(v,bytes) else v for v in x]) if x.dtype.kind in 'OSU' else x
  m=pd.DataFrame({k:read(k) for k in ['cell_id','time_point','cytokine_condition','cell_type_annotation','clone_id','clone_memberships']}).set_index('cell_id')
 # Explicitly exclude exposed day-4 profiles and retain only source-undifferentiated day-2 cells.
 a=aa[aa.baseline_time.eq(2)&aa.cell_id.map(m.cell_type_annotation.astype(str)).eq('Undifferentiated')].copy()
 assert a.cell_id.map(m.clone_id).eq(a.clone_id).all()
 assert a.cell_id.map(m.time_point).eq(2).all()
 assert a.cell_id.map(m.cytokine_condition.astype(str)).eq('full cocktail').all()
 assert a.cell_id.map(m.clone_memberships).eq(1).all()
 sets=a.groupby(['clone_id','future_condition']).cell_id.agg(lambda x:tuple(sorted(set(x))))
 mcsf=t[t.future_condition.eq('M-csf')];gcsf=t[t.future_condition.eq('G-csf')]
 p=mcsf.merge(gcsf,on='clone_id',suffixes=('_M','_G')).sort_values('clone_id').reset_index(drop=True)
 assert len(p)>1
 p['same_observed_day2_cells']=[sets.loc[(c,'M-csf')]==sets.loc[(c,'G-csf')] for c in p.clone_id]
 assert p.same_observed_day2_cells.all()
 p['n_day2_undifferentiated_cells']=[len(sets.loc[(c,'M-csf')]) for c in p.clone_id]
 # Reconstruct relevant target fractions independently from the source metadata.
 for cond,suffix in [('M-csf','M'),('G-csf','G')]:
  for row in p.itertuples():
   obs=m[(m.clone_id==row.clone_id)&(m.time_point==6)&(m.cytokine_condition.astype(str)==cond)]
   assert len(obs)==getattr(row,'descendant_cells_'+suffix)
   assert obs.clone_memberships.eq(1).all()
   for branch,label in [('monocyte','Mo'),('neutrophil','Neu')]:
    assert np.isclose(obs.cell_type_annotation.astype(str).eq(label).mean(),getattr(row,'p_branch_'+branch+'_'+suffix),atol=1e-15)
else:
 p=pd.read_csv(args.pairs,sep='\t')
 assert p.same_observed_day2_cells.all()
p['monocyte_G_minus_M']=p.p_branch_monocyte_G-p.p_branch_monocyte_M
p['neutrophil_G_minus_M']=p.p_branch_neutrophil_G-p.p_branch_neutrophil_M
rows=[]
for minimum in args.minimum_descendants:
 q=p[(p.descendant_cells_M>=minimum)&(p.descendant_cells_G>=minimum)]
 rng=np.random.default_rng(SEED);idx=rng.integers(len(q),size=(10000,len(q)))
 for endpoint in ['monocyte_G_minus_M','neutrophil_G_minus_M']:
  val=q[endpoint].to_numpy();v=val[idx].mean(1)
  lo,hi=np.quantile(v,[.025,.975]);fl,fh=np.quantile(v,[.0125,.9875])
  branch='monocyte' if endpoint.startswith('monocyte') else 'neutrophil'
  rows.append(dict(minimum_descendants_each_arm=minimum,n_clones=len(q),M_descendants=q.descendant_cells_M.sum(),G_descendants=q.descendant_cells_G.sum(),endpoint=endpoint,mean_M_fraction=q['p_branch_'+branch+'_M'].mean(),mean_G_fraction=q['p_branch_'+branch+'_G'].mean(),paired_mean_difference=val.mean(),ci_low=lo,ci_high=hi,family_low=fl,family_high=fh,n_positive=int((val>0).sum()),n_negative=int((val<0).sum()),n_zero=int((val==0).sum()),bootstrap_reps=10000))
p[['clone_id','target_id_M','target_id_G','n_day2_undifferentiated_cells','same_observed_day2_cells','descendant_cells_M','descendant_cells_G','p_branch_monocyte_M','p_branch_monocyte_G','p_branch_neutrophil_M','p_branch_neutrophil_G','monocyte_G_minus_M','neutrophil_G_minus_M']].to_csv(OUT/'matched_cytokine_clone_pairs.tsv',sep='\t',index=False)
r=pd.DataFrame(rows);r.to_csv(OUT/'matched_cytokine_summary.tsv',sep='\t',index=False)
provenance={'hypothesis':'Common observed day-2 clone baseline can be followed by condition-dependent day-6 myeloid composition.','contrast':'G-csf minus M-csf for both source monocyte and neutrophil fractions; conditions chosen from their named source design, not model performance.','eligibility':'Current day-2 source-undifferentiated benchmark clones with observed day-6 descendants in both conditions. No selection using model performance.','n_pairs':len(p),'all_day2_baseline_sets_identical':bool(p.same_observed_day2_cells.all()),'raw_metadata_reverified_in_this_run':args.pairs is None,'QC':'No new cell QC; source day-6 denominators exactly reproduce the current clone-target construction.','day2_source_condition':'full cocktail for every contributing baseline cell','baseline_cell_count':int(p.n_day2_undifferentiated_cells.sum()),'baseline_cells_min_median_max':[int(p.n_day2_undifferentiated_cells.min()),float(p.n_day2_undifferentiated_cells.median()),int(p.n_day2_undifferentiated_cells.max())],'bootstrap':'10000 paired whole-clone resamples; pointwise95% and Bonferroni simultaneous95% across two named outcomes. Descriptive evaluation-sample uncertainty, not cell-sampling uncertainty.','seed':SEED,'limits':['Only clones captured in both conditions are included; no complete lineage census.','Most clones have few captured descendants; depth sensitivity therefore retains very small numbers.','Common clone-level observed baseline does not imply that individual sisters have identical molecular states.','Condition differences in captured composition cannot distinguish differentiation/instruction from differential survival/proliferation/selection.'],'input_sha256':({T.name:hashlib.sha256(T.read_bytes()).hexdigest(),A.name:hashlib.sha256(A.read_bytes()).hexdigest()} if args.pairs is None else {args.pairs.name:hashlib.sha256(args.pairs.read_bytes()).hexdigest()}),'source_dataset':'LARRY cytokine perturbation dataset; within-dataset clone columns of source clone matrix.'}
(OUT/'matched_cytokine_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')
print(r.to_string(index=False));print(json.dumps(provenance,indent=2))
