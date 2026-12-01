from pathlib import Path
import json, hashlib, collections, time
import numpy as np,pandas as pd,h5py
from scipy import sparse
import argparse
p=argparse.ArgumentParser(description='Rebuild the source-overlap audit from original public matrices and metadata.')
p.add_argument('--project-root',type=Path,required=True)
p.add_argument('--raw-root',type=Path,required=True)
p.add_argument('--staged-root',type=Path,required=True)
p.add_argument('--target-dir',type=Path,required=True)
p.add_argument('--output-dir',type=Path,required=True)
a=p.parse_args()
ROOT=a.project_root;OUT=a.output_dir;RAW=a.raw_root;STAGE=a.staged_root;TARGETS=a.target_dir
OUT.mkdir(parents=True,exist_ok=True)
def decode(v):
 if isinstance(v,h5py.Group):
  cat=decode(v['categories']); codes=v['codes'][:]; return np.array([cat[c] if c>=0 else None for c in codes],dtype=object)
 a=v[:];return np.array([x.decode() if isinstance(x,bytes) else x for x in a]) if a.dtype.kind in 'SO' else a
rawmeta={};gene={};profile={};info={};summ={}
for ds,stem in [('in_vitro','stateFate_inVitro'),('cytokine','stateFate_cytokinePerturbation')]:
 m=pd.read_csv(RAW/('larry_'+ds)/(stem+'_metadata.txt.gz'),sep='\t'); rawmeta[ds]=m
 gene[ds]=pd.read_csv(RAW/('larry_'+ds)/(stem+'_gene_names.txt.gz'),header=None)[0].astype(str).to_numpy()
shared=rawmeta['in_vitro'].reset_index(names='row_iv').merge(rawmeta['cytokine'].reset_index(names='row_cy'),on=['Library','Cell barcode'],suffixes=('_iv','_cy'))
shared.to_csv(OUT/'larry_source_shared_library_barcode_labels.tsv',sep='\t',index=False)
assert np.array_equal(gene['in_vitro'],gene['cytokine'])
for ds in ['in_vitro','cytokine']:
 m=rawmeta[ds]; n=len(m)
 a=pd.read_csv(ROOT/'tables'/('larry_'+ds+'_baseline_assignments.tsv'),sep='\t')
 a=a[a.baseline_time.eq(2)].drop_duplicates(['clone_id','cell_id']); a['row']=a.cell_id.str.rsplit(':',n=1).str[-1].astype(int)
 a=a[m.iloc[a.row]['Cell type annotation'].eq('Undifferentiated').to_numpy()]
 targets=pd.read_csv(TARGETS/('larry_'+ds+'_day2_undifferentiated_targets.tsv'),sep='\t')
 myeloid_n=np.rint(targets.descendant_cells*(targets.p_branch_neutrophil+targets.p_branch_monocyte)).astype(int)
 pri=targets[myeloid_n.ge(3)]
 assert set(targets.clone_id)==set(a.clone_id)
 clone=sparse.load_npz(STAGE/('larry_'+ds)/('larry_'+ds+'.clone_matrix.npz')).tocsr()
 flags={name:np.zeros(n,dtype=bool) for name in ['early_all','early_primary','myeloid_descendant_all','myeloid_descendant_primary','shared_label_candidate']}
 flags['early_all'][a.row]=True;flags['early_primary'][a[a.clone_id.isin(pri.clone_id)].row]=True
 for name,t in [('myeloid_descendant_all',targets),('myeloid_descendant_primary',pri)]:
  for condition,g in t.groupby('future_condition'):
   linked=np.asarray(clone[:,np.sort(g.clone_id.unique())].sum(axis=1)).ravel()>0
   myeloid=m['Cell type annotation'].isin(['Neutrophil','Monocyte'] if ds=='in_vitro' else ['Neu','Mo']).to_numpy()
   mask=linked&m['Time point'].eq(6).to_numpy()&myeloid
   if ds=='cytokine':mask &=m['Cytokine condition'].eq(condition).to_numpy()
   flags[name]|=mask
 flags['shared_label_candidate'][shared['row_iv' if ds=='in_vitro' else 'row_cy']]=True
 selected=np.flatnonzero(np.any(list(flags.values()),axis=0))
 info[ds]=pd.DataFrame({'source_row':selected,'library':m.iloc[selected]['Library'].to_numpy(),'cell_barcode':m.iloc[selected]['Cell barcode'].to_numpy(),'time_point':m.iloc[selected]['Time point'].to_numpy(),'annotation':m.iloc[selected]['Cell type annotation'].to_numpy(),**{k:v[selected] for k,v in flags.items()}}).set_index('source_row')
 profiles={};rowsums=[];zero=0
 with h5py.File(STAGE/('larry_'+ds)/('larry_'+ds+'.h5ad')) as h:
  staged_gene=decode(h['var']['gene'])
  assert np.array_equal(staged_gene,gene[ds]),'Source gene names changed'
  for src,key in [('Library','library'),('Cell barcode','cell_barcode'),('Time point','time_point'),('Cell type annotation','cell_type_annotation')]:
   assert np.array_equal(m[src].to_numpy(),decode(h['obs'][key])),(ds,src,'metadata row mismatch')
  ip=h['X']['indptr'][:];xd=h['X']['data'];xi=h['X']['indices']
  print(ds,'selected',len(selected),'flags',{k:int(v.sum()) for k,v in flags.items()},flush=True)
  for z,r in enumerate(selected):
   lo,hi=int(ip[r]),int(ip[r+1]);idx=xi[lo:hi];val=xd[lo:hi];positive=val!=0;idx=idx[positive].astype('<i4',copy=False);val=val[positive]
   sort=np.argsort(idx);idx=idx[sort];val=val[sort]
   assert len(np.unique(idx))==len(idx)
   s=float(val.sum());rowsums.append(s)
   key=hashlib.sha256(idx.tobytes()).hexdigest()
   profiles[int(r)]=(key,idx,val,s)
   if z%2000==0:print(ds,'processed',z,flush=True)
 profile[ds]=profiles
 info[ds].to_csv(OUT/('larry_source_audit_'+ds+'_selected_cells.tsv'),sep='\t')
 summ[ds]={'raw_metadata_rows':n,'genes':len(gene[ds]),'staged_metadata_and_gene_order_identical_to_release':True,'day2_undifferentiated_clones':int(a.clone_id.nunique()),'primary_clones':int(pri.clone_id.nunique()),'primary_target_rows':len(pri),'selected_cells':len(selected),'flags':{k:int(v.sum()) for k,v in flags.items()},'selected_profile_row_sum_range':[min(rowsums),max(rowsums)]}
# Exact support matches across releases, then numerical vector comparison
support=collections.defaultdict(list)
for r,(key,idx,val,s) in profile['in_vitro'].items():support[key].append(r)
matches=[];support_candidates=0
for rc,(key,ic,vc,sc) in profile['cytokine'].items():
 for ri in support.get(key,[]):
  support_candidates+=1;_,ii,vi,si=profile['in_vitro'][ri]
  assert np.array_equal(ii,ic)
  norm_close=np.allclose(vi/si,vc/sc,rtol=1e-10,atol=1e-14)
  raw_exact=np.array_equal(vi,vc)
  if norm_close:
   rec={'in_vitro_row':ri,'cytokine_row':rc,'nonzero_genes':len(ii),'raw_values_identical':bool(raw_exact),'L1_vectors_allclose':bool(norm_close),'maximum_L1_absolute_difference':float(np.max(np.abs(vi/si-vc/sc))),'in_vitro_library':info['in_vitro'].loc[ri,'library'],'cytokine_library':info['cytokine'].loc[rc,'library'],'in_vitro_barcode':info['in_vitro'].loc[ri,'cell_barcode'],'cytokine_barcode':info['cytokine'].loc[rc,'cell_barcode']}
   for ds,r in [('in_vitro',ri),('cytokine',rc)]:
    for f in ['early_all','early_primary','myeloid_descendant_all','myeloid_descendant_primary']:
     rec[ds+'_'+f]=bool(info[ds].loc[r,f])
   matches.append(rec)
# Explicit full-vector distances for all 126 shared labels, even if supports differ
labelchecks=[]
for _,row in shared.iterrows():
 ri,rc=int(row.row_iv),int(row.row_cy);_,ii,vi,si=profile['in_vitro'][ri];_,ic,vc,sc=profile['cytokine'][rc]
 union=np.union1d(ii,ic);vv=np.zeros(len(union));ww=vv.copy();vv[np.searchsorted(union,ii)]=vi/si;ww[np.searchsorted(union,ic)]=vc/sc
 labelchecks.append({'in_vitro_row':ri,'cytokine_row':rc,'library':row.Library,'cell_barcode':row['Cell barcode'],'same_gene_support':np.array_equal(ii,ic),'L1_vectors_allclose':np.allclose(vv,ww,rtol=1e-10,atol=1e-14),'L1_absolute_distance':float(np.abs(vv-ww).sum()),'shared_nonzero_genes':len(np.intersect1d(ii,ic))})
pd.DataFrame(matches,columns=list(matches[0]) if matches else ['in_vitro_row','cytokine_row','L1_vectors_allclose']).to_csv(OUT/'larry_source_exact_profile_overlaps.tsv',sep='\t',index=False)
pd.DataFrame(labelchecks).to_csv(OUT/'larry_source_shared_label_profile_checks.tsv',sep='\t',index=False)
result={'source_paths':{ds:str(STAGE/('larry_'+ds)/('larry_'+ds+'.h5ad')) for ds in summ},'method':'Released normalized count matrices staged without alteration; verify raw metadata and gene order; select all day2-undifferentiated model baseline cells, linked day6 myeloid descendants and all shared library+barcode-label candidates; hash complete nonzero gene support, then compare full L1-normalized sparse vectors (rtol=1e-10,atol=1e-14); additionally compare full union-of-gene vectors for every shared label. Source clone integer IDs are separate namespaces and are not equated.','genes_exact_order_identical_between_releases':True,'sources':summ,'shared_library_barcode_labels_all_source_cells':len(shared),'shared_labels_with_identical_L1_expression':int(pd.DataFrame(labelchecks).L1_vectors_allclose.sum()),'support_candidate_pairs':support_candidates,'exact_L1_profile_match_pairs':len(matches),'exact_L1_profile_match_distinct_in_vitro_cells':len(set(x['in_vitro_row'] for x in matches)),'exact_L1_profile_match_distinct_cytokine_cells':len(set(x['cytokine_row'] for x in matches)),'limitations':'No shared sequenced-cell profiles excludes literal cell-row reuse in the audited cells; distinct cell profiles alone cannot establish distinct physical clone ancestry or animal-level biological independence. Original author experimental provenance must be considered.'}
(OUT/'larry_source_independence_audit.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2),flush=True)
