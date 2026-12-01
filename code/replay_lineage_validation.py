"""Offline refits of released lineage validation models and correction families.

No public expression matrices are downloaded. Prepared conditional designs,
frozen scores, folds and complete hypothesis families are replayed as released.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import argparse,hashlib,io,json,sys,tempfile,zipfile
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests


def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def unpack(archive,destination):
    with zipfile.ZipFile(archive) as z:
        assert all(not Path(n).is_absolute() and '..' not in Path(n).parts for n in z.namelist())
        z.extractall(destination)
        manifests=[n for n in z.namelist() if n.endswith('_MANIFEST.json')]
        assert len(manifests)==1
        for entry in json.loads(z.read(manifests[0]))['entries']:
            assert sha(destination/entry['file'])==entry['sha256'],entry['file']


def compare_frames(actual,expected,keys):
    keys=[c for c in keys if c in actual and c in expected]
    a=actual.sort_values(keys).reset_index(drop=True);e=expected.sort_values(keys).reset_index(drop=True)
    assert len(a)==len(e)
    for c in keys:assert a[c].astype(str).equals(e[c].astype(str)),c
    for c in a.select_dtypes(include=np.number):
        if c in e:assert np.allclose(a[c],e[c],atol=1e-9,rtol=1e-8,equal_nan=True),(c,np.nanmax(abs(a[c]-e[c])))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--models-only',action='store_true',help='Skip the slower fixed-fold comparator and held-out-cytokine replays.');a=p.parse_args()
    root=Path(__file__).resolve().parents[1]
    with tempfile.TemporaryDirectory(prefix='lineage_replay_') as tmp:
        tmp=Path(tmp)
        for filename in ['lineage_validation_workflow.zip','lineage_validation_data.zip']:unpack(root/filename,tmp)
        base=tmp/'validation';data=base/'data';designs=base/'designs';sys.path.insert(0,str(base))
        tab=lambda n:pd.read_csv(data/n,sep='\t')
        manifest=json.loads((designs/'conditional_model_designs.json').read_text());assert sha(designs/'conditional_model_designs.npz')==manifest['design_sha256']
        for filename,digest in manifest['source_code_sha256'].items():assert sha(base/filename)==digest,filename
        actual={};maximum=0.
        with np.load(designs/'conditional_model_designs.npz',allow_pickle=False) as d:
            for m in manifest['models']:
                if not m['estimable']:actual[m['name']]={'pvalue':1.};continue
                prefix=m['set']+'__';X=d[prefix+'matrix'][:,m['columns']];y=d[prefix+'y'];groups=d[prefix+'groups'];weights=d[prefix+'weights']
                model=sm.WLS(y,X,weights=weights)
                fit=model.fit(cov_type='cluster',cov_kwds={'groups':groups,'use_correction':True}) if m['covariance']=='cluster' else model.fit(cov_type='HC3')
                j=m['tested_index'];ci=fit.conf_int()[j];r={'beta':fit.params[j],'se':fit.bse[j],'ci_low':ci[0],'ci_high':ci[1],'pvalue':fit.pvalues[j]};actual[m['name']]=r
                for key,value in m['expected'].items():
                    maximum=max(maximum,abs(r[key]-value));assert np.isclose(r[key],value,atol=1e-9,rtol=1e-9),(m['name'],key,r[key],value)
        print(f"Refitted {len(manifest['models'])} existing conditional models; maximum absolute numerical difference {maximum:.3g}.",flush=True)
        RNA=tab('early_regulator_discovery.tsv');old=tab('early_program_discovery.tsv');reg=tab('comprehensive_regulon_discovery.tsv');hall=old[old.family.eq('Hallmark')]
        pRNA=np.array([actual['RNA::'+g+'::in_vitro']['pvalue'] for g in RNA.gene]);pHall=np.array([actual[g+'::in_vitro']['pvalue'] for g in hall.programme]);pReg=np.array([actual[g+'::in_vitro']['pvalue'] for g in reg.programme])
        P=np.r_[pRNA,pHall,pReg];assert len(P)==428 and len(pRNA)==61 and len(pHall)==48 and len(pReg)==319
        Q=multipletests(P,method='fdr_bh')[1];assert np.allclose(Q[109:],reg.qvalue_joint,atol=1e-9)
        prior=tab('comprehensive_regulon_prior_joint_correction.tsv');assert np.allclose(Q[:109],prior.qvalue_joint,atol=1e-9)
        cf=RNA.category.eq('CF');assert cf.sum()==44;assert np.allclose(multipletests(pRNA[cf],method='fdr_bh')[1],RNA.loc[cf,'qvalue_CF'],atol=1e-9)
        pOld=np.array([actual[g+'::in_vitro']['pvalue'] for g in old.programme]);qOld=multipletests(np.r_[pRNA,pOld],method='fdr_bh')[1][61:];assert len(pOld)==63 and np.allclose(qOld,old.qvalue_joint,atol=1e-9)
        frozen=json.loads((data/'comprehensive_regulon_master_frozen_candidates.json').read_text())['candidates'];assert len(frozen)==10
        follow=tab('comprehensive_regulon_master_cytokine_confirmation.tsv').set_index('hypothesis');names=[e['programme'] for e in frozen]
        pcy=np.array([actual[n+'::cytokine']['pvalue'] for n in names]);qcy=multipletests(pcy,method='fdr_bh')[1];assert np.allclose(qcy,follow.loc[names,'qvalue_master_family'],atol=1e-9)
        ext=tab('external_hematopoiesis_celltag_complete_discovery_family_results.tsv').set_index('programme');pe=np.array([actual['CellTag::'+n+('::primary' if n=='RNA::Bcl11a' else '')]['pvalue'] for n in names]);qe=multipletests(pe,method='fdr_bh')[1];assert np.allclose(qe,ext.loc[names,'qvalue_complete_discovery_family'],atol=1e-9)
        atac=tab('external_hematopoiesis_celltag_selected_tf_motif_results.tsv')
        for region in ['whole_peaks','promoter']:
            sub=atac[atac.region.eq(region)];pa=np.array([actual['ATAC::'+region+'::'+s]['pvalue'] for s in sub.source]);assert len(pa)==4;assert np.allclose(multipletests(pa,method='fdr_bh')[1],sub.qvalue_four_primary_or_sensitivity,atol=1e-9)
        repl=tab('residual_decoder_replication_results.tsv');pd2=np.array([actual['Decoder::LARRY_cytokine']['pvalue'],actual['Decoder::CellTag']['pvalue']]);assert np.allclose(multipletests(pd2,method='fdr_bh')[1],repl.qvalue_two_source_BH,atol=1e-9)
        print('Verified CF44, programme124, complete-discovery428, cytokine10, externalRNA10, ATAC4 and decoder2 correction families.',flush=True)
        random=tab('regulon_specificity_random_betas.tsv');summary=tab('regulon_specificity_summary.tsv');two=tab('regulon_specificity_two_sided_sensitivity.tsv').set_index('regulator');directional=[];absolute=[]
        for _,row in summary.iterrows():
            b=random[random.regulator.eq(row.regulator)].beta.to_numpy();bad=~np.isfinite(b);assert len(b)==1000
            pdirection=(1+np.count_nonzero(b<=row.observed_beta+1e-15)+bad.sum())/1001
            pabsolute=(1+np.count_nonzero(np.abs(b)>=abs(row.observed_beta)-1e-15)+bad.sum())/1001
            assert np.isclose(pdirection,row.empirical_p,atol=1e-12);assert np.isclose(pabsolute,two.loc[row.regulator,'empirical_p_two_sided'],atol=1e-12)
            directional.append(pdirection);absolute.append(pabsolute)
        assert np.allclose(multipletests(directional,method='fdr_bh')[1],summary.qvalue_six_specificity,atol=1e-12)
        assert np.allclose(multipletests(absolute,method='fdr_bh')[1],two.loc[summary.regulator,'qvalue_six_two_sided'],atol=1e-12)
        print('Verified planned directional matched-set tests and separate two-sided sensitivities for all six regulons.',flush=True)
        expr=tab('external_hematopoiesis_nfat5_knockout_expression.tsv').set_index('accession');samples=tab('external_hematopoiesis_nfat5_knockout_sample_metadata.tsv');expected=tab('external_hematopoiesis_nfat5_knockout_results.tsv').set_index('cell_type')
        weights=json.loads((data/'external_hematopoiesis_nfat5_knockout_plan.json').read_text())['weights'];gz=(expr-expr.mean())/expr.std(ddof=0);score=(gz*pd.Series(weights)).sum(axis=1)/sum(abs(w) for w in weights.values());score=(score-score.mean())/score.std(ddof=0);samples['score']=score.loc[samples.accession].to_numpy();ps=[]
        for pop in ['HSC','MPP']:
            sub=samples[samples.cell_type.eq(pop)];ko=sub.loc[sub.genotype.eq('KO'),'score'];wt=sub.loc[sub.genotype.eq('WT'),'score'];fit=stats.ttest_ind(ko,wt,equal_var=False);ci=fit.confidence_interval();e=expected.loc[pop]
            assert len(ko)==len(wt)==3 and np.allclose([ko.mean()-wt.mean(),fit.pvalue,ci.low,ci.high],[e.KO_minus_WT,e.pvalue,e.ci_low,e.ci_high],atol=1e-9);ps.append(fit.pvalue)
        assert np.allclose(multipletests(ps,method='holm')[1],expected.loc[['HSC','MPP'],'pvalue_Holm2'],atol=1e-9)
        audit=json.loads((base/'provenance/larry_source_independence_audit.json').read_text());assert audit['exact_L1_profile_match_pairs']==0 and audit['shared_labels_with_identical_L1_expression']==0 and audit['shared_library_barcode_labels_all_source_cells']==126
        print('Reconstructed NFAT5 knockout scores and Welch/Holm2 tests; checked recorded source-overlap audit.',flush=True)
        if not a.models_only:
            import strict_day2_scalar_analysis as strict
            import known_program_comparator as known
            for module,prefix in [(strict,'strict_day2'),(known,'known_program'),(known,'known_program_individual')]:
                metrics=[];comparisons=[]
                for dataset in ['in_vitro','cytokine']:
                    with np.load(data/f'{prefix}_{dataset}_design.npz',allow_pickle=False) as z:bundle={k:z[k] for k in z.files}
                    result=module.evaluate(bundle);metrics.append(result[2].assign(dataset=dataset));comparison=result[3] if isinstance(result[3],pd.DataFrame) else pd.DataFrame([result[3]]);comparisons.append(comparison.assign(dataset=dataset))
                stem='strict_day2_scalar' if prefix=='strict_day2' else prefix
                compare_frames(pd.concat(metrics),tab(stem+'_pooled_metrics.tsv'),['dataset','target','model'])
                compare_frames(pd.concat(comparisons),tab(stem+'_paired_comparisons.tsv'),['dataset','target','contrast'])
                print('Replayed fixed-fold models and clone-resampling comparisons:',prefix,flush=True)
            import heldout_cytokine_interaction as heldout
            from types import SimpleNamespace
            with zipfile.ZipFile(root/'derived_data.zip') as z:pair_bytes=z.read('results/matched_cytokine_clone_pairs.tsv')
            pairs=data/'matched_cytokine_clone_pairs.tsv';pairs.write_bytes(pair_bytes);out=tmp/'heldout_replay';out.mkdir()
            from contextlib import redirect_stdout
            with redirect_stdout(io.StringIO()):heldout.analyze(SimpleNamespace(pairs=pairs,targets=None,assignments=None,source_h5ad=None,design=data/'heldout_cytokine_design.npz',output_dir=out))
            for name in ['heldout_cytokine_metrics.tsv','heldout_cytokine_comparisons.tsv']:
                compare_frames(pd.read_csv(out/name,sep='\t'),tab(name),['scope','endpoint','model','contrast'])
            print('Replayed the fixed 41-clone held-out cytokine interaction analysis.',flush=True)
        print('All requested offline replay checks passed.',flush=True)


if __name__=='__main__':main()
