"""Evaluate at checkpoint time; report from small archived records without LD."""
import argparse,json,os,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from common import config,work,task_map,panels,hlabel,read,atomic_json,region_summary_dir,lock

COLORS={'RSS_weak':'#E69F00','RSS_shrinkage':'#CC79A7','RSS':'#D55E00','IW':'#0072B2','IW100':'#009E73','RSparsePro':'#8C6BB1'}
LABELS={'RSS_weak':'RSS (λ=0.001)','RSS_shrinkage':'RSS (estimated λ)','RSS':'SuSiE-RSS','IW':'SuSiE-IW','IW100':'SuSiE-IW100','RSparsePro':'RSparsePro'}
def read_table(path):
    with path.open('r') as f:return pd.read_csv(f,sep='\t')

def evaluate_saved(out,tr,R,full_truth=None):
    row=read(out/'summary.json');row['n_cs_native']=row.get('n_cs');row['scored']=row['status'] in ('converged','nonconverged')
    row['report_policy']='valid_fits_including_nonconverged; native_RSparsePro_sets; SuSiE_exact_purity_0.5; full_causal_denominator'
    if full_truth is None:full_truth=tr
    study_ids=tr.study_variant_index.to_numpy(dtype=int) if 'study_variant_index' in tr else tr.variant_index.to_numpy(dtype=int)
    truth=set(full_truth.loc[full_truth.causal==1,'variant_index'].astype(int))
    available=set(study_ids);missing=truth-available
    if not truth:raise ValueError('No simulated causal SNPs in full truth')
    if 'L_true' in row and len(truth)!=row['L_true']:raise ValueError('Full causal denominator differs from L_true')
    if len(study_ids)!=len(R) or len(available)!=len(R):raise ValueError('Panel SNP map dimension/duplicates')
    row.update(p_study=len(full_truth),n_causal_total=len(truth),n_causal_available=len(truth&available),
        n_causal_missing=len(missing),missing_causal_indices=sorted(missing),
        causal_availability_ceiling=len(truth&available)/len(truth))
    if not row['scored']:return row,None,[]
    pp=read_table(out/'pip.tsv');saved=read(out/'credible_sets.json');sets=saved['sets']
    if not np.array_equal(pp.variant_index,tr.variant_index):raise ValueError('PIP ordering mismatch')
    if 'study_variant_index' in pp and not np.array_equal(pp.study_variant_index,study_ids):raise ValueError('PIP study index mismatch')
    pip=pp.pip.to_numpy();details=[]
    if not np.isfinite(pip).all() or np.any((pip<0)|(pip>1)):raise ValueError('Invalid PIP')
    kept=[]
    for i,cs in enumerate(sets,1):
        if not cs or len(set(cs))!=len(cs) or any(not isinstance(j,int) or j<0 or j>=len(R) for j in cs):raise ValueError('Invalid CS')
        original=study_ids[cs].tolist()
        if 'study_sets' in saved and original!=saved['study_sets'][i-1]:raise ValueError('CS study index mismatch')
        purity=min([1.]+[float(np.abs(R[np.ix_(cs[k:k+256],cs)]).min()) for k in range(0,len(cs),256)])
        retain=row['method'].startswith('RSparsePro') or purity>=config()['fitting']['min_abs_corr']
        if retain:kept.append(original)
        hits=set(original)&truth
        details.append(dict(native_cs_index=i,size=len(cs),purity=purity,retained=retain,contains_causal=bool(hits),causal_count=len(hits),causal_indices=sorted(hits),variant_indices=original))
    union=set().union(*(set(x) for x in kept)) if kept else set()
    captured=len(union&truth);covered=sum(bool(set(x)&truth) for x in kept);ncs=len(kept)
    row.update(n_cs=ncs,covered_cs=covered,covered_causal=captured,cs_coverage=covered/ncs if ncs else None,
      cs_power=captured/len(truth),cs_power_available=captured/len(truth&available) if truth&available else None,
      purity_removed_cs=len(sets)-ncs,mean_cs_size=float(np.mean([len(x) for x in kept])) if ncs else None)
    return row,pip,details

def collect():
    from storage import TaskArchive,fit_key
    rows=[];sets=[];starts=[];traces=[];truth=[]
    for t in task_map():
        a=TaskArchive(t['task'])
        if a.has('truth'):
            with a.report_record('truth') as root:
                truth.extend({**t,**d} for d in read(root/'metadata.json')['draws'])
        for h in config()['simulation']['h2']:
            for panel in panels(t):
                for method in config()['methods']:
                    ids={**t,'h2':h,'panel':panel,'method':method};key=fit_key(h,panel,method)
                    if not a.has(key):rows.append({**ids,'status':'missing','scored':False});continue
                    with a.report_record(key) as root:
                        e=read(root/'evaluation.json');row=e['row']
                        if any(row[k]!=v for k,v in ids.items()):raise RuntimeError('Report identity mismatch')
                        rows.append(row)
                        if method.startswith('RSparsePro'):
                            traces.extend({**ids,'attempt':i,**x} for i,x in enumerate(read(root/'tuning_trace.json')))
                        sets.extend({**ids,**{k:v for k,v in x.items() if k!='variant_indices'}} for x in e['credible_sets'])
                        if method in ('IW','IW100') and (root/'initialization_history.tsv').exists():
                            hist=read_table(root/'initialization_history.tsv')
                            starts.extend({**ids,**r} for r in hist.to_dict('records'))
        if t['task']%20==0:print('Read compact indexes/metrics through task',t['task'],flush=True)
    set_columns=list(task_map()[0])+['h2','panel','method','native_cs_index','size','purity','retained','contains_causal','causal_count','causal_indices']
    return pd.DataFrame(rows),pd.DataFrame(sets,columns=set_columns),pd.DataFrame(starts),pd.DataFrame(traces),truth

def main():
    import subprocess,sys
    from common import BASE,freeze
    from analysis import matched_cohort,bootstrap_weights,performance,diagnostics
    from runtime_summary import summarize
    freeze();c=config();out=work()/'report';out.mkdir(exist_ok=True)
    with lock(out/'report.lock'):
        df,sets,starts,traces,truth=collect()
        for name,tab in [('all_fits',df),('fit_metrics',df),('credible_sets',sets),
                         ('iw_initializations',starts),('rsparsepro_tuning',traces)]:
            tab.to_csv(out/(name+'.csv'),index=False)
        atomic_json(out/'causal_configurations.json',truth)
        for t in truth:
            r=t['max_abs_causal_correlation']
            assert t['design']=='unrestricted' or (r<.2 if t['design']=='low' else .2<r<.5)
            assert t['effect_distribution']=='normal'
            assert len(t['normal_effects_before_scaling'])==t['L_true']
            assert np.isclose(t['realized_h2'],t['h2'],rtol=1e-10,atol=1e-12)
        matched,keys=matched_cohort(df);keys.to_csv(out/'matched_datasets.csv',index=False)
        saved=df[df.status.ne('missing')];valid=saved[saved.scored.eq(True)]
        groups=['design','L_true','panel','method']
        completion=dict(expected=len(df),saved=len(saved),complete=len(saved)==len(df),
            all_fits_valid=bool(df.scored.eq(True).all()),matched_datasets=len(keys),
            matched_fits=len(matched),expected_datasets=len(task_map()),
            by_status={str(k):int(v) for k,v in df.status.value_counts().items()},
            by_experiment=[dict(si_experiment=int(i),expected=len(g),saved=int(g.status.ne('missing').sum()),
                valid=int(g.scored.eq(True).sum())) for i,g in df.groupby('si_experiment')])
        atomic_json(out/'completion.json',completion)
        if not saved.empty:
            summarize(saved,groups).to_csv(out/'runtime.csv',index=False)
            saved.drop_duplicates(['task','h2','panel']).reindex(columns=[
                'task','region','draw','design','L_true','panel','p','p_study',
                'n_causal_total','n_causal_available','n_causal_missing','causal_availability_ceiling',
                'missing_causal_indices']).to_csv(out/'causal_availability.csv',index=False)
        if not valid.empty:
            rs=valid[valid.method.str.startswith('RSparsePro')]
            rs.groupby(groups).agg(n=('task','size'),fallback_rate=('fallback_single_effect','mean'),
                nonzero_variance_rate=('mismatch_variance',lambda x:float((x>0).mean())),
                mean_variance=('mismatch_variance','mean')).to_csv(out/'tuning_summary.csv')
        if not traces.empty:
            initial=traces[traces.attempt.eq(0)].copy()
            initial['not_converged']=~initial.converged
            initial['bad_order']=~initial.ordered
            initial['low_purity']=initial.within_set_min_abs_r.lt(.7)
            initial['high_between']=initial.between_lead_max_abs_r.gt(np.where(initial.method.eq('RSparsePro'),.2,1.))
            initial.groupby(groups)[['not_converged','bad_order','low_purity','high_between']].sum().to_csv(out/'initial_rejection_summary.csv')
        if not matched.empty:
            regions,weights=bootstrap_weights(matched)
            perf=performance(matched,groups,regions,weights)
            perf.to_csv(out/'performance_long.csv',index=False)
            performance(matched,['design','panel','method'],regions,weights).to_csv(out/'performance_pooled_L.csv',index=False)
            # Wide form used by the approved manuscript figure script.
            records=[]
            for ids,g in perf.groupby(groups):
                row=dict(zip(groups,ids))
                for x in g.to_dict('records'):
                    metric={'cs_power':'power','cs_coverage':'coverage','n_cs':'mean_cs','cs_power_available':'power_available'}[x['metric']]
                    row.update({metric:x['estimate'],metric+'_lo':x['lower'],metric+'_hi':x['upper']})
                records.append(row)
            pd.DataFrame(records).to_csv(out/'performance.csv',index=False)
            for design,g in matched.groupby('design'):
                diagnostics(g,regions,weights).assign(design=design).to_csv(out/f'diagnostics_{design}.csv',index=False)
            av=matched.drop_duplicates(['task','h2','panel']).groupby(['design','panel']).agg(
                original_causals=('n_causal_total','sum'),available_causals=('n_causal_available','sum'),
                missing_causals=('n_causal_missing','sum'),n_datasets=('task','size'))
            av['power_ceiling']=av.available_causals/av.original_causals
            av.to_csv(out/'causal_availability_summary.csv')
        paths=[region_summary_dir(i)/'ld_diagnostics.csv' for i in range(1,c['simulation']['n_regions']+1)]
        if any(p.exists() for p in paths):
            pd.concat([pd.read_csv(p) for p in paths if p.exists()],ignore_index=True).to_csv(out/'ld_diagnostics.csv',index=False)
        if completion['all_fits_valid']:
            subprocess.run([sys.executable,str(BASE/'figures.py'),'--report-dir',str(out)],check=True)
        atomic_json(out/'run_metadata.json',{'configuration':c,'completion':completion,
            'specification':read(work()/'specification.json'),
            'estimands':{'coverage':'pooled covered CS / reported CS','power':'captured distinct original causals / original causal count, including unavailable variants',
            'power_available':'captured causals / available causals (auxiliary)'},
            'bootstrap':'5000 paired locus resamples in production; all draws/settings at a locus retained together',
            'figures_generated':completion['all_fits_valid']})
        (out/'README.txt').write_text('S2.1 v9 rerun. Experiment 1: low/correlated causal sets, L=2,3, normal effects, in-sample LD. Experiment 2: unrestricted L=3, normal effects, in-sample and five nested reference sizes. Same 20 loci; exact regional PVE 0.005. Native RSparsePro sets for both variants. Primary tables use complete valid method/LD trajectories within each association dataset. Nonconverged valid fits are retained. Missing/terminal-error fits remain explicit. Figures require all planned fits to be valid. Missing causals stay in the primary power denominator. Tuning checks can fail simultaneously; final zero variance can reflect fallback.\n')
        temp=work()/'report.zip.partial'
        with zipfile.ZipFile(temp,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(out.iterdir()):
                if p.is_file() and p.suffix!='.lock':z.write(p,'report/'+p.name)
        os.replace(temp,work()/'report.zip')
        print('Report:',out,completion,flush=True)

if __name__=='__main__':main()
