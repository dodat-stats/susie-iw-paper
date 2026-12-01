"""Evaluate at checkpoint time; report from small archived records without LD."""
import argparse,json,os,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from common import config,work,task_map,panels,hlabel,read,atomic_json,region_summary_dir,lock

def read_table(path):
    with path.open('r') as f:return pd.read_csv(f,sep='\t')

def evaluate_saved(out,tr,R,full_truth=None):
    row=read(out/'summary.json');row['n_cs_native']=row.get('n_cs');row['scored']=row['status'] in ('converged','nonconverged','budget_exhausted','stopping_unknown')
    row['report_policy']='valid_fits_including_nonconverged; native_CARMA_sets; SuSiE_exact_purity_0.5; full_causal_denominator'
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
        retain=row['method']=='CARMA' or purity>=config()['fitting']['min_abs_corr']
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
                        if method=='CARMA' and (root/'outliers.json').exists():
                            flagged=read(root/'outliers.json')
                            traces.extend({**ids,'panel_variant_index':i,'study_variant_index':j} for i,j in zip(flagged['panel_indices'],flagged['study_indices']))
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
                         ('iw_initializations',starts),('carma_outlier_indices',traces)]:
            tab.to_csv(out/(name+'.csv'),index=False)
        atomic_json(out/'causal_configurations.json',truth)
        for t in truth:
            r=t['max_abs_causal_correlation']
            assert t['design']=='unrestricted' or (r<.2 if t['design']=='low' else .2<r<.5)
            if t['design']!='unrestricted':assert t['normal_effects_before_scaling']==[1.]*t['L_true']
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
            carma=valid[valid.method.eq('CARMA')]
            carma.to_csv(out/'carma_outlier_fits.csv',index=False)
            if not carma.empty:
                carma.groupby(['panel']).agg(n=('task','size'),flagged=('removed_count','sum'),
                    causal_flagged=('removed_causal','sum'),mean_flagged=('removed_count','mean'),
                    draws_with_causal_flagged=('removed_causal',lambda x:int((x>0).sum())),
                    available_causals=('n_causal_available','sum')).to_csv(out/'carma_outlier_summary.csv')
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
        (out/'README.txt').write_text('CARMA comparison matching v9 experiment 2: 20 loci, five draws, L=3, normal effects, h2=0.005, in-sample plus five nested reference panels. CARMA uses tau=0.00192073 (N=200000, 1% prior PVE bound); no simulation truth tunes the prior. Native CARMA sets are retained. Primary tables require complete valid four-method/six-panel trajectories. Valid search-limit fits are retained and labelled. Missing/terminal errors remain explicit; figures require all planned fits to be valid. Full original causal denominator, including unavailable SNPs. CARMA_SuSiE runtime includes shared CARMA time; do not sum method totals as total compute consumed.\n')
        temp=work()/'report.zip.partial'
        with zipfile.ZipFile(temp,'w',zipfile.ZIP_DEFLATED) as z:
            for p in sorted(out.iterdir()):
                if p.is_file() and p.suffix!='.lock':z.write(p,'report/'+p.name)
        os.replace(temp,work()/'report.zip')
        print('Report:',out,completion,flush=True)

if __name__=='__main__':main()
