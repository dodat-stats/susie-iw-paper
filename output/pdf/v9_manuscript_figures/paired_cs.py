"""Match reported reference-IW and in-sample RSS sets by common true SNPs.

The observational unit is a distinct pair of CSs within an association dataset
and reference panel. Multiple common causal SNPs do not duplicate a pair.
All qualifying pairs are retained; a CS can participate in several pairs.
"""
from pathlib import Path
import hashlib
import json
import zipfile
import numpy as np
import pandas as pd

FIT_KEYS=['experiment','task','h2','panel','method']
PAIR_KEYS=['experiment','task','h2','panel','iw_cs_index','rss_cs_index']
BIN_LABELS=['1','2','3-5','6-10','>10']


def pair_sets(sets):
    assert not sets.duplicated(FIT_KEYS+['native_cs_index']).any()
    eligible=sets[sets.retained.eq(True)&sets.contains_causal.eq(True)].copy()
    eligible['parsed_causes']=eligible.causal_indices.map(lambda v:frozenset(json.loads(v)))
    assert eligible.parsed_causes.map(len).eq(eligible.causal_count).all()
    assert eligible.purity.ge(.5).all() and eligible['size'].ge(1).all()
    study=eligible[eligible.method.eq('RSS')&eligible.panel.eq('in_sample')]
    references=eligible[eligible.method.eq('IW')&eligible.panel.ne('in_sample')]
    lookup={key:list(g.itertuples(index=False)) for key,g in study.groupby(['experiment','task','h2'])}
    pairs=[]
    for iw in references.itertuples(index=False):
        for rss in lookup.get((iw.experiment,iw.task,iw.h2),[]):
            common=iw.parsed_causes & rss.parsed_causes
            if not common:continue
            for name in ['region','draw','L_true','sequence_length','length_mb','locus_replicate']:
                assert getattr(iw,name)==getattr(rss,name),name
            pairs.append(dict(experiment=iw.experiment,task=iw.task,h2=iw.h2,panel=iw.panel,
                region=iw.region,draw=iw.draw,L_true=iw.L_true,length_mb=iw.length_mb,
                iw_cs_index=iw.native_cs_index,rss_cs_index=rss.native_cs_index,
                iw_size=iw.size,rss_size=rss.size,iw_purity=iw.purity,rss_purity=rss.purity,
                shared_causal_count=len(common),shared_causal_indices=json.dumps(sorted(common)),
                iw_causal_indices=json.dumps(sorted(iw.parsed_causes)),
                rss_causal_indices=json.dumps(sorted(rss.parsed_causes)),
                iw_status=getattr(iw,'status',None),rss_status=getattr(rss,'status',None),
                iw_ser_fallback=getattr(iw,'fallback_single_effect',None)))
    result=pd.DataFrame(pairs)
    if not result.empty:
        assert not result.duplicated(PAIR_KEYS).any()
        assert result.shared_causal_count.ge(1).all()
    return result


def histogram(pairs):
    out=pd.DataFrame(index=BIN_LABELS)
    for method,col in [('IW','iw_size'),('RSS_in_sample','rss_size')]:
        counts=pd.cut(pairs[col],[0,1,2,5,10,np.inf],labels=BIN_LABELS).value_counts(sort=False)
        out[method]=counts.reindex(BIN_LABELS,fill_value=0).astype(int)
        assert out[method].sum()==len(pairs)
    out.index.name='size_bin'
    return out


def summary(pairs):
    return dict(n_pairs=len(pairs),n_association_datasets=len(pairs[['experiment','task','h2']].drop_duplicates()),
        n_loci=len(pairs[['experiment','region']].drop_duplicates()),
        n_distinct_IW_sets=len(pairs[['experiment','task','h2','panel','iw_cs_index']].drop_duplicates()),
        n_distinct_in_sample_RSS_sets=len(pairs[['experiment','task','h2','rss_cs_index']].drop_duplicates()),
        n_pairs_sharing_multiple_causal_SNPs=int(pairs.shared_causal_count.gt(1).sum()),
        n_pairs_with_IW_SER_fallback=int(pairs.iw_ser_fallback.eq(True).sum()),
        n_pairs_with_nonconverged_RSS=int(pairs.rss_status.eq('nonconverged').sum()),
        median_IW_size=float(pairs.iw_size.median()),median_in_sample_RSS_size=float(pairs.rss_size.median()),
        mean_IW_size=float(pairs.iw_size.mean()),mean_in_sample_RSS_size=float(pairs.rss_size.mean()),
        fraction_IW_larger=float(pairs.iw_size.gt(pairs.rss_size).mean()),
        fraction_equal=float(pairs.iw_size.eq(pairs.rss_size).mean()),
        fraction_IW_smaller=float(pairs.iw_size.lt(pairs.rss_size).mean()))


def prepare(source,output,experiment,panels):
    source=Path(source);output=Path(output);report=source/experiment/'report'
    archive=source/'v9_results.zip'
    digest=hashlib.sha256(archive.read_bytes()).hexdigest()
    assert digest==(source/'v9_results.zip.sha256').read_text().split()[0]
    with zipfile.ZipFile(archive) as z:
        for filename in ['fit_metrics.csv','credible_sets.csv']:
            assert (report/filename).read_bytes()==z.read(f'{experiment}/report/{filename}')
    fits=pd.read_csv(report/'fit_metrics.csv',usecols=FIT_KEYS+['n_cs','status','scored','fallback_single_effect'])
    select=lambda d:(d.method.eq('IW')&d.panel.isin(panels)) | (d.method.eq('RSS')&d.panel.eq('in_sample'))
    fits=fits[select(fits)].copy()
    assert len(fits)==1800*(len(panels)+1) and not fits.duplicated(FIT_KEYS).any()
    assert fits.scored.eq(True).all() and fits.status.isin(['converged','nonconverged']).all()
    sets=pd.read_csv(report/'credible_sets.csv');sets=sets[select(sets)].copy()
    counts=sets[sets.retained.eq(True)].groupby(FIT_KEYS).size()
    np.testing.assert_array_equal(counts.reindex(pd.MultiIndex.from_frame(fits[FIT_KEYS]),fill_value=0),fits.n_cs)
    sets=sets.merge(fits[FIT_KEYS+['status','fallback_single_effect']],on=FIT_KEYS,validate='many_to_one')
    pairs=pair_sets(sets)
    assert set(pairs.panel)==set(panels)
    # Independently count matches by shared SNP, then deduplicate pair identities.
    eligible=sets[sets.retained.eq(True)&sets.contains_causal.eq(True)].copy()
    eligible['causal_snp']=eligible.causal_indices.map(json.loads)
    eligible=eligible.explode('causal_snp')
    iw=eligible[eligible.method.eq('IW')]
    rss=eligible[eligible.method.eq('RSS')]
    joined=iw.merge(rss,on=['experiment','task','h2','causal_snp'],suffixes=('_iw','_rss'))
    check=joined[['experiment','task','h2','panel_iw','native_cs_index_iw','native_cs_index_rss']].drop_duplicates()
    check.columns=PAIR_KEYS
    assert set(check.itertuples(index=False,name=None))==set(pairs[PAIR_KEYS].itertuples(index=False,name=None))
    stem=f'paired_cs_IW_vs_in_sample_RSS_{experiment}'
    pairs.to_csv(output/(stem+'.csv'),index=False)
    hist=histogram(pairs);hist.to_csv(output/(stem+'_histogram.csv'))
    pd.DataFrame([dict(panel=panel,**summary(g)) for panel,g in pairs.groupby('panel')]).to_csv(output/(stem+'_by_panel.csv'),index=False)
    details=dict(source_sha256=digest,**summary(pairs),
        pairing='All distinct CS pairs sharing at least one true study-index SNP within the same experiment, task and h2; one pair per reference panel',
        inclusion='Reported purity-filtered sets; usual IW fallback included; valid nonconverged fits included',
        weighting='One size from each member per qualifying pair; sets may recur across pairs and across reference conditions',
        independent_explode_join_audit_passed=True)
    (output/(stem+'_summary.json')).write_text(json.dumps(details,indent=2)+'\n')
    return pairs,hist,details


def test_pairing():
    # Two shared causal SNPs still form one pair. Many-to-many matches are
    # retained, while reused SNP IDs in another task/h2 cannot create a match.
    rows=[]
    def add(task,h,method,panel,idx,causal,size=3,retained=True):
        rows.append(dict(experiment='test',task=task,h2=h,region=1,draw=task,L_true=3,
            sequence_length=1000000,length_mb=1.,locus_replicate=1,method=method,panel=panel,
            native_cs_index=idx,causal_indices=json.dumps(causal),causal_count=len(causal),
            contains_causal=bool(causal),size=size,purity=.8,retained=retained))
    add(1,.01,'RSS','in_sample',1,[7,8]);add(1,.01,'RSS','in_sample',2,[9])
    add(1,.01,'IW','B_1',1,[7,8]);add(1,.01,'IW','B_1',2,[8,9]);add(1,.01,'IW','B_100',1,[7,8])
    add(1,.01,'IW','B_1',3,[7],retained=False);add(1,.01,'IW','B_1',4,[])
    add(2,.01,'IW','B_1',1,[7]);add(1,.005,'IW','B_1',1,[7])
    result=pair_sets(pd.DataFrame(rows))
    assert len(result)==4 and result.shared_causal_count.tolist()==[2,1,1,2]
    assert result.task.eq(1).all() and result.h2.eq(.01).all()
    assert histogram(result).sum().eq(4).all()
    both=pair_sets(pd.concat([pd.DataFrame(rows),pd.DataFrame(rows).assign(experiment='second')]))
    stats=summary(both)
    assert len(both)==8 and stats['n_association_datasets']==2 and stats['n_loci']==2
    assert stats['n_distinct_IW_sets']==6 and stats['n_distinct_in_sample_RSS_sets']==4
    np.testing.assert_array_equal(histogram(both),2*histogram(result))
    print('PASS: shared-SNP pairing, pair deduplication, many-to-many matches, purity retention, dataset isolation, and cross-experiment pooling.')

if __name__=='__main__':test_pairing()
