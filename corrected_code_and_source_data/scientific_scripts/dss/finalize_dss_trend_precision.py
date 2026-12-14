#!/usr/bin/env python3
"""Apply the approved 1e-12 adjacent-class tie rule to the pinned completed DSS union.

The model, p-values, BH values, union membership and numerical plotting values
are unchanged. Only three native trend labels change, with an explicit ledger.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

UNION_SHA256 = '49e4be944fab84fbcf7d1375ca5e6ca8838d558dc1e005cc4b94d974da4c56ed'
R_SHA256 = '300db3dd723a266812f080a48d94a24e384dfa144e9d917cd59064f167ba98c5'
TOLERANCE = 1e-12
EXPECTED_CHANGED = {'NW_026262626.1:16352482', 'NW_026262671.1:2374655', 'NW_026262723.1:105151240'}
TRENDS = ['Increasing','Decreasing','Flat/Irregular']
REGIONS = ['Gene Body',"5' Regulatory Region",'Intergenic']
AGES = ['Young','Intermediate','Old']
MC = ['MC09','MC24','MC14','MC15','MC18','MC19']


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return pd.read_csv(path,sep='\t',float_precision='round_trip',low_memory=False)


def classified(y,i,o,tolerance):
    ans=np.repeat('Flat/Irregular',len(y)).astype(object)
    valid=np.isfinite(y)&np.isfinite(i)&np.isfinite(o)
    ans[valid&((i-y)>tolerance)&((o-i)>tolerance)&((o-y)>=.10)]='Increasing'
    ans[valid&((y-i)>tolerance)&((i-o)>tolerance)&((y-o)>=.10)]='Decreasing'
    return ans


def column_digest(series):
    """Value digest, independent of gz bytes or decimal field padding."""
    h=hashlib.sha256()
    if pd.api.types.is_float_dtype(series):
        for x in series.to_numpy():
            h.update(('NA' if np.isnan(x) else float(x).hex()).encode());h.update(b'\n')
    else:
        for x in series:
            h.update(str(x).encode());h.update(b'\n')
    return h.hexdigest()


def bounded_fraction_candidates(x,bound=10000):
    """All reduced fractions with denominator<=bound that round to this double.

    This is a bounded illustrative interpretation of an exported ratio. It does
    not identify the original methylated/total read counts.
    """
    if not np.isfinite(x):return []
    ans=set()
    for q in range(1,bound+1):
        p=round(float(x)*q)
        f=Fraction(p,q)
        if float(f)==float(x):ans.add(f)
    return sorted(ans)


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--native-reports',type=Path,required=True)
    ap.add_argument('--source-script',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    reports=args.native_reports.resolve();out=args.output.resolve()
    if reports==out or reports in out.parents:
        raise ValueError('Output must be separate from native reports.')
    out.mkdir(parents=True,exist_ok=True)
    source=reports/'DML_union_fdr05_complete_plot_data.tsv.gz'
    if sha(source)!=UNION_SHA256 or sha(args.source_script)!=R_SHA256:
        raise ValueError('Source checksum differs from the reviewed completed analysis.')
    native=read(source)
    y,i,o=native[[a+'_mean' for a in AGES]].to_numpy().T
    raw_rule=classified(y,i,o,0)
    if not np.array_equal(raw_rule,native.trend):raise ValueError('Native trend reproduction failed.')
    stable=classified(y,i,o,TOLERANCE)
    changed=stable!=raw_rule
    if set(native.loc[changed,'locus'])!=EXPECTED_CHANGED:
        raise ValueError('Changed loci differ from the three reviewed rounding cases.')
    if not np.all(native.loc[changed,'trend']=='Decreasing') or not np.all(stable[changed]=='Flat/Irregular'):
        raise ValueError('Unexpected transition.')

    final=native.copy()
    final.insert(final.columns.get_loc('trend')+1,'native_trend',native.trend)
    final['trend']=stable
    target=out/'DML_union_fdr05_final_plot_data.tsv.gz'
    final.to_csv(target,sep='\t',index=False,float_format='%.17g',compression={'method':'gzip','mtime':0})
    back=read(target)
    field_checks=[]
    for c in native:
        source_column=c if c!='trend' else 'native_trend'
        orig=column_digest(native[c]);new=column_digest(back[source_column])
        passed=orig==new
        field_checks.append({'native_column':c,'final_verified_column':source_column,'native_value_SHA256':orig,'final_value_SHA256':new,'identical':passed})
        if not passed:raise ValueError('Unintended field change: '+c)
    if not np.array_equal(back.trend,stable):raise ValueError('Final trend roundtrip differs.')
    pd.DataFrame(field_checks).to_csv(out/'DSS_original_field_preservation.tsv',sep='\t',index=False)

    ledger=native.loc[changed,['locus','row_index','region','trend','Young_mean','Intermediate_mean','Old_mean','Intermediate_minus_Young','Old_minus_Young']+[s+'_raw_beta' for s in MC]+[a+'_class_z' for a in AGES]].copy()
    ledger=ledger.rename(columns={'trend':'native_trend'})
    ledger.insert(4,'final_trend',stable[changed])
    ledger['Young_minus_Intermediate']=ledger.Young_mean-ledger.Intermediate_mean
    ledger['adjacent_tie_tolerance']=TOLERANCE
    ledger['reason']='Adjacent Young and Intermediate means differ only by machine rounding; interpreted as a tie.'
    ledger.to_csv(out/'DSS_three_locus_trend_correction_ledger.tsv',sep='\t',index=False,float_format='%.17g')

    rational=[];fraction_cache={}
    rational_means={}
    for _,row in ledger.iterrows():
        rational_means[row.locus]={}
        for j,age in enumerate(AGES):
            fvalues=[]
            for s in MC[2*j:2*j+2]:
                x=row[s+'_raw_beta']
                if np.isfinite(x):
                    key=float(x).hex()
                    if key not in fraction_cache:fraction_cache[key]=bounded_fraction_candidates(x)
                    candidates=fraction_cache[key]
                    if len(candidates)!=1:raise ValueError('Illustrative bounded fraction not uniquely supported.')
                    f=candidates[0];fvalues.append(f)
                    rational.append({'locus':row.locus,'age_class':age,'specimen':s,'archived_raw_beta':x,'illustrative_reduced_fraction':str(f),'max_denominator_searched':10000,'distinct_fractions_rounding_to_archived_double':len(candidates),'fraction_roundtrips_exactly':float(f)==x,'original_read_counts_inferred':False})
                else:
                    rational.append({'locus':row.locus,'age_class':age,'specimen':s,'archived_raw_beta':np.nan,'illustrative_reduced_fraction':'unobserved','max_denominator_searched':10000,'distinct_fractions_rounding_to_archived_double':0,'fraction_roundtrips_exactly':True,'original_read_counts_inferred':False})
            rational_means[row.locus][age]=str(sum(fvalues)/len(fvalues))
    pd.DataFrame(rational).to_csv(out/'DSS_ratio_interpretations_not_read_counts.tsv',sep='\t',index=False,float_format='%.17g')

    tolerance_rows=[]
    for t in [0.0,8*np.finfo(float).eps,1e-14,1e-12,1e-10]:
        a=classified(y,i,o,t);v=pd.Series(a).value_counts()
        tolerance_rows.append({'absolute_adjacent_tie_tolerance':t,'Increasing':int(v['Increasing']),'Decreasing':int(v['Decreasing']),'Flat_Irregular':int(v['Flat/Irregular']),'changed_native_loci':int((a!=raw_rule).sum()),'changed_locus_ids':'|'.join(native.loc[a!=raw_rule,'locus'])})
    pd.DataFrame(tolerance_rows).to_csv(out/'DSS_tolerance_sensitivity.tsv',sep='\t',index=False,float_format='%.17g')
    diffs=np.concatenate([abs(i-y),abs(o-i)]);positive=np.sort(diffs[diffs>0])
    eps_edges=positive[positive<1e-14];genuine=positive[positive>=1e-14]
    endpoints=abs(abs(o-y)-.10)<1e-14
    monotonic=((y<i)&(i<o))|((y>i)&(i>o))

    counts=[]
    for version,data in [('native',native),('final_stable',final)]:
        for trend in TRENDS:
            counts.append({'version':version,'trend':trend,'loci':int(data.trend.eq(trend).sum())})
    pd.DataFrame(counts).to_csv(out/'DSS_native_and_final_trend_counts.tsv',sep='\t',index=False)
    regional=[]
    for region in REGIONS:
        for trend in TRENDS:
            n=int(((final.trend==trend)&(final.region==region)).sum());den=int((final.trend==trend).sum())
            regional.append({'trend':trend,'region':region,'N':n,'trend_total':den,'proportion_within_trend':n/den})
    pd.DataFrame(regional).to_csv(out/'DML_region_composition_within_trend_final.tsv',sep='\t',index=False,float_format='%.17g')
    means=[]
    for trend in TRENDS:
        subset=final[final.trend==trend]
        for age in AGES:
            raw=subset[age+'_mean'];z=subset[age+'_class_z']
            means.append({'trend':trend,'age_class':age,'loci_in_class':len(subset),'finite_raw':int(np.isfinite(raw).sum()),'mean_raw_beta':float(raw.mean()),'finite_z':int(np.isfinite(z).sum()),'mean_z':float(z.mean())})
    pd.DataFrame(means).to_csv(out/'DML_age_trajectory_means_final_raw_and_z.tsv',sep='\t',index=False,float_format='%.17g')
    summary={
        'status':'completed',
        'purpose':'Approved correction of floating-point adjacent-class ties under intended strict monotonic trend rule; no DSS refit',
        'native_union_SHA256':UNION_SHA256,'reviewed_DSS_source_R_SHA256':R_SHA256,
        'postprocessing_script_SHA256':sha(Path(__file__).resolve()),
        'adjacent_class_tie_tolerance':TOLERANCE,
        'rule':'Increasing: Intermediate-Young>1e-12 and Old-Intermediate>1e-12 and Old-Young>=0.10; Decreasing: Young-Intermediate>1e-12 and Intermediate-Old>1e-12 and Young-Old>=0.10; otherwise Flat/Irregular. Missing class means remain Flat/Irregular.',
        'model_and_union_unchanged':True,'native_rows':len(native),'final_rows':len(final),
        'native_columns_verified_unchanged':len(field_checks),'native_trend_preserved_as':'native_trend','final_plotting_class_column':'trend',
        'changed_loci':ledger.locus.to_list(),'changed_count':int(changed.sum()),
        'native_trend_counts':{k:int(v) for k,v in native.trend.value_counts().items()},
        'final_trend_counts':{k:int(v) for k,v in final.trend.value_counts().items()},
        'final_directional_loci':int(final.trend.ne('Flat/Irregular').sum()),
        'epsilon_nonzero_adjacent_difference_count':len(eps_edges),'epsilon_nonzero_adjacent_difference_values':sorted(set(float(x) for x in eps_edges)),
        'minimum_other_positive_adjacent_difference':float(genuine.min()),
        'endpoint_difference_within_1e_minus_14_of_0_1_count':int(endpoints.sum()),
        'such_endpoint_rows_with_strict_monotonic_order':int((endpoints&monotonic).sum()),
        'endpoint_threshold_changed':False,
        'illustrative_rational_class_means':rational_means,
        'ratio_interpretation_limit':'Unique reduced fractions among denominators <=10,000 that round to the exported doubles; these illustrate equality of class means and do not recover original methylated or coverage read counts.',
        'unchanged_native_reports':['DSS coefficient statistics, P and contrast BH FDR','20,236-locus union membership, row order and coordinates','Six raw beta, six sample z and three class mean and z fields','Union-wide regional counts and native selected-versus-remainder Fisher results'],
        'changed_derived_reports':['Trend labels for three loci','Trend totals and directional total','Within-trend regional composition','Across-locus trajectory means within each final trend'],
        'output_SHA256':{p.name:sha(p) for p in out.iterdir() if p.is_file() and p.name!='DSS_trend_precision_finalization.json'},
    }
    if sha(source)!=UNION_SHA256:raise ValueError('Native source changed during processing.')
    (out/'DSS_trend_precision_finalization.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:summary[k] for k in ['status','native_rows','final_rows','native_columns_verified_unchanged','changed_count','final_trend_counts','final_directional_loci','minimum_other_positive_adjacent_difference']},indent=2))


if __name__=='__main__':main()
