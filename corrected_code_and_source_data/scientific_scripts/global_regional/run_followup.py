#!/usr/bin/env python3
"""Verify the original mask policy, rebuild faithful inputs and regional summaries."""
from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
import sys
import tempfile
from peerj_run_helpers import now,digest,write_json,run_logged,choose_r_command,pack_reports

def selected_mask(output, prior):
    folders=[p for p in output.glob('peerj_mask_policy_*') if p.is_dir()]
    if len(folders)!=1:
        raise RuntimeError('Expected one completed mask-policy comparison')
    report=json.loads((folders[0]/'summary.json').read_text())
    if report.get('status')!='completed' or report.get('selection_allowed') is not True:
        raise RuntimeError('Complete physical-union equality was not verified')
    comparison=report['comparisons']['legacy_vs_inclusive']
    if comparison.get('equal_physical_union') is not True or comparison['totals']['symmetric_difference_bp']!=0:
        raise RuntimeError('The inclusive physical mask differs from the original BED')
    if report['comparisons']['exact_vs_inclusive']['totals']['a_only_bp']!=0:
        raise RuntimeError('Exact mask was not a physical subset of inclusive mask')
    if not all(x['identity_size_mtime_unchanged'] for x in report['input_integrity'].values()):
        raise RuntimeError('A source mask changed during comparison')
    selection=report['selected_mask']
    if selection.get('policy')!='inclusive_ALT' or selection.get('legacy_physical_union_identity_verified') is not True:
        raise RuntimeError('No validated inclusive raw-site selection is present')
    mask=Path(selection['path']).resolve(strict=True)
    if prior.resolve() not in mask.parents or mask.name!='inclusive_transition_sites.bed.gz':
        raise RuntimeError('Selected mask has an unexpected location')
    if digest(mask)!=selection['sha256']:
        raise RuntimeError('Selected mask changed after comparison')
    return mask,report,folders[0]

def table(path):
    with path.open() as source:
        return list(csv.DictReader(source,delimiter='\t'))

def compare_global(prior, rebuilt, output):
    old=table(prior/'corrected_inputs/global_methylation_summary.tsv')
    new=table(rebuilt/'global_methylation_summary.tsv')
    o={r['dataset']:r for r in old};n={r['dataset']:r for r in new}
    if int(o['legacy']['retained_loci'])!=int(n['legacy']['retained_loci']):
        raise RuntimeError('Legacy row count changed between reconstructions')
    for column in ['mean_of_seven_sample_means_percent','pooled_observed_locus_sample_percent']:
        if abs(float(o['legacy'][column])-float(n['legacy'][column]))>1e-10:
            raise RuntimeError('Legacy global results changed between reconstructions')
    old_f=table(prior/'corrected_inputs/source_fingerprints.tsv')
    new_f=table(rebuilt/'source_fingerprints.tsv')
    def raw_hash(rows):
        matches=[r['MD5'] for r in rows if Path(r['path']).name=='bsseq_raw_all_samples.RData']
        if len(matches)!=1: raise RuntimeError('Expected one raw-source fingerprint')
        return matches[0]
    if raw_hash(old_f)!=raw_hash(new_f):
        raise RuntimeError('The raw count object differs from the previous reconstruction')
    if int(n['corrected']['retained_loci'])>int(o['corrected']['retained_loci']):
        raise RuntimeError('The inclusive mask unexpectedly retains more loci than its exact subset')
    rows=[]
    for label,row in [('legacy_original',o['legacy']),('exact_ALT_candidate',o['corrected']),
                      ('original_variant_set_corrected_coordinates',n['corrected'])]:
        rows.append({'comparison_dataset':label,**row})
    with (output/'global_three_way_comparison.tsv').open('x',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter='\t')
        writer.writeheader();writer.writerows(rows)
    return {'raw_source_MD5_unchanged':True,'legacy_global_results_reproduced':True,
            'legacy_mean_percent':float(o['legacy']['mean_of_seven_sample_means_percent']),
            'exact_candidate_mean_percent':float(o['corrected']['mean_of_seven_sample_means_percent']),
            'faithful_variant_set_mean_percent':float(n['corrected']['mean_of_seven_sample_means_percent'])}

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project',required=True)
    parser.add_argument('--prior-run',required=True)
    args=parser.parse_args(argv)
    project=Path(args.project).expanduser().resolve(strict=True)
    prior=Path(args.prior_run).expanduser().resolve(strict=True)
    if not project.is_dir() or not prior.is_dir():
        raise ValueError('Project and previous reconstruction must be directories')
    scripts=Path(__file__).resolve().parent
    names=['peerj_compare_masks.py','peerj_rebuild_bsseq.R','peerj_preflight.R',
           'peerj_regional_rebuild.R','peerj_run_helpers.py']
    if not all((scripts/n).is_file() for n in names):
        raise RuntimeError('Package incomplete. Extract all files from the ZIP.')
    output=Path(tempfile.mkdtemp(prefix='peerj_followup.',dir=project))
    state={'status':'running','started_utc':now(),'project':str(project),
           'prior_rebuild_run':str(prior),'output_directory':str(output),
           'VCF_rescanned':False,'stage_exit_status':{},
           'script_SHA256':{n:digest(scripts/n) for n in names+['run_followup.py']}}
    write_json(output/'run_status.json',state)
    print('New isolated follow-up folder:',output,flush=True)
    result=1
    try:
        rcmd=choose_r_command();state['R_command']=rcmd
        stages=[('object_preflight',rcmd+['--vanilla',str(scripts/'peerj_preflight.R'),
                   str(scripts/'peerj_rebuild_bsseq.R')]),
                ('regional_preflight',rcmd+['--vanilla',str(scripts/'peerj_regional_rebuild.R'),
                   '--preflight'])]
        for name,command in stages:
            code=run_logged(command,output/(name+'.log'))
            state['stage_exit_status'][name]=code
            if code:raise RuntimeError(name+' failed before any full mask comparison or object rebuild')
        command=[sys.executable,str(scripts/'peerj_compare_masks.py'),'--project',str(project),
                 '--rebuild-run',str(prior),'--output-parent',str(output)]
        code=run_logged(command,output/'mask_comparison.log')
        state['stage_exit_status']['mask_comparison']=code
        if code==2:
            raise RuntimeError('Mask comparison completed but physical sets differ. Selection and downstream work are paused for review.')
        if code:raise RuntimeError('Physical mask comparison failed; no new input was selected')
        mask,policy,policy_dir=selected_mask(output,prior)
        state['mask_policy_report']=str(policy_dir/'summary.json')
        state['selected_mask']=policy['selected_mask']
        write_json(output/'run_status.json',state)
        rebuilt=output/'corrected_inputs'
        command=rcmd+['--vanilla',str(scripts/'peerj_rebuild_bsseq.R'),str(project),str(rebuilt),str(mask)]
        code=run_logged(command,output/'input_rebuild.log')
        state['stage_exit_status']['input_rebuild']=code
        if code or not (rebuilt/'COMPLETED.txt').is_file() or (rebuilt/'FAILED.txt').exists():
            raise RuntimeError('Faithful-mask input reconstruction did not complete')
        state['global_comparison']=compare_global(prior,rebuilt,output)
        new6=rebuilt/'bsseq_snp_masked.RData'
        state['verified_six_sample_input']=str(new6)
        write_json(output/'run_status.json',state)
        regional=output/'regional_analysis'
        command=rcmd+['--vanilla',str(scripts/'peerj_regional_rebuild.R'),str(project),str(new6),str(regional)]
        code=run_logged(command,output/'regional_rebuild.log')
        state['stage_exit_status']['regional_analysis']=code
        if code or not (regional/'COMPLETED.txt').is_file() or (regional/'FAILED.txt').exists():
            raise RuntimeError('Regional stage did not complete. Completed input objects remain available.')
        state['status']='completed';state['completed_utc']=now()
        state['regional_output_directory']=str(regional)
        result=0
    except (Exception,KeyboardInterrupt) as exc:
        state['status']='interrupted' if isinstance(exc,KeyboardInterrupt) else 'failed'
        state['error']=str(exc) or type(exc).__name__
        state['stopped_utc']=now()
        result=130 if isinstance(exc,KeyboardInterrupt) else 1
        print('Follow-up stopped:',state['error'],flush=True)
    finally:
        write_json(output/'run_status.json',state)
        archive=pack_reports(output)
        print('\nSmall report archive to download and attach:',archive,flush=True)
        print('New masks/objects/profiles remain in:',output,flush=True)
        print('Status:',state['status'],flush=True)
        if result:print('Attach the report even after a stop; preserve completed intermediate outputs.',flush=True)
        else:print('Mask identity, input reconstruction and regional summaries completed. S1/DSS/final figures remain separate.',flush=True)
    return result

if __name__=='__main__':
    raise SystemExit(main())
