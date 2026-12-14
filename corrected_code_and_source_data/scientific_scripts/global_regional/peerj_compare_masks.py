#!/usr/bin/env python3
"""Compare complete physical mask unions using existing BEDs; never rescan VCF."""
from __future__ import annotations
import argparse
import collections
import contextlib
import datetime as dt
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import traceback

MAX_LINE = 1024*1024

def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def write_json(path, obj):
    temp=path.with_name(path.name+'.new')
    temp.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
    os.replace(temp,path)

def signature(path):
    s=path.stat()
    return {'path':str(path),'size_bytes':s.st_size,'mtime_ns':s.st_mtime_ns,
            'device':s.st_dev,'inode':s.st_ino}

def sha256_file(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''): h.update(block)
    return h.hexdigest()

@contextlib.contextmanager
def open_text(path):
    with path.open('rb') as f: magic=f.read(2)
    opener=gzip.open if magic==b'\x1f\x8b' else open
    with opener(path,'rt',encoding='ascii',newline='') as f: yield f

def bounded_lines(source):
    line_no=0
    while True:
        line=source.readline(MAX_LINE+1)
        if not line:return
        line_no+=1
        if len(line)>MAX_LINE:raise ValueError(f'BED line {line_no}: excessive length')
        yield line_no,line

def normalize_bed(path, label, tempdir, expect_one_base=False, lengths=None):
    """Merge overlapping/adjacent intervals in each contiguous sorted block."""
    folder=tempdir/label;folder.mkdir()
    contigs={};current=None;writer=None;pending=None;last_start=None
    n=0;raw_bp=0
    def emit_pending():
        if pending is None:return
        start,end=pending
        line=f'{start}\t{end}\n'
        writer.write(line)
        contigs[current]['hash'].update(line.encode('ascii'))
        contigs[current]['union_intervals']+=1
        contigs[current]['union_bp']+=end-start
    def close_block():
        if current is None:return
        emit_pending();writer.close()
        rec=contigs[current]
        rec['canonical_interval_sha256']=rec.pop('hash').hexdigest()
    try:
        with open_text(path) as source:
            for line_no,line in bounded_lines(source):
                if not line.strip():continue
                if line.startswith(('#','track ','browser ')):continue
                fields=line.rstrip('\r\n').split('\t')
                if len(fields)<3:raise ValueError(f'{label} line {line_no}: fewer than three BED columns')
                chrom=fields[0]
                if not chrom or any(c.isspace() for c in chrom):raise ValueError('Invalid BED sequence name')
                try:start,end=int(fields[1]),int(fields[2])
                except ValueError:raise ValueError(f'{label} line {line_no}: noninteger interval')
                if start<0 or end<=start:raise ValueError(f'{label} line {line_no}: invalid interval')
                if expect_one_base and end-start!=1:raise ValueError(f'{label}: raw mask must have width one')
                if lengths is not None and chrom in lengths and lengths[chrom] is not None and end>lengths[chrom]:
                    raise ValueError(f'{label}: interval exceeds declared reference length')
                if chrom!=current:
                    close_block()
                    if chrom in contigs:raise ValueError(f'{label}: sequence block revisited: {chrom}')
                    current=chrom;last_start=None;pending=None
                    target=folder/f'{len(contigs):06d}.tsv.gz'
                    writer=gzip.open(target,'wt',encoding='ascii',compresslevel=1,newline='')
                    contigs[chrom]={'file':str(target),'input_records':0,'input_width_sum':0,
                                   'union_intervals':0,'union_bp':0,'hash':hashlib.sha256()}
                if last_start is not None and start<last_start:
                    raise ValueError(f'{label}: decreasing start on {chrom} at line {line_no}')
                last_start=start
                rec=contigs[chrom];rec['input_records']+=1;rec['input_width_sum']+=end-start
                n+=1;raw_bp+=end-start
                if pending is None:pending=(start,end)
                elif start<=pending[1]:pending=(pending[0],max(pending[1],end))
                else:emit_pending();pending=(start,end)
                if n%5000000==0:print(f'{label}: normalized {n:,} input intervals',flush=True)
        close_block();writer=None
    finally:
        if writer is not None:writer.close()
    if not n:raise ValueError(f'{label}: mask is empty')
    public={c:{k:v for k,v in row.items() if k!='file'} for c,row in contigs.items()}
    canonical={c:{k:row[k] for k in ('union_intervals','union_bp','canonical_interval_sha256')}
               for c,row in public.items()}
    manifest_hash=hashlib.sha256(json.dumps(canonical,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    result={'input_records':n,'input_width_sum':raw_bp,'sequence_count':len(contigs),
            'union_intervals':sum(x['union_intervals'] for x in contigs.values()),
            'union_bp':sum(x['union_bp'] for x in contigs.values()),
            'canonical_contig_manifest_sha256':manifest_hash,'contigs':public}
    return result,contigs

def intervals(path):
    if path is None:return
    with gzip.open(path,'rt',encoding='ascii') as f:
        for line in f:
            start,end=line.rstrip('\n').split('\t')
            yield int(start),int(end)

def compare_contig(a_path,b_path):
    """Full streamed set comparison; hashes are additional checks, not shortcuts."""
    ai=iter(intervals(a_path));bi=iter(intervals(b_path))
    a=next(ai,None);b=next(bi,None)
    counts={'intersection_bp':0,'a_only_bp':0,'b_only_bp':0,
            'a_only_intervals':0,'b_only_intervals':0}
    examples={'a_only':[],'b_only':[]};last={'a_only':None,'b_only':None}
    def emit(kind,start,end):
        if end<=start:return
        counts[kind+'_bp']+=end-start
        if last[kind]!=start:counts[kind+'_intervals']+=1
        last[kind]=end
        if len(examples[kind])<3:examples[kind].append([start,end])
    while a is not None or b is not None:
        if b is None:
            emit('a_only',*a);a=next(ai,None)
        elif a is None:
            emit('b_only',*b);b=next(bi,None)
        elif a[1]<=b[0]:
            emit('a_only',*a);a=next(ai,None)
        elif b[1]<=a[0]:
            emit('b_only',*b);b=next(bi,None)
        else:
            if a[0]<b[0]:emit('a_only',a[0],b[0])
            elif b[0]<a[0]:emit('b_only',b[0],a[0])
            end=min(a[1],b[1]);counts['intersection_bp']+=end-max(a[0],b[0])
            a=(end,a[1]) if end<a[1] else next(ai,None)
            b=(end,b[1]) if end<b[1] else next(bi,None)
    counts['symmetric_difference_bp']=counts['a_only_bp']+counts['b_only_bp']
    counts['equal_physical_union']=counts['symmetric_difference_bp']==0
    counts['examples_zero_based_half_open']=examples
    return counts

def compare_masks(a_name,a,b_name,b):
    rows=[];totals=collections.Counter()
    for chrom in sorted(set(a)|set(b)):
        ar=a.get(chrom,{});br=b.get(chrom,{})
        result=compare_contig(ar.get('file'),br.get('file'))
        assert result['intersection_bp']+result['a_only_bp']==ar.get('union_bp',0)
        assert result['intersection_bp']+result['b_only_bp']==br.get('union_bp',0)
        hash_equal=(ar.get('canonical_interval_sha256')==br.get('canonical_interval_sha256'))
        if result['equal_physical_union'] and ar and br and not hash_equal:
            raise RuntimeError('Equal physical unions have inconsistent canonical interval hashes')
        for k,v in result.items():
            if k.endswith('_bp') or k.endswith('_intervals'):totals[k]+=v
        rows.append({'sequence':chrom,'a_union_bp':ar.get('union_bp',0),
                     'b_union_bp':br.get('union_bp',0),'canonical_hashes_equal':hash_equal,**result})
    return {'a':a_name,'b':b_name,'totals':dict(totals),
            'equal_physical_union':totals['symmetric_difference_bp']==0,'per_sequence':rows}

def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project',required=True)
    parser.add_argument('--rebuild-run',required=True)
    parser.add_argument('--output-parent',required=True)
    args=parser.parse_args(argv)
    project=Path(args.project).expanduser().resolve(strict=True)
    prior=Path(args.rebuild_run).expanduser().resolve(strict=True)
    parent=Path(args.output_parent).expanduser().resolve(strict=True)
    if not all(p.is_dir() for p in (project,prior,parent)):
        raise ValueError('Project, prior run and output parent must be existing directories')
    out=Path(tempfile.mkdtemp(prefix='peerj_mask_policy_',dir=parent))
    tempdir=out/'normalization_temporary';tempdir.mkdir()
    print('New mask-policy comparison folder:',out,flush=True)
    summary={'status':'running','started_utc':now(),'project':str(project),
             'prior_rebuild_run':str(prior),'source_inputs_read_only':True,
             'VCF_rescanned':False,'selection_allowed':False,'selected_mask':None,
             'comparison_method':'Full streamed canonical interval unions, with explicit physical symmetric differences',
             'coordinate_convention':'Zero-based half-open physical variant-site intervals'}
    write_json(out/'summary.json',summary)
    code=1;paths={};before={}
    try:
        previous=json.loads((prior/'run_status.json').read_text())
        if previous.get('status')!='completed':
            raise RuntimeError('Prior reconstruction run is not marked completed')
        folders=[p for p in prior.glob('peerj_transition_mask_*') if p.is_dir()]
        if len(folders)!=1:raise RuntimeError('Expected exactly one mask-builder folder in prior run')
        maskdir=folders[0]
        manifest=json.loads((maskdir/'summary.json').read_text())
        if manifest.get('status')!='completed' or manifest.get('input_identity_size_mtime_unchanged') is not True:
            raise RuntimeError('Original mask construction is not successfully completed')
        if manifest.get('CpG_partner_expansion_applied') is not False:
            raise RuntimeError('Expected raw physical variant-site masks without partner expansion')
        paths['legacy']=(project.parent/'Mytilus-WGS/snps/mask_all_snps_partner.bed.gz').resolve(strict=True)
        for policy in ('exact','inclusive'):
            meta=manifest['outputs'][policy]
            path=Path(meta['path']).resolve(strict=True)
            if path.parent!=maskdir.resolve() or path.name!=policy+'_transition_sites.bed.gz':
                raise RuntimeError(f'{policy}: unexpected mask path in prior manifest')
            if meta.get('raw_variant_site_width')!=1 or path.stat().st_size!=meta.get('size_bytes'):
                raise RuntimeError(f'{policy}: mask metadata does not match prior construction')
            paths[policy]=path
        summary['source_manifest']=str(maskdir/'summary.json')
        summary['source_policies']={k:manifest[k] for k in ('exact_policy','inclusive_policy','selection_ignores')}
        summary['source_VCF_header']={k:manifest['source_header'][k]
            for k in ('reference_headers','sample_names','sample_count','header_sha256')}
        for label,path in paths.items():
            if not path.is_file():raise RuntimeError(f'{label}: input is not a file')
            before[label]=signature(path)
            print('Fingerprinting existing mask:',label,flush=True)
            before[label]['sha256']=sha256_file(path)
            if label!='legacy' and before[label]['sha256']!=manifest['outputs'][label]['sha256']:
                raise RuntimeError(f'{label}: mask SHA256 does not match completed builder output')
        summary['input_files']=before
        write_json(out/'summary.json',summary)
        normalized={};public={}
        for label,path in paths.items():
            print('Normalizing interval union:',label,flush=True)
            public[label],normalized[label]=normalize_bed(path,label,tempdir,
                expect_one_base=label!='legacy',lengths=manifest['source_header']['contig_lengths'])
            if label!='legacy':
                expected=manifest['counts'][label+'_unique_coordinates']
                if public[label]['union_bp']!=expected:
                    raise RuntimeError(f'{label}: union size differs from builder unique-site count')
            summary['normalized_masks']=public
            write_json(out/'summary.json',summary)
        pairs={}
        for a,b in (('legacy','inclusive'),('legacy','exact'),('exact','inclusive')):
            key=a+'_vs_'+b
            print('Comparing every physical interval:',key,flush=True)
            pairs[key]=compare_masks(a,normalized[a],b,normalized[b])
            (out/(key+'.json')).write_text(json.dumps(pairs[key],indent=2,sort_keys=True)+'\n')
            summary.setdefault('comparisons',{})[key]={k:v for k,v in pairs[key].items() if k!='per_sequence'}
        integrity={}
        for label,path in paths.items():
            after=signature(path)
            unchanged=all(after[k]==before[label][k] for k in ('size_bytes','mtime_ns','device','inode'))
            integrity[label]={'after':after,'identity_size_mtime_unchanged':unchanged}
        summary['input_integrity']=integrity
        if not all(x['identity_size_mtime_unchanged'] for x in integrity.values()):
            raise RuntimeError('A source mask changed during the interval comparison')
        if pairs['exact_vs_inclusive']['totals']['a_only_bp']!=0:
            raise RuntimeError('Exact physical mask is not a subset of the inclusive physical mask')
        equal=pairs['legacy_vs_inclusive']['equal_physical_union']
        summary['selection_allowed']=equal
        if equal:
            summary['selected_mask']={'policy':'inclusive_ALT','path':str(paths['inclusive']),
                'sha256':before['inclusive']['sha256'],
                'union_bp':public['inclusive']['union_bp'],
                'legacy_physical_union_identity_verified':True,
                'selection_reason':'Inclusive raw variant sites have exactly the same complete physical union as the actually applied legacy BED'}
            code=0
        else:
            summary['selection_reason']='Inclusive raw mask differs from actual legacy BED; review the measured differences before selecting inputs'
            code=2
        summary['status']='completed'
        summary['completed_utc']=now()
    except (Exception,KeyboardInterrupt) as exc:
        summary['status']='interrupted' if isinstance(exc,KeyboardInterrupt) else 'failed'
        summary['error']=str(exc) or type(exc).__name__
        summary['traceback']=traceback.format_exc()
        summary['stopped_utc']=now()
        summary['selection_allowed']=False
        summary['selected_mask']=None
        code=130 if isinstance(exc,KeyboardInterrupt) else 1
    finally:
        shutil.rmtree(tempdir)
        summary['normalization_temporary_files_removed']=True
        write_json(out/'summary.json',summary)
        lines=['Complete physical mask-union comparison','Status: '+summary['status'],
               'Automatic inclusive selection allowed: '+str(summary['selection_allowed']),
               'No VCF rescan, variant calling or original-input write was performed.']
        for key,result in summary.get('comparisons',{}).items():
            t=result['totals']
            lines.append(f'{key}: intersection={t["intersection_bp"]}; a_only={t["a_only_bp"]}; b_only={t["b_only_bp"]}; symmetric_difference={t["symmetric_difference_bp"]} bp')
        if summary.get('selected_mask'):lines.append('Selected raw physical mask: '+summary['selected_mask']['path'])
        if summary.get('error'):lines.append('Error: '+summary['error'])
        (out/'summary.txt').write_text('\n'.join(lines)+'\n')
        print('\n'.join(lines),flush=True)
        print('Mask-policy comparison report:',out/'summary.json',flush=True)
    return code

if __name__=='__main__':
    raise SystemExit(main())
