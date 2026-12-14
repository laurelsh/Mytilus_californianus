#!/usr/bin/env python3
"""Reproduce corrected Figure 4 and Figure S3 from completed, reviewed DSS exports.

This program does not run DSS or refit any model. It draws documented display
samples, writes their exact identifiers, and renders paired standardized/raw views.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter, MultipleLocator
import numpy as np
import pandas as pd


SAMPLES = ['MC09', 'MC24', 'MC14', 'MC15', 'MC18', 'MC19']
CLASSES = ['Young', 'Intermediate', 'Old']
TRENDS = ['Increasing', 'Decreasing', 'Flat/Irregular']
REGIONS = ['Gene Body', "5' Regulatory Region", 'Intergenic']
TREND_COLORS = {'Increasing':'#D55E00', 'Decreasing':'#009E73', 'Flat/Irregular':'#999999'}
AGE_COLORS = {'Young':'#9ECAE1', 'Intermediate':'#4292C6', 'Old':'#08519C'}
REGION_COLORS = {'Gene Body':'#CC79A7', "5' Regulatory Region":'#E69F00', 'Intergenic':'#56B4E9'}
SOURCE_COLORS = {'All retained CpGs':'#B3B3B3', 'Highly methylated CpGs':'#E69F00', 'DMLs':'#0072B2'}
MISSING_COLOR = '#F6EAC1'
SEED = 1


def sha256(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def table(p):
    return pd.read_csv(p, sep='\t', float_precision='round_trip')


def write_table(d, p):
    d.to_csv(p, sep='\t', index=False, float_format='%.17g', na_rep='NA',
             compression={'method':'gzip','mtime':0} if str(p).endswith('.gz') else None)


def load_data(folder):
    # Final export is provided separately after the native-roundoff review.
    p = folder / 'DML_union_fdr05_final_plot_data.tsv.gz'
    d = table(p)
    assert len(d) == 20236 and d.locus.is_unique and d.row_index.is_unique
    assert set(d.trend) == set(TRENDS)
    assert set(d.region) == set(REGIONS)
    assert d['native_trend'].isin(TRENDS).all()
    assert d.trend.value_counts().to_dict() == {'Increasing':1506,'Decreasing':1910,'Flat/Irregular':16820}
    changed = d.native_trend.ne(d.trend)
    assert int(changed.sum()) == 3
    assert d.loc[changed,'native_trend'].eq('Decreasing').all()
    assert d.loc[changed,'trend'].eq('Flat/Irregular').all()
    d = d.sort_values('row_index', kind='stable').reset_index(drop=True)
    for cols in ([f'{x}_raw_beta' for x in SAMPLES], [f'{x}_mean' for x in CLASSES]):
        a = d[cols].to_numpy(dtype=float)
        finite = a[np.isfinite(a)]
        assert len(finite) and finite.min() >= 0 and finite.max() <= 1
    assert not d.missing_any_class_mean.any()
    assert np.isfinite(d[[f'{x}_class_z' for x in CLASSES]].to_numpy()).all()
    comp = table(folder / 'region_composition_all_and_eligibility_backgrounds.tsv')
    enrich = table(folder / 'region_enrichment_selected_vs_remainder.tsv')
    return d, comp, enrich, p


def draw_selections(d, destination):
    # One explicitly specified generator. Selection of heatmap rows precedes the
    # fixed trend-order loop. NumPy MT19937(1) is not claimed to mimic R sample().
    rng = np.random.Generator(np.random.MT19937(SEED))
    choices = rng.choice(len(d), size=min(6000, len(d)), replace=False)
    heat = d.iloc[choices].copy()
    heat['selection_order'] = np.arange(1, len(heat) + 1)
    heat['trend_sort'] = heat.trend.map({t:i for i,t in enumerate(TRENDS)})
    heat = heat.sort_values(['trend_sort','row_index'], kind='stable').drop(columns='trend_sort')
    heat['display_row'] = np.arange(1, len(heat) + 1)
    ids = ['locus','row_index','chr','pos','native_trend','trend','selection_order','display_row']
    write_table(heat[ids], destination / 'heatmap_display_loci.tsv')
    selections, ledgers = {}, []
    for trend in TRENDS:
        group = d.loc[d.trend.eq(trend)]
        choice = rng.choice(len(group), size=min(400, len(group)), replace=False)
        chosen = group.iloc[choice].copy()
        chosen['selection_order'] = np.arange(1, len(chosen) + 1)
        chosen['display_row'] = np.arange(1, len(chosen) + 1)
        selections[trend] = chosen
        ledgers.append(chosen[ids])
    trajectory_ids = pd.concat(ledgers, ignore_index=True)
    write_table(trajectory_ids, destination / 'trajectory_display_loci.tsv')
    assert heat.locus.is_unique and trajectory_ids.locus.is_unique
    values = heat[['locus','row_index','trend'] + [f'{s}_{suffix}' for suffix in ('raw_beta','sample_z') for s in SAMPLES]]
    write_table(values, destination / 'paired_heatmap_values.tsv.gz')
    trajectories = pd.concat(selections.values(), ignore_index=True)
    values = trajectories[['locus','row_index','trend'] + [f'{c}_{suffix}' for suffix in ('mean','class_z') for c in CLASSES]]
    write_table(values, destination / 'paired_trajectory_values.tsv.gz')
    return heat, selections


def summaries(d, destination):
    means, composition = [], []
    for trend in TRENDS:
        g = d.loc[d.trend.eq(trend)]
        for age in CLASSES:
            raw, z = g[age + '_mean'], g[age + '_class_z']
            means.append({'trend':trend,'age_class':age,'loci_in_class':len(g),
                          'finite_raw':int(np.isfinite(raw).sum()),'mean_raw':float(raw[np.isfinite(raw)].mean()),
                          'finite_z':int(np.isfinite(z).sum()),'mean_z':float(z[np.isfinite(z)].mean())})
        for region in REGIONS:
            n = int(g.region.eq(region).sum())
            composition.append({'trend':trend,'region':region,'N':n,'trend_total':len(g),
                                'proportion_within_trend':n/len(g)})
    means, composition = pd.DataFrame(means), pd.DataFrame(composition)
    write_table(means, destination / 'DML_publication_age_trajectory_means.tsv')
    write_table(composition, destination / 'DML_publication_region_composition_within_trend.tsv')
    return means, composition


def panel_letter(fig, x, y, label):
    fig.text(x, y, label, fontsize=17, fontweight='bold', ha='left', va='top')


def clean_axes(ax):
    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    for s in ax.spines.values():
        s.set_linewidth(.7)
    ax.tick_params(width=.6, length=3)


def composition_panel(ax, comp, enrich):
    b = comp[(comp.background == 'all_retained') & (comp.source == 'DML_union')].set_index('region').loc[REGIONS]
    m = comp[(comp.background == 'all_retained') & (comp.source == 'Methylated_CpGs_mean_beta_ge_0.5')].set_index('region').loc[REGIONS]
    assert set(b.universe_total) == {23536296} and set(b.selected_total) == {20236}
    assert set(m.selected_total) == {2363573}
    xx, width = np.arange(3), .23
    groups = [
        ('All retained CpGs', b.universe_proportion.to_numpy(), None),
        ('Highly methylated CpGs', m.selected_proportion.to_numpy(), 'Methylated_CpGs_mean_beta_ge_0.5'),
        ('DMLs', b.selected_proportion.to_numpy(), 'DML_union'),
    ]
    annotations = []
    for j, (label, vals, source) in enumerate(groups):
        pos = xx + (j - 1) * width
        ax.bar(pos, vals, width, color=SOURCE_COLORS[label], edgecolor='#333333', linewidth=.45, label=label)
        for i, val in enumerate(vals):
            ax.text(pos[i], val+.013, f'{100*val:.1f}%', ha='center', va='bottom', fontsize=7.4)
            if source is not None:
                row = enrich[(enrich.source == source) & (enrich.background == 'all_retained') & (enrich.region == REGIONS[i])].iloc[0]
                assert row.status == 'OK'
                assert int(row.selected_in + row.selected_out + row.remainder_in + row.remainder_out) == 23536296
                q, odds = float(row.q_BH_three_regions), float(row.OR_conditional)
                stars = '***' if q < .001 else '**' if q < .01 else '*' if q < .05 else 'ns'
                direction = '↑' if odds > 1 else '↓' if odds < 1 else '='
                ax.text(pos[i], val+.067, direction+stars, ha='center', va='bottom', fontsize=9)
                annotations.append({'source':source,'region':REGIONS[i],'direction':direction,'stars':stars,
                                    'OR_conditional':odds,'native_q_BH_three_regions':q})
    ax.set_xticks(xx, ['Gene body', "5′ regulatory\nregion", 'Intergenic'])
    ax.set_ylim(0,1.04)
    ax.set_ylabel('Proportion of CpGs')
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.yaxis.set_major_locator(MultipleLocator(.25))
    ax.legend(loc='upper right', frameon=False, fontsize=8, handlelength=1.25, handletextpad=.5, borderaxespad=.1)
    clean_axes(ax)
    return annotations


def heatmap(fig, heat, rect, raw=False, legend_x=None):
    x,y,w,h = rect
    ax = fig.add_axes(rect)
    cols = [s+('_raw_beta' if raw else '_sample_z') for s in SAMPLES]
    values = heat[cols].to_numpy(dtype=float)
    cmap = matplotlib.colormaps['Greys' if raw else 'RdBu_r'].copy()
    cmap.set_bad(MISSING_COLOR)
    lo, hi = (0,1) if raw else (-2.1,2.1)
    finite = values[np.isfinite(values)]
    assert finite.min() >= lo and finite.max() <= hi
    image = ax.imshow(np.ma.masked_invalid(values), aspect='auto', cmap=cmap, vmin=lo, vmax=hi,
                      interpolation='none', origin='upper')
    ax.set_xticks(np.arange(6), SAMPLES, rotation=90, fontsize=8.5)
    ax.set_yticks([])
    ax.tick_params(axis='x', length=0, pad=4)
    for spine in ax.spines.values(): spine.set_visible(False)
    # Explicit separators distinguish age groups without interpolation.
    for col in (1.5,3.5): ax.axvline(col, color='white', lw=.45)
    ages = fig.add_axes([x,y+h+.007,w,.014])
    ages.imshow(np.array([[0,0,1,1,2,2]]), aspect='auto', interpolation='none', cmap=ListedColormap([AGE_COLORS[c] for c in CLASSES]), vmin=0,vmax=2)
    ages.set_axis_off()
    trend = fig.add_axes([x-.014,y,.009,h])
    trend_values = heat.trend.map({t:i for i,t in enumerate(TRENDS)}).to_numpy()[:,None]
    trend.imshow(trend_values, aspect='auto', interpolation='none', cmap=ListedColormap([TREND_COLORS[t] for t in TRENDS]), vmin=0,vmax=2)
    trend.set_axis_off()
    counts = heat.trend.value_counts().reindex(TRENDS, fill_value=0)
    cumulative = np.cumsum(counts.to_numpy())[:-1]
    for at in cumulative:
        ax.axhline(at-.5, color='white', lw=.8)
    cax = fig.add_axes([x+w+.014,y,.011,h])
    cb = fig.colorbar(image, cax=cax, ticks=[0,.25,.5,.75,1] if raw else [-2,-1,0,1,2])
    cb.ax.tick_params(labelsize=8, length=2, width=.5)
    cb.outline.set_linewidth(.5)
    if raw:
        cax.set_title('mCG/CG', fontsize=8, pad=7)
    else:
        cb.set_label('Methylation z score', fontsize=8, labelpad=5)
    if legend_x is not None:
        lx = legend_x
        age_handles = [Patch(facecolor=AGE_COLORS[c], edgecolor='none', label=c) for c in CLASSES]
        trend_handles = [Patch(facecolor=TREND_COLORS[t], edgecolor='none', label=t) for t in TRENDS]
        fig.legend(handles=age_handles, title='Age class', bbox_to_anchor=(lx,y+h+.035), loc='upper left', frameon=False,
                   fontsize=8, title_fontsize=8.5, borderaxespad=0, handlelength=1, handletextpad=.4, labelspacing=.45)
        fig.legend(handles=trend_handles, title='Trend', bbox_to_anchor=(lx,y+h-.105), loc='upper left', frameon=False,
                   fontsize=8, title_fontsize=8.5, borderaxespad=0, handlelength=1, handletextpad=.4, labelspacing=.45)
        fig.legend(handles=[Patch(facecolor=MISSING_COLOR, edgecolor='#999999', linewidth=.4, label='Missing')],
                   bbox_to_anchor=(lx,y+.01), loc='lower left', frameon=False, fontsize=8, borderaxespad=0,
                   handlelength=1, handletextpad=.4)
    return {'loci':len(heat),'displayed_trend_counts':{str(k):int(v) for k,v in counts.items()},
            'matrix_shape':list(values.shape),'finite_cells':int(np.isfinite(values).sum()),'missing_cells':int(np.isnan(values).sum()),
            'scale':[lo,hi],'sample_order':SAMPLES,'interpolation':'none','heatmap_locus_SHA256':hashlib.sha256('\n'.join(heat.locus).encode()).hexdigest()}


def trajectory_facets(fig, selections, means, counts, rect, raw=False):
    x,y,w,h = rect
    gap = .018
    pw = (w-2*gap)/3
    axes = []
    for i, trend in enumerate(TRENDS):
        ax = fig.add_axes([x+i*(pw+gap),y,pw,h])
        cols = [c+('_mean' if raw else '_class_z') for c in CLASSES]
        gray = selections[trend][cols].to_numpy(dtype=float)
        # np.nan keeps missing intermediate age classes as broken segments;
        # no filtering or index compression may bridge across missing means.
        ax.plot([0,1,2],gray.T,color='#A8A8A8',alpha=.16,lw=.45,zorder=1)
        mu = means[means.trend.eq(trend)].set_index('age_class').loc[CLASSES,'mean_raw' if raw else 'mean_z'].to_numpy()
        ax.plot([0,1,2],mu,color=TREND_COLORS[trend],lw=2.3,marker='o',ms=3,zorder=5)
        ax.set_xticks([0,1,2],['Y','I','O'])
        ax.set_xlim(-.15,2.15)
        ax.set_ylim((-.035,1.035) if raw else (-1.25,1.25))
        ax.yaxis.set_major_locator(MultipleLocator(.25 if raw else .5))
        if i:
            ax.tick_params(axis='y',labelleft=False)
        else:
            ax.set_ylabel('Raw methylation (mCG/CG)' if raw else 'Methylation (z score)')
        ax.set_title(f'{trend}\n(n = {counts[trend]:,})',fontsize=9,pad=9)
        ax.grid(axis='y',color='#ececec',lw=.5)
        clean_axes(ax)
        axes.append(ax)
    fig.text(x+w/2,y-.055,'Provisional age class (Y = Young, I = Intermediate, O = Old)',ha='center',va='top',fontsize=9)
    return axes


def within_trend_panel(ax, comp):
    trends = ['Increasing','Decreasing']
    x = np.arange(2)
    bottom = np.zeros(2)
    for region in ['Intergenic', "5' Regulatory Region", 'Gene Body']:
        rows = comp[comp.region.eq(region)].set_index('trend').loc[trends]
        val = rows.proportion_within_trend.to_numpy()
        ax.bar(x,val,.57,bottom=bottom,color=REGION_COLORS[region],edgecolor='#333333',lw=.45)
        for i,v in enumerate(val):
            ax.text(x[i],bottom[i]+v/2,f'{100*v:.1f}%',ha='center',va='center',fontsize=7.2 if v < .08 else 8)
        bottom += val
    assert np.allclose(bottom,1,atol=1e-14)
    ax.set_ylim(0,1.06)
    ax.set_xticks(x,trends)
    ax.set_ylabel('Proportion within trend class')
    ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ax.yaxis.set_major_locator(MultipleLocator(.25))
    n = comp[comp.region.eq('Gene Body')].set_index('trend').loc[trends,'trend_total']
    for i,count in enumerate(n):
        ax.text(i,1.022,f'n = {int(count):,}',ha='center',va='bottom',fontsize=8)
    handles = [Patch(facecolor=REGION_COLORS[r],edgecolor='#333333',lw=.4,label=r.replace("5'",'5′').replace('Gene Body','Gene body')) for r in REGIONS]
    ax.legend(handles=handles,title='Genomic region',loc='upper center',bbox_to_anchor=(.5,-.15),ncol=2,frameon=False,
              fontsize=7.5,title_fontsize=8,handlelength=1,handletextpad=.45,labelspacing=.35,columnspacing=.8)
    clean_axes(ax)


def save_formats(fig, output, stem):
    for ext in ('pdf','svg','png'):
        fig.savefig(output/(stem+'.'+ext),dpi=600,facecolor='white',
                    metadata={'Creator':'make_dss_figures.py'} if ext=='pdf' else None)
    fig.savefig(output/(stem+'_preview.png'),dpi=150,facecolor='white')
    plt.close(fig)


def main_figure(d, comp, enrich, heat, selections, means, regions, output):
    fig = plt.figure(figsize=(12.8,8.5),facecolor='white')
    panel_letter(fig,.018,.965,'A')
    a = fig.add_axes([.075,.58,.42,.35])
    annotations = composition_panel(a,comp,enrich)
    panel_letter(fig,.525,.965,'B')
    b = heatmap(fig,heat,[.55,.58,.265,.32],raw=False,legend_x=.91)
    fig.text(.6825,.945,'6,000 displayed DMLs',ha='center',va='center',fontsize=9)
    panel_letter(fig,.018,.49,'C')
    counts = d.trend.value_counts().to_dict()
    trajectory_facets(fig,selections,means,counts,[.075,.115,.55,.315],raw=False)
    panel_letter(fig,.665,.49,'D')
    dax = fig.add_axes([.725,.115,.245,.315])
    within_trend_panel(dax,regions)
    save_formats(fig,output,'Figure_4_corrected')
    return {'panel_A_enrichment_annotations':annotations,'panel_B_heatmap':b}


def supplementary_figure(d, heat, selections, means, output):
    fig = plt.figure(figsize=(12.8,7.1),facecolor='white')
    panel_letter(fig,.018,.965,'A')
    hm = heatmap(fig,heat,[.065,.20,.255,.65],raw=True,legend_x=None)
    fig.text(.1925,.91,'Raw methylation at 6,000 DMLs',ha='center',va='center',fontsize=11)
    # Compact shared legends beneath the raw heatmap.
    age_handles = [Patch(facecolor=AGE_COLORS[c],edgecolor='none',label=c) for c in CLASSES]
    fig.legend(handles=age_handles,title='Provisional age class',loc='upper left',bbox_to_anchor=(.05,.12),ncol=3,
               frameon=False,fontsize=7.5,title_fontsize=8,handlelength=1,labelspacing=.35,columnspacing=.8)
    trend_handles = [Patch(facecolor=TREND_COLORS[t],edgecolor='none',label=t) for t in TRENDS]
    fig.legend(handles=trend_handles,title='Trend',loc='upper left',bbox_to_anchor=(.05,.055),ncol=3,
               frameon=False,fontsize=7.5,title_fontsize=8,handlelength=1,labelspacing=.35,columnspacing=.8)
    fig.legend(handles=[Patch(facecolor=MISSING_COLOR,edgecolor='#999999',lw=.4,label='Missing')],
               loc='lower left',bbox_to_anchor=(.33,.15),frameon=False,fontsize=7.5,handlelength=1)
    panel_letter(fig,.405,.965,'B')
    fig.text(.6925,.91,'Raw age-class methylation trajectories',ha='center',va='center',fontsize=11)
    counts = d.trend.value_counts().to_dict()
    trajectory_facets(fig,selections,means,counts,[.43,.28,.54,.50],raw=True)
    fig.text(.70,.105,'Gray lines: 400 randomly sampled loci per trend\nColored lines: means across all loci in each trend',
             ha='center',va='center',fontsize=9,linespacing=1.5)
    save_formats(fig,output,'Figure_S3_corrected')
    return {'panel_A_heatmap':hm}


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir',type=Path,default=here/'data')
    parser.add_argument('--output-dir',type=Path,default=here)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True,exist_ok=True)
    derived = args.output_dir/'display_data'
    derived.mkdir(exist_ok=True)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':10,'xtick.labelsize':9,
                         'ytick.labelsize':9,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none'})
    d,comp,enrich,source = load_data(args.data_dir)
    heat,selections = draw_selections(d,derived)
    means,regions = summaries(d,derived)
    # Check derived publication summaries against the independent audit outputs.
    ref = table(args.data_dir/'DML_age_trajectory_means_final_raw_and_z.tsv').rename(columns={'mean_raw_beta':'mean_raw'}).set_index(['trend','age_class']).sort_index()
    got = means.set_index(['trend','age_class']).sort_index()
    assert got.index.equals(ref.index)
    for col in ['loci_in_class','finite_raw','finite_z']:
        assert np.array_equal(got[col],ref[col])
    for col in ['mean_raw','mean_z']:
        assert np.allclose(got[col],ref[col],rtol=0,atol=1e-14)
    ref = table(args.data_dir/'DML_region_composition_within_trend_final.tsv').set_index(['trend','region']).sort_index()
    got = regions.set_index(['trend','region']).sort_index()
    assert got.index.equals(ref.index)
    for col in ['N','trend_total']:
        assert np.array_equal(got[col],ref[col])
    assert np.allclose(got.proportion_within_trend,ref.proportion_within_trend,rtol=0,atol=1e-15)
    manifest = {
        'source_sha256':{p.name:sha256(p) for p in args.data_dir.iterdir() if p.is_file()},
        'runtime':{'numpy':np.__version__,'pandas':pd.__version__,'matplotlib':matplotlib.__version__},
        'publication_trend_counts':{k:int(v) for k,v in d.trend.value_counts().items()},
        'native_trend_counts':{k:int(v) for k,v in d.native_trend.value_counts().items()},
        'trend_assignment_changes':int(d.native_trend.ne(d.trend).sum()),
        'trend_precision_rule':'Adjacent class-mean differences with absolute value <=1e-12 are numerical ties; Increasing requires both differences >1e-12, Decreasing both <-1e-12. Endpoint absolute change >=0.10 is unchanged. Exactly three native roundoff-only Decreasing assignments become Flat/Irregular; model tests and all numerical measurements are unchanged.',
        'sampler':{'generator':'numpy.random.Generator(numpy.random.MT19937(1))','seed':1,
                   'algorithm':'Sort full reviewed union by native row_index; sample 6000 without replacement with no stratification; sort display rows by Increasing, Decreasing, Flat/Irregular then row_index. Continue the same generator through those three trends, sampling 400 without replacement within each. The paired raw and standardized views use these same recorded IDs and orders.',
                   'R_compatibility':'Not claimed to reproduce R sample(); corrected union and trend assignments differ from the historical figure population.'},
        'gray_trajectory_counts':{t:len(selections[t]) for t in TRENDS},
        'colored_means':'Computed at each age class using all finite per-locus values in each full trend class, not only displayed gray lines.',
        'missing_values':'Individual missing betas are a separate pale-gold heatmap color. Missing class means remain missing and cannot be connected across by the trajectory plot.',
        'uncertainty':'No SEM or uncertainty interval across CpG loci is shown; loci are not biological replicates.',
        'FDR':'BH <=0.05 separately in two DSS contrasts, then union. No new joint union FDR claim.',
        'primary_background':'All 23,536,296 retained CpGs, including loci without observed methylation or finite tests. Eligibility sensitivities remain separate.'}
    manifest['Figure_4'] = main_figure(d,comp,enrich,heat,selections,means,regions,args.output_dir)
    manifest['Figure_S3'] = supplementary_figure(d,heat,selections,means,args.output_dir)
    assert manifest['Figure_4']['panel_B_heatmap']['heatmap_locus_SHA256'] == manifest['Figure_S3']['panel_A_heatmap']['heatmap_locus_SHA256']
    manifest['paired_display_checks'] = {'heatmap_identifiers_identical':True,'trajectory_identifiers_identical':True,
                                       'raw_and_z_draw_from_same_union':True}
    manifest['display_file_sha256'] = {p.name:sha256(p) for p in derived.iterdir() if p.is_file()}
    (args.output_dir/'dss_figure_render_and_selection_manifest.json').write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n')
    print('Completed Figure 4 and S3 exports with paired selections and source tables.')


if __name__ == '__main__':
    main()
