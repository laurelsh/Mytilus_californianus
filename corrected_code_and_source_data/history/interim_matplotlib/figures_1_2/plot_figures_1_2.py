#!/usr/bin/env python3
"""Rebuild publication Figures 1 and 2 from the accompanying checked TSV files.

Usage: python3 plot_figures_1_2.py
Requires Python 3, numpy, pandas, matplotlib and scipy. No R or cluster files needed.
The original analysis inputs are never overwritten. Author choices: summed gene
TPM for Figure 1; MC24 methylation and native MC24 states throughout Figure 2.
"""
from pathlib import Path
import hashlib
import json
import platform

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import scipy
from scipy.stats import gaussian_kde

HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'source_data'
DATA = HERE / 'figure_data'
DATA.mkdir(exist_ok=True)
SEED = 20261211
DPI = 600
EXPRESSION_ORDER = ['Low', 'Intermediate', 'High']
EXPRESSION_COUNTS = {'Low': 15047, 'Intermediate': 7221, 'High': 3884}
EXPRESSION_COLORS = {'Low': '#B22222', 'Intermediate': '#228B22', 'High': '#4682B4'}
STATE_ORDER = ['High Prom, High Body', 'High Prom, Low Body',
               'Low Prom, High Body', 'Low Prom, Low Body']
STATE_COUNTS = dict(zip(STATE_ORDER, [586, 82, 8038, 11743]))
STATE_COLORS = dict(zip(STATE_ORDER, ['#e78ac3', '#8da0cb', '#fc8d62', '#66c2a5']))
STATE_LABELS = ['High promoter\nHigh gene body', 'High promoter\nLow gene body',
                'Low promoter\nHigh gene body', 'Low promoter\nLow gene body']
STATE_LEGEND = ['High prom., high body', 'High prom., low body',
                'Low prom., high body', 'Low prom., low body']

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10.0,
    'axes.labelsize': 10.5, 'xtick.labelsize': 9.0, 'ytick.labelsize': 9.0,
    'axes.linewidth': 0.75, 'xtick.major.width': 0.65, 'ytick.major.width': 0.65,
    'xtick.major.size': 3.0, 'ytick.major.size': 3.0,
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
    'svg.hashsalt': 'peerj-figures-1-2-20261211',
    'savefig.facecolor': 'white', 'figure.facecolor': 'white',
    'axes.facecolor': 'white', 'axes.unicode_minus': True,
})

checks = []
def check(name, condition):
    condition = bool(condition)
    checks.append({'check': name, 'passed': condition})
    if not condition:
        raise AssertionError(name)

def read(name):
    return pd.read_csv(SOURCE/name, sep='\t', float_precision='round_trip')

def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def validate_summary(frame, counts, label):
    check(label+' row count', len(frame) == len(counts)*140)
    check(label+' unique group/bin keys', not frame.duplicated(['group','bin_global']).any())
    check(label+' groups', set(frame.group) == set(counts))
    for group, n in counts.items():
        d=frame[frame.group==group].sort_values('bin_global')
        check(label+' bins '+group, np.array_equal(d.bin_global, np.arange(1,141)))
        check(label+' count '+group, (d.n_total==n).all() and (d.n_unique_genes==n).all())
    check(label+' finite partition', (frame.n_total == frame.n_finite+frame.n_ordinary_NA+frame.n_NaN).all())
    check(label+' SEM', np.allclose(frame['sem'], frame.sd_meth/np.sqrt(frame.n_finite), rtol=0, atol=1e-15))
    check(label+' finite means and intervals', np.isfinite(frame[['mean_meth','sd_meth','sem']]).all().all())

def style(ax, grid_axis='both'):
    ax.set_axisbelow(True)
    ax.grid(True, axis=grid_axis, color='#e7e7e7', linewidth=0.55)
    for side in ['top','right']:
        ax.spines[side].set_visible(False)
    ax.tick_params(colors='#252525')

def panel(ax, letter, x=-0.14):
    ax.text(x, 1.065, letter, transform=ax.transAxes, ha='left', va='bottom',
            fontsize=13.0, fontweight='bold', color='black')

def plot_curve(ax, d, x, color, lw=1.45):
    mean=d.mean_meth.to_numpy()
    sem=d['sem'].to_numpy()
    ax.fill_between(x, mean-sem, mean+sem, color=color, alpha=.20, linewidth=0, zorder=2)
    ax.plot(x, mean, color=color, linewidth=lw, zorder=3)

def save(fig, stem, title):
    # Physical figure width is approximately 180 mm. Maintain readable final
    # typography rather than relying on a large canvas shrunk by production.
    from matplotlib.text import Text
    for text in fig.findobj(match=Text):
        text.set_fontsize(max(7.2, text.get_fontsize()*.78))
    # Keep the PDF/SVG physical canvas consistent with the 600-dpi PNG.
    fig.savefig(HERE/(stem+'.pdf'), dpi=DPI,
                metadata={'Title': title, 'Creator': 'Matplotlib; plot_figures_1_2.py',
                          'CreationDate': None, 'ModDate': None})
    fig.savefig(HERE/(stem+'.svg'), dpi=DPI,
                metadata={'Title': title, 'Date': None, 'Creator': 'plot_figures_1_2.py'})
    fig.savefig(HERE/(stem+'.png'), dpi=DPI,
                metadata={'Title': title, 'Software': 'plot_figures_1_2.py'})
    plt.close(fig)

manifest = json.loads((SOURCE/'source_manifest.json').read_text())
for record in manifest:
    path=SOURCE/record['file']
    check('source checksum '+record['file'], path.stat().st_size==record['bytes'] and hash_file(path)==record['SHA256'])

f1=read('Figure1_MC09_summed_TPM_final.tsv').sort_values(['group','bin_global'])
f2=read('Figure2C_MC24_MC24_states_final.tsv').sort_values(['group','bin_global'])
mapping=read('final_figure_gene_group_map.tsv.gz')
regional=read('regional_methylation_expression_states.tsv.gz')
validate_summary(f1,EXPRESSION_COUNTS,'Figure 1')
validate_summary(f2,STATE_COUNTS,'Figure 2C')
check('mapping unique genes', len(mapping)==26243 and mapping.gene_id.is_unique)
check('native regional unique genes', len(regional)==26152 and regional.gene.is_unique)
check('expression membership', mapping.category_sum_final.value_counts().to_dict()==EXPRESSION_COUNTS)
check('native state membership', regional.state_AB_MC24_strict.value_counts().to_dict()==STATE_COUNTS)
join=mapping[['gene_id','state_AB_MC24_strict']].merge(
    regional[['gene','state_AB_MC24_strict']],left_on='gene_id',right_on='gene',
    how='left',suffixes=('_profile','_regional'),validate='one_to_one')
check('same native states for Figures 2 A/B/C',
      join.state_AB_MC24_strict_profile.fillna('<NA>').equals(join.state_AB_MC24_strict_regional.fillna('<NA>')))
check('five exact native boundary exclusions',
      regional.MC24_complete.sum()==20454 and regional.MC24_threshold_boundary.sum()==5)

f1['plot_x']=f1.bin_global-.5
f2['plot_x']=np.select([f2.region=='upstream',f2.region=='body',f2.region=='downstream'],
                    [(f2.bin_index-.5)/20,1+(f2.bin_index-.5)/100,2+(f2.bin_index-.5)/20])
check('Figure 2C distinct bin centers', all(d.plot_x.is_unique for _,d in f2.groupby('group')))
zoom=f1[f1.bin_global.between(17,21)].copy()
zoom['plot_x']=zoom.bin_global-16.5
exported=read('Figure1_TSS_zoom_final.tsv')
compare_columns=[c for c in exported.columns]
check('zoom is exact subset of returned report', zoom.sort_values(['group','bin_global'])[compare_columns].reset_index(drop=True).equals(
    exported[exported.bin_global<=21].sort_values(['group','bin_global']).reset_index(drop=True)))
check('proof scope: four upstream bins and one body bin',len(zoom)==15 and set(zoom.bin_global)=={17,18,19,20,21})

# FIGURE 1. Preserve the proof's two-panel composition and expression colors.
fig=plt.figure(figsize=(7.2,3.05))
ax=fig.add_axes([.075,.235,.365,.65])
az=fig.add_axes([.535,.235,.295,.65])
for group in EXPRESSION_ORDER:
    d=f1[f1.group==group].sort_values('bin_global')
    plot_curve(ax,d,d.plot_x.to_numpy(),EXPRESSION_COLORS[group])
style(ax,'y')
for boundary in [20,120]: ax.axvline(boundary,color='#444444',linewidth=.8,zorder=1)
ax.set(xlim=(0,140),ylim=(0,.60),yticks=[0,.2,.4,.6],ylabel='Mean mCG/CG',
       xlabel='Position relative to gene\n(flanks in bp; gene body scaled)')
ax.set_xticks([0,20,120,140],['−2 kb','TSS','TTS','+2 kb'])
ax.xaxis.labelpad=8
panel(ax,'A',-.14)

az.axvspan(4,5,color='#f1f1f1',zorder=0)
style(az,'y')
az.axvline(2.5,color='#888888',linewidth=.75,linestyle=(0,(3,3)),zorder=1)
az.axvline(4,color='#444444',linewidth=.8,zorder=1)
for group in EXPRESSION_ORDER:
    d=zoom[zoom.group==group].sort_values('bin_global')
    plot_curve(az,d,d.plot_x.to_numpy(),EXPRESSION_COLORS[group])
az.set(xlim=(0,5),ylim=(.010,.077),yticks=[.02,.04,.06],
       xlabel='Position relative to TSS\n(upstream in bp; gene body in %)')
az.set_xticks([0,1,2,3,4,5],['−400','−300','−200','−100','TSS','1%'])
az.xaxis.labelpad=8
az.text(.40,1.025,'Upstream (bp)',transform=az.transAxes,ha='center',va='bottom',fontsize=8.8,color='#555555')
az.text(.90,1.025,'Scaled body',transform=az.transAxes,ha='center',va='bottom',fontsize=8.3,color='#555555')
panel(az,'B',-.17)
fig.legend([Line2D([0],[0],color=EXPRESSION_COLORS[g],linewidth=1.6) for g in EXPRESSION_ORDER],
           EXPRESSION_ORDER,title='Expression',loc='center left',bbox_to_anchor=(.845,.565),
           frameon=False,fontsize=9.1,title_fontsize=10.0,handlelength=1.8,labelspacing=.75)
save(fig,'Figure1_corrected','Figure 1: methylation profiles by summed gene expression')

# FIGURE 2B. Use every classified gene for the KDE, mean and points. No prefilter
# or axis-based deletion. Recompute log10(TPM+1) from the complete mapped TPMs.
genes=regional[regional.state_AB_MC24_strict.notna()].copy()
genes['state_order']=pd.Categorical(genes.state_AB_MC24_strict,STATE_ORDER,ordered=True)
genes=genes.sort_values(['state_order','gene']).reset_index(drop=True)
genes['expression_log10_TPM_plus_1']=np.log10(genes.tpm_sum_06+1)
check('all classified genes available to Figure 2B', len(genes)==20449 and np.isfinite(genes.expression_log10_TPM_plus_1).all())
check('recomputed log matches returned native expression',
      np.allclose(genes.expression_log10_TPM_plus_1,genes.expr_log,rtol=0,atol=1e-12))
check('all TPM nonnegative',(genes.tpm_sum_06>=0).all())
rng=np.random.default_rng(SEED)
genes['jitter_y']=genes.state_order.cat.codes+rng.uniform(-.19,.19,len(genes))
genes['above_previous_3p5_limit']=genes.expression_log10_TPM_plus_1>3.5
check('42 genes above previous plotting cutoff',genes.above_previous_3p5_limit.sum()==42)

def r_nrd0_bandwidth(values):
    # R's bw.nrd0 rule, the default bandwidth rule behind the original ggplot2
    # Gaussian violins. Calculated from all genes before any plot limits.
    n=len(values);sd=np.std(values,ddof=1)
    iqr=np.subtract(*np.percentile(values,[75,25]))
    low=min(sd,iqr/1.34)
    if low==0:low=sd
    if low==0:low=abs(values[0])
    if low==0:low=1.
    return .9*low*n**(-.2)

violins=[]
stat_rows=[]
for i,state in enumerate(STATE_ORDER):
    d=genes[genes.state_AB_MC24_strict==state]
    v=d.expression_log10_TPM_plus_1.to_numpy()
    bw=r_nrd0_bandwidth(v)
    grid=np.linspace(v.min()-3*bw,v.max()+3*bw,512)
    kde=gaussian_kde(v,bw_method=bw/np.std(v,ddof=1))
    density=kde(grid)
    widths=.43*density/density.max()
    violins.append((i,state,grid,widths))
    stat_rows.append({'state':state,'genes':len(v),'zero_TPM_genes':int((d.tpm_sum_06==0).sum()),
        'mean_log10_TPM_plus_1':v.mean(),'median_log10_TPM_plus_1':np.median(v),
        'SD_log10_TPM_plus_1':np.std(v,ddof=1),'min_log10_TPM_plus_1':v.min(),
        'max_log10_TPM_plus_1':v.max(),'genes_above_previous_3p5_limit':int((v>3.5).sum()),
        'gaussian_KDE_bandwidth_R_nrd0':bw,'KDE_grid_min':grid.min(),'KDE_grid_max':grid.max()})
stats=pd.DataFrame(stat_rows)

# Preserve three horizontal panels; state labels are shared at the left and
# the methylation-state legend sits below C so it does not squeeze the curves.
fig=plt.figure(figsize=(7.2,3.50))
aa=fig.add_axes([.158,.315,.170,.585])
ab=fig.add_axes([.370,.315,.215,.585])
ac=fig.add_axes([.665,.315,.310,.585])
y=np.arange(4)
aa.barh(y,[STATE_COUNTS[s] for s in STATE_ORDER],height=.72,
        color=[STATE_COLORS[s] for s in STATE_ORDER],edgecolor='black',linewidth=.7,alpha=.8,zorder=2)
for i,s in enumerate(STATE_ORDER):
    aa.text(STATE_COUNTS[s]+260,i,f'{STATE_COUNTS[s]:,}',va='center',ha='left',fontsize=8.9,zorder=3)
aa.set(xlim=(0,14500),ylim=(3.55,-.55),xlabel='Gene count')
aa.set_yticks(y,STATE_LABELS)
aa.tick_params(axis='y',length=0,pad=8,labelsize=9.0)
aa.set_xticks([0,5000,10000],['0','5,000','10,000'])
style(aa,'x')
aa.spines['left'].set_visible(False)
aa.xaxis.labelpad=7
panel(aa,'A',-.10)

for i,s,grid,width in violins:
    ab.fill_between(grid,i-width,i+width,facecolor=STATE_COLORS[s],alpha=.80,
                    edgecolor='black',linewidth=.7,zorder=2)
    d=genes[genes.state_AB_MC24_strict==s]
    # Only point marks rasterize; text, axes, violin outlines and mean circles
    # remain vector in PDF/SVG. All 20,449 points are retained.
    ab.scatter(d.expression_log10_TPM_plus_1,d.jitter_y,s=.85,color='black',
               alpha=.17,linewidths=0,rasterized=True,zorder=3)
    mean=stats.loc[stats.state==s,'mean_log10_TPM_plus_1'].iloc[0]
    ab.plot(mean,i,marker='o',markersize=4.7,markerfacecolor='white',markeredgecolor='black',
            markeredgewidth=.8,linestyle='None',zorder=4)
ab.set(ylim=(3.55,-.55),xlim=(min(v[2].min() for v in violins)-.03,max(v[2].max() for v in violins)+.03),
       xlabel=r'$\log_{10}(\mathrm{TPM}+1)$')
ab.set_xticks(np.arange(0,6))
ab.set_yticks([])
style(ab,'x')
ab.spines['left'].set_visible(False)
ab.xaxis.labelpad=7
panel(ab,'B',-.10)

for s in STATE_ORDER:
    d=f2[f2.group==s].sort_values('bin_global')
    plot_curve(ac,d,d.plot_x.to_numpy(),STATE_COLORS[s],lw=1.4)
style(ac,'y')
for b in [1,2]:ac.axvline(b,color='#777777',linewidth=.8,linestyle=(0,(3,3)),zorder=1)
low=min(-.016,float((f2.mean_meth-f2['sem']).min())-.005)
ac.set(xlim=(0,3),ylim=(low,.65),yticks=[0,.2,.4,.6],ylabel='Mean mCG/CG',
       xlabel='Position relative to gene\n(gene body scaled)')
ac.set_xticks([0,1,2,3],['−2 kb','TSS','TTS','+2 kb'])
ac.xaxis.labelpad=7
panel(ac,'C',-.17)
ac.legend([Line2D([0],[0],color=STATE_COLORS[s],linewidth=1.6) for s in STATE_ORDER],
          STATE_LABELS,loc='upper center',bbox_to_anchor=(.5,-.250),ncol=2,
          frameon=False,fontsize=7.8,handlelength=1.6,columnspacing=1.1,
          handletextpad=.5,borderaxespad=0,labelspacing=.7)
save(fig,'Figure2_corrected','Figure 2: MC24 regional methylation states, expression and profiles')

# Exact plotted data and compact numerical checks, independent of image format.
f1.to_csv(DATA/'Figure1A_plotted_summary.tsv',sep='\t',index=False,float_format='%.17g')
zoom.to_csv(DATA/'Figure1B_plotted_summary_first1percent.tsv',sep='\t',index=False,float_format='%.17g')
f2.to_csv(DATA/'Figure2C_plotted_summary.tsv',sep='\t',index=False,float_format='%.17g')
stats.to_csv(DATA/'Figure2AB_gene_counts_expression_statistics.tsv',sep='\t',index=False,float_format='%.17g')
gene_columns=['gene','state_AB_MC24_strict','tpm_sum_06','expression_log10_TPM_plus_1','jitter_y','above_previous_3p5_limit']
genes[gene_columns].to_csv(DATA/'Figure2B_plotted_gene_values.tsv.gz',sep='\t',index=False,float_format='%.17g',compression={'method':'gzip','mtime':0})

captions='''Figure 1. Relationship between gene expression and DNA methylation across genes and their flanking regions in Mytilus californianus.
(A) Metagene methylation profiles for genes grouped by gene-level expression, defined as the sum of TPMs of mapped transcripts: Low, TPM < 1 (n = 15,047); Intermediate, 1 <= TPM <= 10 (n = 7,221); and High, TPM > 10 (n = 3,884). Profiles use WGBS specimen MC09 and include 26,152 protein-coding genes with expression estimates; 91 additional annotated profile genes lacked expression estimates. Each gene body was divided into 100 scaled bins, and each 2 kb upstream and downstream flank was divided into 20 bins of 100 bp. Solid vertical lines mark the transcription start site (TSS) and transcription termination site (TTS). (B) Detail of the 400 bp upstream of the TSS and the first 1% of the gene body. The upstream axis is in base pairs, whereas the gray gene-body segment is scaled to gene length and labeled as a percentage. The dashed line marks 150 bp upstream of the TSS. Lines connect mean gene-bin methylation values within each expression group; faint shaded bands show mean ± 1 SEM, calculated using the number of finite gene observations in each bin. Methylation within each gene-bin is the mean across covered CpGs. The number of contributing genes varies by bin. The profiles are descriptive; the SEM reflects variation across genes in MC09, not biological replication across specimens.

Figure 2. Combinations of promoter and gene-body methylation and their relationship with gene expression and methylation profiles in Mytilus californianus.
Genes were classified using MC24 methylation in the proximal promoter (150 bp upstream of the strand-aware transcription start site) and gene body. Low and high states were defined by mean mCG/CG < 0.1 and > 0.1, respectively. A total of 20,449 genes had expression estimates and both regional values and were assigned to one of the four states: high promoter/high body (n = 586), high promoter/low body (n = 82), low promoter/high body (n = 8,038), and low promoter/low body (n = 11,743). Five additional genes with both regional values were exactly at a threshold and were not assigned to a state. (A) Number of genes in each state. (B) Distributions of gene-level expression, shown as log10(TPM + 1), where gene TPM is the sum of mapped transcript TPMs. Violin densities, jittered points and white mean circles use all classified genes, including the complete high-expression tail; no expression cutoff was applied before calculating densities or means. Points represent genes and white circles indicate the arithmetic mean of the displayed transformed values. (C) Metagene methylation profiles from MC24 for the same state assignments. Each gene body was divided into 100 scaled bins and each 2 kb flank into 20 bins of 100 bp. The three regions have equal display widths; the gene-body axis does not represent a fixed physical length. Dashed vertical lines indicate the TSS and TTS. Lines connect mean gene-bin methylation values and faint shaded bands show mean ± 1 SEM based on finite gene observations within each bin. Methylation within each gene-bin is the mean across covered CpGs. The number of contributing genes varies by bin; SEM describes variation across genes in MC24, not across specimens.
'''
(HERE/'figure_captions.txt').write_text(captions)

report={
    'status':'passed','checks':checks,'jitter_seed':SEED,'export_PNG_dpi':DPI,
    'source_files':manifest,'Figure1_group_counts':EXPRESSION_COUNTS,'Figure2_state_counts':STATE_COUNTS,
    'Figure1B_scope':'400 bp upstream and first 1% of scaled body; global bins 17 through 21',
    'Figure1A_layout':'140 distinct bin centers, equal display width per bin',
    'Figure2C_layout':'140 distinct bin centers, equal display width for upstream, body and downstream regions',
    'Figure2B_genes_above_prior_axis_limit_3p5':int(genes.above_previous_3p5_limit.sum()),
    'Figure2B_max_log10_TPM_plus_1':float(genes.expression_log10_TPM_plus_1.max()),
    'Figure2B_KDE':'Gaussian; R bw.nrd0 bandwidth rule; full observations; grid extends 3 bandwidths beyond observed range; each violin normalized to equal maximum width',
    'SEM_definition':'sample SD/sqrt(n_finite) within each group and distinct bin',
    'versions':{'Python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,
                'matplotlib':matplotlib.__version__,'scipy':scipy.__version__},
    'output_SHA256':{p.name:hash_file(p) for p in HERE.iterdir() if p.suffix in ['.pdf','.svg','.png']},
}
(HERE/'figure_validation.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({'status':report['status'],'checks':len(checks),'points_Figure2B':len(genes),
    'points_above_old_axis_cutoff':report['Figure2B_genes_above_prior_axis_limit_3p5'],
    'Figure2B_max_log_expression':report['Figure2B_max_log10_TPM_plus_1'],
    'outputs':[p.name for p in HERE.iterdir() if p.suffix in ['.pdf','.svg','.png']]},indent=2))
