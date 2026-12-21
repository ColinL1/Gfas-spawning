#!/usr/bin/env python3
"""
02_qc_summary.py
Read, mapping and expression statistics per sample from the nf-core/rnaseq output; Supp. Figs. 13-15, 17b.
Run from the repository root: python3 scripts/02_qc_summary.py
"""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.patches import Patch
from scipy.stats import pearsonr
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from symbiont_stats import SYMBIONT_COLUMNS, add_symbiont_stats

# ---- Paths -------------------------------------------------------------------

RESULTS_DIR    = Path("results")
NF_PARAMS      = Path("nf-params.json")
GENERAL_STATS  = RESULTS_DIR / "multiqc" / "star_salmon" / "multiqc_report_data" / "multiqc_general_stats.txt"
GENE_COUNTS    = RESULTS_DIR / "star_salmon" / "salmon.merged.gene_counts.tsv"
GENE_TPM       = RESULTS_DIR / "star_salmon" / "salmon.merged.gene_tpm.tsv"
SYMBIONT_STATS = RESULTS_DIR / "symbiont_mapping" / "mapping" / "stats.txt"     # 01_symbiont_mapping.sh

OUT_DIR     = RESULTS_DIR / "paper_summary"
FIGURES_DIR = OUT_DIR / "figures"
TABLES_DIR  = OUT_DIR / "tables"
PER_SAMPLE          = TABLES_DIR / "per_sample_statistics.csv"
PER_SAMPLE_SYMBIONT = TABLES_DIR / "per_sample_statistics_with_symbiont.csv"

# ---- Settings ----------------------------------------------------------------

sns.set_style("whitegrid")
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300

CORAL, SYMBIONT, UNMAPPED = '#3498db', '#e67e22', '#95a5a6'
CONTROL, DARK = '#3498db', '#e74c3c'

# MultiQC general-stats columns; the first one present in a row is used
MULTIQC_COLUMNS = {
    'Total_Reads': ['FastQC (raw)_mqc-generalstats-fastqc_raw-total_sequences'],
    'Uniquely_Mapped_Reads': ['STAR_mqc-generalstats-star-uniquely_mapped'],
    'Mapping_Rate': ['STAR_mqc-generalstats-star-uniquely_mapped_percent',
                     'Salmon_mqc-generalstats-salmon-percent_mapped',
                     'Samtools_mqc-generalstats-samtools-reads_mapped_percent'],
    'GC_Content': ['FastQC (raw)_mqc-generalstats-fastqc_raw-percent_gc',
                   'FastQC (trimmed)_mqc-generalstats-fastqc_trimmed-percent_gc'],
    'Duplication_Rate': ['Picard: Mark Duplicates_mqc-generalstats-picard_mark_duplicates-PERCENT_DUPLICATION',
                         'FastQC (raw)_mqc-generalstats-fastqc_raw-percent_duplicates'],
}
FASTQC_METRICS = ['Total_Reads', 'GC_Content', 'Duplication_Rate']

# per_sample_statistics.csv keeps only the symbiont mapping columns;
# per_sample_statistics_with_symbiont.csv also has the read composition
PER_SAMPLE_COLUMNS = (['Sample', 'Timepoint', 'Condition']
                      + list(MULTIQC_COLUMNS)
                      + SYMBIONT_COLUMNS
                      + ['Total_Counts', 'Genes_Detected', 'Genes_GT_10', 'Genes_GT_100',
                         'Median_Gene_Count', 'Mean_Gene_Count', 'Max_Gene_Count',
                         'Median_TPM', 'Mean_TPM', 'Genes_TPM_GT_1', 'Genes_TPM_GT_10'])


# ---- Inputs ------------------------------------------------------------------

def read_matrix(path):
    m = pd.read_csv(path, sep='\t', index_col=0)
    m = m.drop(columns='gene_name', errors='ignore')
    return m.apply(pd.to_numeric, errors='coerce').fillna(0)


def sample_metadata(samples):
    """Sample names: Day0_1 (Day 0, control) or Day1_C1 / Day1_T1 (C = control, T = dark cue)"""
    rows = []
    for sample in samples:
        day, rest = sample.split('_')[:2]
        if day == 'Day0':
            condition, replicate = 'Control', rest
        else:
            condition = {'C': 'Control', 'T': 'Dark'}.get(rest[0], rest[0])
            replicate = rest[1:]
        rows.append({'Sample': sample, 'Timepoint': day, 'Condition': condition, 'Replicate': replicate})
    return pd.DataFrame(rows)


def sequencing_stats(gs):
    """One row per sample from the MultiQC general stats"""
    rows = []
    for sample in gs.index:
        row = {'Sample': sample}
        for metric, columns in MULTIQC_COLUMNS.items():
            for col in columns:
                if col in gs.columns and pd.notna(gs.loc[sample, col]):
                    row[metric] = gs.loc[sample, col]
                    break
        rows.append(row)
    stats = pd.DataFrame(rows)

    # MultiQC lists each sample as Day0_1 (STAR) and Day0_1_1 / Day0_1_2 (FastQC R1 / R2):
    # keep the STAR row and take the FastQC values from the R1 row
    names = set(stats['Sample'])
    read_rows = set()
    for s in names:
        base = s.rsplit('_', 1)[0]
        if s.endswith(('_1', '_2')) and {f"{base}_1", f"{base}_2", base} <= names:
            read_rows.add(s)
    stats = stats[~stats['Sample'].isin(read_rows)].copy()
    for idx, row in stats.iterrows():
        r1 = f"{row['Sample']}_1"
        if r1 not in read_rows or r1 not in gs.index:
            continue
        for metric in FASTQC_METRICS:
            if pd.isna(row.get(metric)):
                for col in MULTIQC_COLUMNS[metric]:
                    if col in gs.columns and pd.notna(gs.loc[r1, col]):
                        stats.at[idx, metric] = gs.loc[r1, col]
                        break
    return stats


def per_sample_table(meta, seq, counts, tpm):
    expr = pd.DataFrame({
        'Sample': counts.columns,
        'Total_Counts': counts.sum(axis=0).values,
        'Genes_Detected': (counts > 0).sum(axis=0).values,
        'Genes_GT_10': (counts > 10).sum(axis=0).values,
        'Genes_GT_100': (counts > 100).sum(axis=0).values,
        'Median_Gene_Count': counts.median(axis=0).values,
        'Mean_Gene_Count': counts.mean(axis=0).values,
        'Max_Gene_Count': counts.max(axis=0).values,
    })
    tpm_stats = pd.DataFrame({
        'Sample': tpm.columns,
        'Median_TPM': tpm.median(axis=0).values,
        'Mean_TPM': tpm.mean(axis=0).values,
        'Genes_TPM_GT_1': (tpm > 1).sum(axis=0).values,
        'Genes_TPM_GT_10': (tpm > 10).sum(axis=0).values,
    })
    return (meta.merge(seq, on='Sample', how='left')
                .merge(expr, on='Sample', how='left')
                .merge(tpm_stats, on='Sample', how='left'))


def ordered(table):
    return table[[c for c in PER_SAMPLE_COLUMNS if c in table.columns]]


def mean_sd(values, fmt, unit=''):
    return f"{values.mean():{fmt}}{unit} ± {values.std():{fmt}}{unit}"


def summary_table(meta, seq, composition, counts, params):
    rows = [
        ['Total Samples', len(meta)],
        ['Timepoints', ', '.join(sorted(meta['Timepoint'].unique()))],
        ['Conditions', ', '.join(sorted(meta['Condition'].unique()))],
        ['Replicates per condition', meta.groupby(['Timepoint', 'Condition']).size().mean()],
        ['Total Reads (mean ± SD)', mean_sd(seq['Total_Reads'], '.2e')],
        ['G. fascicularis Genome Uniquely Mapped Rate (mean ± SD)', mean_sd(seq['Mapping_Rate'], '.2f', '%')],
        ['Coral-Mapped Reads (mean ± SD)', mean_sd(composition['Coral_Reads_Percentage'], '.2f', '%')],
        ['Symbiont-Mapped Reads (mean ± SD)', mean_sd(composition['Symbiont_Reads_Percentage'], '.2f', '%')],
        ['Unmapped Reads (mean ± SD)', mean_sd(composition['Unmapped_Reads_Percentage'], '.2f', '%')],
        ['Total Genes in Reference', len(counts)],
        ['Genes with Detected Expression', (counts.sum(axis=1) > 0).sum()],
        ['Genes Expressed in All Samples', (counts > 0).all(axis=1).sum()],
        ['Aligner', params.get('aligner', 'N/A')],
        ['Quantification Method', params.get('pseudo_aligner', 'N/A')],
        ['Trimming Tool', params.get('trimmer', 'N/A')],
    ]
    pd.DataFrame(rows, columns=['Metric', 'Value']).to_csv(TABLES_DIR / "rnaseq_summary_table.csv", index=False)


# ---- Figures -----------------------------------------------------------------

def save(fig, name):
    fig.savefig(FIGURES_DIR / name, bbox_inches='tight')
    plt.close(fig)
    print(f"✓ {name}")


def plot_expression_distribution(counts):
    """Supp. Fig. 15"""
    fig, axes = plt.subplots(2, 2, figsize=(14, 12))

    axes[0, 0].hist(np.log2(counts + 1).values.flatten(), bins=100, color='skyblue', edgecolor='black')
    axes[0, 0].set_xlabel('log2(counts + 1)', fontsize=12)
    axes[0, 0].set_ylabel('Frequency', fontsize=12)
    axes[0, 0].set_title('Distribution of Gene Expression Levels', fontsize=14, fontweight='bold')

    expressed_genes = (counts > 0).sum(axis=0)
    axes[0, 1].bar(range(len(expressed_genes)), expressed_genes.values, color='coral', edgecolor='black')
    axes[0, 1].set_xlabel('Sample', fontsize=12)
    axes[0, 1].set_ylabel('Number of Expressed Genes', fontsize=12)
    axes[0, 1].set_title('Expressed Genes per Sample', fontsize=14, fontweight='bold')
    axes[0, 1].tick_params(axis='x', rotation=90, labelsize=8)

    library_size = counts.sum(axis=0)
    axes[1, 0].bar(range(len(library_size)), library_size.values, color='mediumpurple', edgecolor='black')
    axes[1, 0].set_xlabel('Sample', fontsize=12)
    axes[1, 0].set_ylabel('Total Counts', fontsize=12)
    axes[1, 0].set_title('Library Size per Sample', fontsize=14, fontweight='bold')
    axes[1, 0].tick_params(axis='x', rotation=90, labelsize=8)
    axes[1, 0].ticklabel_format(style='scientific', axis='y', scilimits=(0, 0))

    gene_totals = counts.sum(axis=1).sort_values(ascending=False)
    cumulative = np.cumsum(gene_totals) / gene_totals.sum() * 100
    axes[1, 1].plot(range(len(cumulative)), cumulative.values, color='darkgreen', linewidth=2)
    axes[1, 1].axhline(y=50, color='red', linestyle='--', label='50% of expression')
    axes[1, 1].axhline(y=90, color='orange', linestyle='--', label='90% of expression')
    axes[1, 1].set_xlabel('Number of Genes (ranked by expression)', fontsize=12)
    axes[1, 1].set_ylabel('Cumulative Expression (%)', fontsize=12)
    axes[1, 1].set_title('Cumulative Gene Expression', fontsize=14, fontweight='bold')
    axes[1, 1].legend()
    axes[1, 1].grid(True, alpha=0.3)

    plt.tight_layout()
    save(fig, "expression_distribution.png")


def plot_pca(log_counts, meta):
    """Supp. Fig. 17b; log_counts: log2(count + 1), genes x samples"""
    scaled = StandardScaler().fit_transform(log_counts.T)
    pca = PCA(n_components=min(10, log_counts.shape[1]), svd_solver='full')
    result = pca.fit_transform(scaled)
    var = pca.explained_variance_ratio_

    pca_df = pd.DataFrame(result[:, :4], columns=['PC1', 'PC2', 'PC3', 'PC4'], index=log_counts.columns)
    pca_df = pca_df.merge(meta.set_index('Sample'), left_index=True, right_index=True)

    fig, axes = plt.subplots(1, 2, figsize=(16, 7))
    conditions = pca_df['Condition'].unique()
    colors = sns.color_palette("husl", len(conditions))
    for ax, (x, y) in zip(axes, [(1, 2), (3, 4)]):
        for i, condition in enumerate(conditions):
            mask = pca_df['Condition'] == condition
            ax.scatter(pca_df.loc[mask, f'PC{x}'], pca_df.loc[mask, f'PC{y}'],
                       c=[colors[i]], label=condition, s=100, alpha=0.7, edgecolor='black')
        ax.set_xlabel(f'PC{x} ({var[x - 1] * 100:.1f}%)', fontsize=12)
        ax.set_ylabel(f'PC{y} ({var[y - 1] * 100:.1f}%)', fontsize=12)
        ax.set_title(f'PCA: PC{x} vs PC{y}', fontsize=14, fontweight='bold')
        ax.legend()
        ax.grid(True, alpha=0.3)
    plt.tight_layout()
    save(fig, "pca_plot.png")

    pca_df.to_csv(TABLES_DIR / "pca_results.csv")
    pd.DataFrame({'PC': [f'PC{i + 1}' for i in range(len(var))],
                  'Variance_Explained': var * 100}).to_csv(TABLES_DIR / "pca_variance_explained.csv", index=False)


def plot_mapping_rates(per_sample, composition):
    """Supp. Fig. 13a-e: coral (STAR) vs symbiont (Bowtie2) mapping rates"""
    coral, sym = per_sample['Mapping_Rate'], per_sample['Symbiont_Mapping_Rate']

    # a: stacked per sample
    fig, ax = plt.subplots(figsize=(14, 6))
    x = np.arange(len(per_sample))
    ax.bar(x, coral, label='Coral Genome Mapping', color=CORAL, alpha=0.8, edgecolor='black')
    ax.bar(x, sym, bottom=coral, label='Symbiont Mapping', color=SYMBIONT, alpha=0.8, edgecolor='black')
    ax.set_xlabel('Sample', fontsize=12)
    ax.set_ylabel('Mapping Rate (%)', fontsize=12)
    ax.set_title('Coral and Symbiont Mapping Rates per Sample (Stacked)', fontsize=14, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(per_sample['Sample'], rotation=90, fontsize=8)
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3, axis='y')
    fig.tight_layout()
    save(fig, "mapping_stacked_per_sample.png")

    # b, c: mean ± SD by condition and by timepoint
    for group, name in [('Condition', 'mapping_rates_by_condition.png'), ('Timepoint', 'mapping_rates_by_timepoint.png')]:
        fig, ax = plt.subplots(figsize=(8, 6))
        stats = per_sample.groupby(group)[['Mapping_Rate', 'Symbiont_Mapping_Rate']].agg(['mean', 'std']).sort_index()
        x_pos = np.arange(len(stats))
        width = 0.35
        ax.bar(x_pos - width / 2, stats['Mapping_Rate']['mean'], width, yerr=stats['Mapping_Rate']['std'], capsize=5,
               label='Coral Mapping', color=CORAL, alpha=0.8, edgecolor='black')
        ax.bar(x_pos + width / 2, stats['Symbiont_Mapping_Rate']['mean'], width, yerr=stats['Symbiont_Mapping_Rate']['std'],
               capsize=5, label='Symbiont Mapping', color=SYMBIONT, alpha=0.8, edgecolor='black')
        ax.set_xticks(x_pos)
        ax.set_xticklabels(stats.index, fontsize=11)
        ax.set_ylabel('Mapping Rate (%)', fontsize=12)
        ax.set_title(f'Mapping Rates by {group}', fontsize=13, fontweight='bold')
        ax.legend(fontsize=10)
        ax.grid(True, alpha=0.3, axis='y')
        fig.tight_layout()
        save(fig, name)

    # d: read composition, % of raw reads
    c_mean = composition['Coral_Reads_Percentage'].mean()
    c_sd = composition['Coral_Reads_Percentage'].std()
    s_mean = composition['Symbiont_Reads_Percentage'].mean()
    s_sd = composition['Symbiont_Reads_Percentage'].std()
    u_mean = composition['Unmapped_Reads_Percentage'].mean()
    fig, ax = plt.subplots(figsize=(8, 6))
    bar = ['All Samples']
    ax.bar(bar, [c_mean], label='Coral-specific Reads', color=CORAL, alpha=0.8, edgecolor='black')
    ax.bar(bar, [s_mean], bottom=[c_mean], label='Symbiont Reads', color=SYMBIONT, alpha=0.8, edgecolor='black')
    ax.bar(bar, [u_mean], bottom=[c_mean + s_mean], label='Unmapped/Other', color=UNMAPPED, alpha=0.8, edgecolor='black')
    ax.text(0, c_mean / 2, f'{c_mean:.1f}%\n(±{c_sd:.1f}%)', ha='center', va='center', fontsize=11, fontweight='bold')
    ax.text(0, c_mean + s_mean / 2, f'{s_mean:.1f}%\n(±{s_sd:.1f}%)', ha='center', va='center', fontsize=11, fontweight='bold')
    ax.text(0, c_mean + s_mean + u_mean / 2, f'{u_mean:.1f}%', ha='center', va='center', fontsize=11, fontweight='bold')
    ax.set_ylabel('Percentage of Total Reads (%)', fontsize=12)
    ax.set_title('Read Composition Overview', fontsize=13, fontweight='bold')
    ax.legend(fontsize=10)
    ax.set_ylim(0, 100)
    ax.grid(True, alpha=0.3, axis='y')
    fig.tight_layout()
    save(fig, "read_composition_overview.png")

    # e: coral vs symbiont mapping, with linear fit and Pearson r
    d = per_sample.dropna(subset=['Mapping_Rate', 'Symbiont_Mapping_Rate'])
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(d['Mapping_Rate'], d['Symbiont_Mapping_Rate'],
               c=[DARK if c == 'Dark' else CONTROL for c in d['Condition']], s=100, alpha=0.7, edgecolor='black')
    fit = np.poly1d(np.polyfit(d['Mapping_Rate'], d['Symbiont_Mapping_Rate'], 1))
    x_line = np.linspace(d['Mapping_Rate'].min(), d['Mapping_Rate'].max(), 100)
    ax.plot(x_line, fit(x_line), "r--", alpha=0.8, linewidth=2)
    r, p = pearsonr(d['Mapping_Rate'], d['Symbiont_Mapping_Rate'])
    ax.set_title(f'Coral vs Symbiont Mapping\n(r = {r:.3f}, p = {p:.2e})', fontsize=13, fontweight='bold')
    ax.set_xlabel('Coral Genome Mapping Rate (%)', fontsize=12)
    ax.set_ylabel('Symbiont Mapping Rate (%)', fontsize=12)
    ax.grid(True, alpha=0.3)
    ax.legend(handles=[Patch(facecolor=CONTROL, label='Control'), Patch(facecolor=DARK, label='Dark')], fontsize=10)
    fig.tight_layout()
    save(fig, "coral_vs_symbiont_scatter.png")


def plot_symbiont_statistics(per_sample):
    """Supp. Fig. 14"""
    sym = per_sample['Symbiont_Mapping_Rate']
    fig, axes = plt.subplots(2, 2, figsize=(16, 12))

    # a: per sample, sorted
    ax = axes[0, 0]
    srt = per_sample.sort_values('Symbiont_Mapping_Rate', ascending=False)
    ax.bar(range(len(srt)), srt['Symbiont_Mapping_Rate'],
           color=[DARK if c == 'Dark' else CONTROL for c in srt['Condition']])
    ax.set_xlabel('Sample (sorted by symbiont %)', fontsize=11)
    ax.set_ylabel('Symbiont Mapping Rate (%)', fontsize=11)
    ax.set_title('Symbiont Mapping Rate per Sample', fontsize=13, fontweight='bold')
    ax.axhline(y=sym.mean(), color='black', linestyle='--', linewidth=2, alpha=0.7, label='Mean')
    ax.legend()
    ax.grid(True, alpha=0.3, axis='y')

    # b: by condition
    ax = axes[0, 1]
    stats = per_sample.groupby('Condition')['Symbiont_Mapping_Rate'].agg(['mean', 'std'])
    x_pos = np.arange(len(stats))
    ax.bar(x_pos, stats['mean'], yerr=stats['std'], capsize=10, color=[CONTROL, DARK], alpha=0.7, edgecolor='black')
    ax.set_xticks(x_pos)
    ax.set_xticklabels(stats.index, fontsize=11)
    ax.set_ylabel('Symbiont Mapping Rate (%)', fontsize=11)
    ax.set_title('Symbiont Mapping Rate by Condition', fontsize=13, fontweight='bold')
    ax.grid(True, alpha=0.3, axis='y')

    # c: by timepoint
    ax = axes[1, 0]
    stats = per_sample.groupby('Timepoint')['Symbiont_Mapping_Rate'].agg(['mean', 'std']).sort_index()
    x_pos = np.arange(len(stats))
    ax.bar(x_pos, stats['mean'], yerr=stats['std'], capsize=10, color='#2ecc71', alpha=0.7, edgecolor='black')
    ax.set_xticks(x_pos)
    ax.set_xticklabels(stats.index, fontsize=11)
    ax.set_ylabel('Symbiont Mapping Rate (%)', fontsize=12)
    ax.set_title('Symbiont Mapping Rate by Timepoint', fontsize=13, fontweight='bold')
    ax.grid(True, alpha=0.3, axis='y')

    # d: coral vs symbiont mapping rate
    ax = axes[1, 1]
    means = [per_sample['Mapping_Rate'].mean(), sym.mean()]
    sds = [per_sample['Mapping_Rate'].std(), sym.std()]
    ax.bar(range(2), means, yerr=sds, capsize=10, color=[CORAL, SYMBIONT], alpha=0.7, edgecolor='black')
    ax.set_xticks(range(2))
    ax.set_xticklabels(['Coral Genome\nMapping', 'Symbiont\nMapping'], fontsize=11)
    ax.set_ylabel('Mapping Rate (%)', fontsize=11)
    ax.set_title('Mapping Rates: Coral vs Symbiont', fontsize=13, fontweight='bold')
    ax.grid(True, alpha=0.3, axis='y')
    for i, (m, sd) in enumerate(zip(means, sds)):
        ax.text(i, m + sd + 1, f'{m:.1f}%', ha='center', fontsize=11, fontweight='bold')

    plt.tight_layout()
    save(fig, "symbiont_statistics.png")


# ---- Run ---------------------------------------------------------------------

def main():
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    params = json.loads(NF_PARAMS.read_text())
    counts = read_matrix(GENE_COUNTS)
    tpm = read_matrix(GENE_TPM)
    meta = sample_metadata(counts.columns)
    seq = sequencing_stats(pd.read_csv(GENERAL_STATS, sep='\t', index_col=0))
    base = ordered(per_sample_table(meta, seq, counts, tpm))

    add_symbiont_stats(base, SYMBIONT_STATS).to_csv(PER_SAMPLE_SYMBIONT, index=False)
    composition = pd.read_csv(PER_SAMPLE_SYMBIONT)
    summary_table(meta, seq, composition, counts, params)

    ordered(base.merge(composition[['Sample'] + SYMBIONT_COLUMNS], on='Sample', how='left')).to_csv(PER_SAMPLE, index=False)
    per_sample = pd.read_csv(PER_SAMPLE)

    log_filtered = np.log2(counts[counts.sum(axis=1) > 10] + 1)
    log_filtered.corr().to_csv(TABLES_DIR / "sample_correlation_matrix.csv")

    plot_expression_distribution(counts)
    plot_pca(log_filtered, meta)
    plot_mapping_rates(per_sample, composition)
    plot_symbiont_statistics(per_sample)
    print(f"✓ Outputs in {OUT_DIR}")


if __name__ == "__main__":
    main()
