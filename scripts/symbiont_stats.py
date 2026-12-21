"""
symbiont_stats.py
Symbiont read counts per sample (seqkit stats from 01_symbiont_mapping.sh) and the read composition
(coral / symbiont / unmapped, % of raw reads). Used by 02_qc_summary.py.
"""

from pathlib import Path

import pandas as pd

SYMBIONT_COLUMNS = ['Symbiont_Mapped_Reads', 'Symbiont_Unmapped_Reads', 'Symbiont_Total_Reads', 'Symbiont_Mapping_Rate']
COMPOSITION_COLUMNS = ['Coral_Mapped_Reads', 'Unmapped_Reads',
                       'Coral_Reads_Percentage', 'Symbiont_Reads_Percentage', 'Unmapped_Reads_Percentage']

# <sample>/<sample>.symbiodiniaceae.<mapped|unmapped>_<1|2>.fq.gz
FILE_PATTERN = r'^([^/]+)/\1\.symbiodiniaceae\.(mapped|unmapped)_([12])\.fq\.gz$'


def read_symbiont_stats(stats_file):
    """Mapped / unmapped read pairs per sample; stats_file: path to stats.txt"""
    stats_file = Path(stats_file)
    if not stats_file.exists():
        raise FileNotFoundError(f"{stats_file} not found: run scripts/01_symbiont_mapping.sh first")

    stats = pd.read_csv(stats_file, sep=r'\s+', thousands=',')
    parts = stats['file'].str.extract(FILE_PATTERN)
    parts.columns = ['Sample', 'FileType', 'Read']
    if parts['Sample'].isna().any():
        raise ValueError(f"{parts['Sample'].isna().sum()} lines of {stats_file} do not match "
                         "<sample>/<sample>.symbiodiniaceae.<mapped|unmapped>_<1|2>.fq.gz")

    reads = parts.assign(n=stats['num_seqs']).pivot(index=['Sample', 'FileType'], columns='Read', values='n')
    if reads.isna().any().any():
        raise ValueError(f"R1 or R2 file missing in {stats_file}: {reads[reads.isna().any(axis=1)].index.tolist()}")
    if (reads['1'] != reads['2']).any():
        raise ValueError(f"R1 and R2 read counts differ: {reads[reads['1'] != reads['2']].index.tolist()}")

    reads = reads['1'].unstack('FileType')
    if reads.isna().any().any():
        raise ValueError(f"mapped or unmapped file missing in {stats_file}: "
                         f"{reads.index[reads.isna().any(axis=1)].tolist()}")

    out = pd.DataFrame({'Sample': reads.index,
                        'Symbiont_Mapped_Reads': reads['mapped'].astype(int).values,
                        'Symbiont_Unmapped_Reads': reads['unmapped'].astype(int).values})
    out['Symbiont_Total_Reads'] = out['Symbiont_Mapped_Reads'] + out['Symbiont_Unmapped_Reads']
    out['Symbiont_Mapping_Rate'] = out['Symbiont_Mapped_Reads'] / out['Symbiont_Total_Reads'] * 100
    return out


def add_symbiont_stats(per_sample, stats_file):
    """per_sample needs Sample, Total_Reads, Uniquely_Mapped_Reads and GC_Content;
    the symbiont and read-composition columns are inserted after GC_Content"""
    present = [c for c in SYMBIONT_COLUMNS + COMPOSITION_COLUMNS if c in per_sample.columns]
    if present:
        raise ValueError(f"per-sample table already has symbiont columns: {present}")
    symbiont = read_symbiont_stats(stats_file)

    ours, theirs = set(per_sample['Sample']), set(symbiont['Sample'])
    if ours != theirs:
        raise ValueError(f"Samples differ from {stats_file}: only in the per-sample table {sorted(ours - theirs)}, "
                         f"only in stats.txt {sorted(theirs - ours)}")

    merged = per_sample.merge(symbiont, on='Sample', how='left', validate='one_to_one')

    # Symbiont mapping was run on the raw reads, so its total must equal the raw read count
    wrong = merged.loc[merged['Symbiont_Total_Reads'] != merged['Total_Reads'], 'Sample'].tolist()
    if wrong:
        raise ValueError(f"Symbiont total reads differ from Total_Reads for {wrong}")
    if merged['Uniquely_Mapped_Reads'].isna().any():
        raise ValueError("Uniquely_Mapped_Reads missing for some samples")

    total = merged['Total_Reads']
    merged['Coral_Mapped_Reads'] = merged['Uniquely_Mapped_Reads']
    merged['Unmapped_Reads'] = total - merged['Coral_Mapped_Reads'] - merged['Symbiont_Mapped_Reads']
    merged['Coral_Reads_Percentage'] = merged['Coral_Mapped_Reads'] / total * 100
    merged['Symbiont_Reads_Percentage'] = merged['Symbiont_Mapped_Reads'] / total * 100
    merged['Unmapped_Reads_Percentage'] = merged['Unmapped_Reads'] / total * 100

    cols = list(per_sample.columns)
    i = cols.index('GC_Content') + 1
    print(f"✓ Symbiont read counts added for {len(merged)} samples")
    return merged[cols[:i] + SYMBIONT_COLUMNS + COMPOSITION_COLUMNS + cols[i:]]
