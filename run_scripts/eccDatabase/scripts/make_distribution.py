#!/usr/bin/env python3
"""Render eccDNA size distribution histogram from an ecc_finder CSV."""
import sys
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main(csv_path, out_png):
    try:
        df = pd.read_csv(csv_path, sep='\t', header=None)
    except pd.errors.EmptyDataError:
        df = pd.DataFrame()

    if df.empty:
        lengths = pd.Series(dtype=float)
    else:
        ncol = df.shape[1]
        if ncol >= 6:
            lengths = pd.to_numeric(df.iloc[:, 5], errors='coerce')
        else:
            lengths = pd.to_numeric(df.iloc[:, 2], errors='coerce') - pd.to_numeric(df.iloc[:, 1], errors='coerce')
        lengths = lengths[lengths.notna() & (lengths > 0)]

    fig, ax = plt.subplots(figsize=(8, 5))
    if len(lengths):
        ax.hist(lengths, bins=50, color='steelblue', edgecolor='white')
        ax.set_xlabel('eccDNA length (bp)')
        ax.set_ylabel('count')
        ax.set_title('eccDNA size distribution (n = {})'.format(len(lengths)))
    else:
        ax.text(0.5, 0.5, 'no candidates', ha='center', va='center')
        ax.set_axis_off()
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
