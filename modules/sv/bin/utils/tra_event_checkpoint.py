#!/usr/bin/env python3
"""TRA event checkpoint: record how many TRA events a comparison yielded.

Reads the sv_tra_te annotated event table and writes a one-row TSV with
n_events, n_breakpoints and has_tra (1/0). Downstream sv_tra_bp_motif rules
consume this checkpoint to decide between real analysis and placeholder
outputs when a comparison has no TRA events.

Usage:
  python tra_event_checkpoint.py \
      -e youth_vs_aged/tra_te/tra_events_annotated.tsv \
      -o youth_vs_aged/tra_te/tra_event_checkpoint.tsv
"""
import argparse
import os

import pandas as pd

COLUMNS = ['n_events', 'n_breakpoints', 'has_tra']


def count_events(events_tsv):
    """Return number of data rows in the annotated TRA event table."""
    if not events_tsv or not os.path.exists(events_tsv):
        return 0
    try:
        df = pd.read_csv(events_tsv, sep='\t')
    except pd.errors.EmptyDataError:
        return 0
    return len(df)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-e', '--events', required=True,
                    help='tra_events_annotated.tsv produced by sv_tra_te')
    ap.add_argument('-o', '--out', required=True,
                    help='output checkpoint TSV path')
    args = ap.parse_args()

    n = count_events(args.events)
    out = pd.DataFrame([[n, 2 * n, int(n > 0)]], columns=COLUMNS)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    out.to_csv(args.out, sep='\t', index=False)
    print(f'[checkpoint] events {n}; has_tra {int(n > 0)}')


if __name__ == '__main__':
    main()
