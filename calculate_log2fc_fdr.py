#!/usr/bin/env python3
"""Summarize retained guide counts and calculate P2 log2FC and BH FDR."""
import argparse
import csv
import math
import statistics
from pathlib import Path

from statistics_bh import benjamini_hochberg, paired_t_pvalue

ROOT = Path(__file__).resolve().parent
GROUPS = ['YPS_P2', 'AA_P2', 'Furfural_P2', 'HLC30_P2']
T0 = [f'T0_PCR{i}' for i in range(1, 4)]
PSEUDOCOUNT = 1.0


def read_tsv(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write_tsv(path, rows):
    def fmt(value):
        if value is None:
            return ''
        return f'{value:.12g}' if isinstance(value, float) else value
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows({k: fmt(v) for k, v in row.items()} for row in rows)


def summary(values):
    mean = statistics.mean(values)
    sd = statistics.stdev(values)
    return mean, sd, 100 * sd / mean if mean else None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--counts-dir', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--library', type=Path, default=ROOT / 'grna_library.tsv')
    args = parser.parse_args()
    library = read_tsv(args.library)
    genes = [r['gene'] for r in library]
    if len(set(genes)) != len(genes):
        raise ValueError('Duplicate gene names')
    samples = T0 + [f'{g}_R{i}' for g in GROUPS for i in range(1, 4)]
    counts, cpms = {}, {}
    for sample in samples:
        records = read_tsv(args.counts_dir / f'{sample}.counts.tsv')
        by_gene = {r['gene']: r for r in records}
        if len(by_gene) != len(records) or set(by_gene) != set(genes):
            raise ValueError(f'Guide set mismatch in {sample}')
        if any(by_gene[r['gene']]['spacer'] != r['spacer'] for r in library):
            raise ValueError(f'Spacer mismatch in {sample}')
        counts[sample] = {g: int(by_gene[g]['total_count']) for g in genes}
        total = sum(counts[sample].values())
        if total <= 0 or any(n < 0 for n in counts[sample].values()):
            raise ValueError(f'Invalid counts in {sample}')
        cpms[sample] = {g: counts[sample][g] * 1_000_000.0 / total for g in genes}

    combined, results = [], []
    pvalues = {group: [] for group in GROUPS}
    for record in library:
        gene = record['gene']
        row = {k: record[k] for k in ('gene', 'spacer', 'control')}
        t0 = [cpms[s][gene] for s in T0]
        t0_mean, t0_sd, t0_cv = summary(t0)
        for sample in T0:
            row[sample + '_count'] = counts[sample][gene]
            row[sample + '_cpm'] = cpms[sample][gene]
        row.update(T0_mean_count=statistics.mean(counts[s][gene] for s in T0),
                   T0_mean_cpm=t0_mean, T0_mean_percent=t0_mean / 1_000_000,
                   T0_sd_cpm=t0_sd, T0_cv_percent=t0_cv,
                   T0_n_detected=sum(counts[s][gene] > 0 for s in T0))
        result = {k: record[k] for k in ('gene', 'spacer', 'control')}
        result.update(T0_mean_cpm=t0_mean, T0_mean_percent=t0_mean / 1_000_000,
                      T0_cv_percent=t0_cv, pseudocount_cpm=PSEUDOCOUNT)
        for group in GROUPS:
            reps = [f'{group}_R{i}' for i in range(1, 4)]
            for sample in reps:
                row[sample + '_count'] = counts[sample][gene]
                row[sample + '_cpm'] = cpms[sample][gene]
            mean, sd, cv = summary([cpms[s][gene] for s in reps])
            row.update({group + '_mean_count': statistics.mean(counts[s][gene] for s in reps),
                        group + '_mean_cpm': mean, group + '_mean_percent': mean / 1_000_000,
                        group + '_sd_cpm': sd, group + '_cv_percent': cv,
                        group + '_n_detected': sum(counts[s][gene] > 0 for s in reps)})
            values = [math.log2((cpms[s][gene] + PSEUDOCOUNT) / (t0_mean + PSEUDOCOUNT)) for s in reps]
            p = paired_t_pvalue(values)
            for i, value in enumerate(values, 1):
                result[f'{group}_log2fc_r{i}'] = value
            result[group + '_mean_log2fc'] = statistics.mean(values)
            result[group + '_sd_log2fc'] = statistics.stdev(values)
            result[group + '_one_sample_t_pvalue'] = p
            result[group + '_test_status'] = 'tested' if p is not None else 'not_estimable_zero_variance'
            pvalues[group].append(p)
        combined.append(row)
        results.append(result)
    for group in GROUPS:
        for row, q in zip(results, benjamini_hochberg(pvalues[group])):
            row[group + '_fdr_bh'] = q
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name in ('combined_counts_P2_vs_T0.tsv', 'log2foldchange_vs_T0.tsv'):
        if (args.output_dir / name).exists():
            raise FileExistsError(args.output_dir / name)
    write_tsv(args.output_dir / 'combined_counts_P2_vs_T0.tsv', combined)
    write_tsv(args.output_dir / 'log2foldchange_vs_T0.tsv', results)


if __name__ == '__main__':
    main()
