#!/usr/bin/env python3
"""Count T0 and P2 samples from paired barcode FASTQ directories."""
import argparse
import csv
from pathlib import Path

from count_grnas_hybrid import build_indices, count_sample, read_library, read_reference

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reads-dir', type=Path, required=True,
                        help='Directory containing barcode01, barcode02, etc.')
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--library', type=Path, default=ROOT / 'grna_library.tsv')
    parser.add_argument('--reference', type=Path, default=ROOT / 'SNR52_N20_gRNA_scaffold.fasta')
    parser.add_argument('--metadata', type=Path, default=ROOT / 'sample_metadata.tsv')
    args = parser.parse_args()
    if args.output_dir.exists() and any(args.output_dir.iterdir()):
        parser.error('Output directory must be new or empty')
    library = read_library(args.library)
    with args.metadata.open(encoding='utf-8-sig', newline='') as handle:
        metadata = list(csv.DictReader(handle, delimiter='\t'))
    left, right = read_reference(args.reference)
    indices = build_indices(library, max_distance=2)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    qc = []
    for sample in metadata:
        paths = []
        for barcode in sample['barcode_pair'].split('+'):
            files = sorted((args.reads_dir / barcode).glob('*.fastq.gz'))
            if not files:
                raise FileNotFoundError(f'No .fastq.gz files in {args.reads_dir / barcode}')
            paths.extend(files)
        result = count_sample(sample['sample'], paths, library, indices, left, right, args.output_dir)
        qc.append(result)
        print(sample['sample'], 'assigned:', result['assigned_total_reads'], flush=True)
    with (args.output_dir / 'qc_summary.tsv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(qc[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(qc)


if __name__ == '__main__':
    main()
