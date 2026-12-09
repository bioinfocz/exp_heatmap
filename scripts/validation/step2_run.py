"""Run the vNext chromosome 2 acceptance configurations on the tagged benchmark input."""

import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys


def measure_pair_storage(root):
    stats = ['xpehh', 'xpnsl', 'hudson_fst', 'delta_tajima_d']
    rows = []
    for stat in stats:
        raw = root / 'vnext-raw' / stat
        normalized = root / 'vnext-normalized' / stat
        pair_bytes = [(d / 'pair-0001.tsv').stat().st_size for d in (raw, normalized)]
        rows.append([stat, *pair_bytes, sum(pair_bytes), (raw / 'population-counts.npz').stat().st_size])
    with (root / 'vnext-storage.tsv').open('w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['statistic', 'raw_pair_bytes', 'normalized_pair_bytes', 'pair_bytes_total', 'raw_shared_counts_bytes'])
        writer.writerows(rows)
    audit = json.loads((root / 'tag-v1.3.2' / 'input-audit.json').read_text())
    span = audit['autosome_bp'] / audit['chr2_bp']
    for pops in (8, 12):
        size = sum(row[3] for row in rows) * (pops * (pops - 1) // 2) * span
        print(f'{pops} populations, all four statistics, one setting: {size / 1e9:.1f} GB of pair TSVs')
    mixed = (1225 * (rows[0][3] + rows[1][3]) + 1953 * rows[2][3]) * span
    print(f'Mixed 50/63, two XP statistics and FST, one setting: {mixed / 1e12:.2f} TB of pair TSVs')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, required=True, help='Directory with chr2.zarr and CEU_YRI.panel.tsv')
    parser.add_argument('--results', type=Path, required=True, help='Local validation/chr2 directory')
    parser.add_argument('--mode', choices=['legacy', 'raw', 'repeat', 'normalize', 'storage'], required=True)
    parser.add_argument('--stat', action='append', choices=['xpehh', 'xpnsl', 'hudson_fst', 'delta_tajima_d'])
    args = parser.parse_args()
    root = args.results.resolve()
    if args.mode == 'storage':
        return measure_pair_storage(root)
    source = json.loads((root / 'tag-v1.3.2' / 'input-environment.json').read_text())
    provenance = {'dataset': '1000 Genomes Project Phase 3', 'dataset_release': '20130502, integrated v5b',
                  'assembly': 'GRCh37', 'population_label_source': 'integrated_call_samples_v3.20130502.ALL.panel:pop',
                  'individual_manifest_version': 'Phase 3 CEU and YRI in source VCF order',
                  'qc_policy': 'Published phased Phase 3 calls; biallelic SNP records; no additional individual QC.',
                  'relatedness_policy': 'All released CEU and YRI panel members; no additional kinship filter.',
                  'question': 'Does the Step 2 implementation reproduce the tag and direct calculations on chromosome 2?',
                  'input_checksums': {'release_vcf': source['vcf_sha256'], 'release_panel': source['panel_sha256']}}
    meta = root / 'validation-provenance.json'
    if meta.exists() and json.loads(meta.read_text()) != provenance:
        raise ValueError(f'Provenance differs from the existing record in {meta}')
    if not meta.exists():
        meta.write_text(json.dumps(provenance, indent=2, sort_keys=True) + '\n')
    prefix = [sys.executable, '-m', 'exp_heatmap.cli']
    for stat in args.stat or ['xpehh', 'xpnsl', 'delta_tajima_d', 'hudson_fst']:
        if args.mode == 'normalize':
            cmd = prefix + ['normalize', str(root / 'vnext-raw' / stat), '-o', str(root / 'vnext-normalized' / stat)]
        else:
            cmd = prefix + ['compute', str(args.cache / 'chr2.zarr'), str(args.cache / 'CEU_YRI.panel.tsv'),
                            '--provenance', str(meta), '-t', stat, '-o', str(root / f'vnext-{args.mode}' / stat), '--no-log']
            if args.mode == 'legacy':
                cmd.append('--legacy')
        print(' '.join(cmd), flush=True)
        subprocess.run(cmd, check=True)


if __name__ == '__main__':
    main()
