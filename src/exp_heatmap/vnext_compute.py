"""One-chromosome raw computation and schema-only reproduction of v1.3.2."""

from collections.abc import Mapping
from contextlib import ExitStack
from itertools import combinations

import allel
import numpy as np
import pandas as pd
import zarr

from . import compute_core
from .ancestral import ancestral_calls
from .vnext_inputs import accessible_bases, map_positions, read_chromosome
from .run_failure import report_failures
from .vnext_io import InputError, input_data, grid_checksum, output_directory, run_provenance, scientific_hash, sha256_file, write_inventory, write_json
from .vnext_stats import STATISTICS, STATUS_CODES, compute_pair, pair_polymorphic, select_grid


PROVENANCE_FIELDS = {'dataset', 'dataset_release', 'individual_manifest_version', 'qc_policy',
                     'relatedness_policy', 'population_label_source', 'question', 'seed',
                     'seed_expression', 'input_checksums', 'assembly'}


def _provenance(metadata, data, panel_file, command):
    unknown = set(metadata) - PROVENANCE_FIELDS
    if unknown:
        raise InputError(f'Unrecognized provenance fields: {sorted(unknown)}')
    record = {key: metadata.get(key) for key in PROVENANCE_FIELDS}
    if record['seed'] is not None and not record['seed_expression']:
        raise InputError('Record the sampling expression when supplying a seed')
    if record['input_checksums'] is not None and not isinstance(record['input_checksums'], Mapping):
        raise InputError('Provenance input_checksums must be an object')
    checksums = dict(record.get('input_checksums') or {})
    prepared_source = data.group.attrs.get('source_vcf_sha256')
    if prepared_source:
        checksums['prepared_vcf'] = prepared_source
    checksums.update(panel_file=sha256_file(panel_file), selected_genotypes=data.genotype_checksum)
    record.update(input_checksums=checksums, manifest_checksum=data.manifest_checksum,
                  population_label_field='pop', superpopulations=data.superpopulations,
                  individual_manifest_version=record['individual_manifest_version'] or data.manifest_checksum,
                  population_sizes=data.panel['pop'].value_counts().astype(int).to_dict())
    record.update(run_provenance(command))
    return record


def _save_counts(stage, data, index, checksum, **extra):
    pops = list(data.counts)
    counts = {p: c.subset(index) for p, c in data.counts.items()}
    path = stage / 'population-counts.npz'
    np.savez_compressed(path, populations=np.array(pops), CHROM=data.chromosome, variant_pos=data.positions[index],
                        REF=data.refs[index], ALT=data.alts[index], grid_checksum=checksum,
                        AC=np.column_stack([counts[p].ac for p in pops]),
                        AN=np.column_stack([counts[p].an for p in pops]),
                        usable_haps=np.column_stack([counts[p].usable_haps for p in pops]), **extra)
    return counts, {'path': path.name, 'grid_checksum': checksum, 'sha256': sha256_file(path),
                    'axes': ['site', 'population'], 'AC_allele': 'ALT'}


def _write_pair(stage, pair_number, pair, record, values, statuses, first, last, keys, ranks=None, polymorphic=None):
    statistic = record['statistic']
    positions, refs, alts = keys
    frame = pd.DataFrame({'CHROM': record['chromosome'], 'variant_pos': positions[first],
                          'REF': refs[first].astype('U1'), 'ALT': alts[first].astype('U1'),
                          'population_a': pair[0], 'population_b': pair[1], statistic: values,
                          'status_code': statuses})
    if polymorphic is not None:
        frame['pair_polymorphic'] = polymorphic.astype(np.uint8)
    if statistic == 'delta_tajima_d':
        frame['window_start'] = positions[first]
        frame['window_end'] = positions[last]
    if ranks is not None:
        for direction in ('ascending', 'descending'):
            frame[f'-log10_rank_score_{direction}'] = ranks[f'-log10_p_value_{direction}'].to_numpy()
    name = f'pair-{pair_number:04d}'
    frame.to_csv(stage / f'{name}.tsv', sep='\t', index=False, chunksize=50000)
    frequencies = np.bincount(statuses, minlength=len(STATUS_CODES))
    sidecar = dict(record, population_a=pair[0], population_b=pair[1], row_count=len(frame),
                   status_counts={key: int(frequencies[code]) for key, code in STATUS_CODES.items()})
    if ranks is not None:
        sidecar.update(ranking_denominator=int(np.count_nonzero(~np.isnan(values))),
                       ranking_background={'scope': 'one chromosome', 'chromosomes': [record['chromosome']],
                                           'policy': 'v1.3.2 non-NaN values, including infinities',
                                           'stored_rank_decimals': 3})
    write_json(stage / f'{name}.json', sidecar)


def compute_raw(zarr_dir, panel_file, output_dir, statistic='xpehh', *, assembly=None,
                metadata=None, legacy=False, chunked=False, grid_rule=None, threshold=0.05,
                mac=2, min_haplotypes=2, genetic_map=None, accessibility_bed=None,
                min_ehh=0.05, gap_scale=20000, max_gap=200000, include_edges=False,
                negative_fst='keep', window_size=13, use_threads=True, command=None,
                ancestral_fasta=None, ancestral_tsv=None, ancestral_version=None, ancestral_sha256=None):
    """Write pairwise raw values, site-level counts, sidecars and an inventory."""
    with ExitStack() as run:
        context = run.enter_context(report_failures(output_dir, 'compute', command, statistic=statistic))
        context['input_shard'] = str(zarr_dir)
        if statistic not in STATISTICS:
            raise InputError(f'Unsupported statistic: {statistic}')
        if legacy and statistic == 'delta_daf':
            raise InputError('delta_daf is unavailable in legacy mode')
        if statistic != 'delta_daf' and any(x is not None for x in (
                ancestral_fasta, ancestral_tsv, ancestral_version, ancestral_sha256)):
            raise InputError('Ancestral inputs apply only to delta_daf')
        if metadata is not None and not isinstance(metadata, Mapping):
            raise InputError('Provenance must be an object')
        metadata = dict(metadata or {})
        if assembly and metadata.get('assembly') and assembly != metadata['assembly']:
            raise InputError('Assembly conflicts with supplied provenance')
        assembly = assembly or metadata.get('assembly')
        with input_data(zarr_dir):
            prepared_assembly = zarr.open_group(str(zarr_dir), mode='r').attrs.get('assembly')
        if assembly and prepared_assembly and assembly != prepared_assembly:
            raise InputError('Assembly conflicts with the prepared Zarr')
        assembly = assembly or prepared_assembly
        if not assembly:
            raise InputError('Declare the genome assembly at prepare, with --assembly, or in provenance JSON')
        if legacy and (grid_rule not in (None, 'legacy_alt_af') or threshold != 0.05 or min_haplotypes != 2 or
                       window_size != 13 or negative_fst != 'keep' or mac != 2 or not use_threads):
            raise InputError('Legacy compatibility uses the fixed v1.3.2 settings')
        custom_xpehh = (genetic_map or accessibility_bed or min_ehh != 0.05 or gap_scale != 20000 or
                        max_gap != 200000 or include_edges)
        if custom_xpehh and (statistic != 'xpehh' or legacy):
            raise InputError('Custom integration options require corrected XP-EHH')
        if (statistic != 'hudson_fst' and negative_fst != 'keep') or (statistic != 'delta_tajima_d' and window_size != 13):
            raise InputError('Set the negative-estimate policy for FST and window size for delta Tajima D')
        if grid_rule is None:
            grid_rule = 'legacy_alt_af' if legacy else ('uniform_maf' if statistic in ('xpehh', 'xpnsl') else 'none')
        if statistic == 'delta_tajima_d' and not legacy and grid_rule != 'none':
            raise InputError('Corrected delta Tajima D requires the unfiltered biallelic SNP grid')
        if grid_rule == 'hybrid':
            raise InputError('The guarded hybrid is a candidate for the site-count diagnostic')
        if (grid_rule in ('none', 'union_mac') and threshold != .05) or (grid_rule != 'union_mac' and mac != 2):
            raise InputError('Use --threshold for frequency grids and --mac for union_mac')
        stage = run.enter_context(output_directory(output_dir))
        data = read_chromosome(zarr_dir, panel_file, on_chromosome=lambda chrom: context.update(chromosome=chrom))
        af = data.legacy_af() if grid_rule == 'legacy_alt_af' else None
        keep = select_grid(data.counts, grid_rule, threshold=threshold, mac=mac,
                           min_haplotypes=min_haplotypes, info_af=af).keep
        indices = np.flatnonzero(keep)
        positions, refs, alts = data.positions[indices], data.refs[indices], data.alts[indices]
        keys = (positions, refs, alts)
        checksum = grid_checksum(assembly, data.chromosome, *keys)
        frequency_source = ('INFO/AF' if af is not None else 'selected genotypes') if grid_rule != 'none' else 'no frequency cutoff'
        settings = {'statistic': statistic, 'grid_rule': grid_rule, 'frequency_source': frequency_source,
                    'min_haplotypes': None if legacy else min_haplotypes, 'legacy_v1_3_2': legacy,
                    'threshold': threshold if grid_rule in ('legacy_alt_af', 'union_maf', 'uniform_maf') else None,
                    'mac': mac if grid_rule == 'union_mac' else None,
                    'operator': '>=' if grid_rule == 'union_mac' else ('>' if grid_rule != 'none' else None)}
        options = {'min_haplotypes': min_haplotypes, 'use_threads': use_threads}
        extra = {}
        if statistic == 'delta_daf':
            direction, source, ancestry = ancestral_calls(
                data, indices, fasta=ancestral_fasta, tsv=ancestral_tsv,
                version=ancestral_version, expected_sha256=ancestral_sha256)
            extra['ancestral_orientation'] = direction
            options['ancestral_orientation'] = direction
            settings.update(ancestral=source, value_definition='DAF_a - DAF_b',
                            normalization_sites='both alleles observed across this population pair')
        counts, companion = _save_counts(stage, data, indices, checksum, **extra)
        if statistic == 'xpehh':
            options.update(map_pos=map_positions(genetic_map, data.chromosome, positions) if genetic_map else None,
                           is_accessible=accessible_bases(accessibility_bed, data.chromosome, data.positions[-1]) if accessibility_bed else None,
                           min_ehh=min_ehh, gap_scale=gap_scale, max_gap=max_gap, include_edges=include_edges)
            settings.update(map_pos_sha256=sha256_file(genetic_map) if genetic_map else None,
                            is_accessible_sha256=sha256_file(accessibility_bed) if accessibility_bed else None,
                            min_ehh=min_ehh, gap_scale=gap_scale, max_gap=max_gap, include_edges=include_edges,
                            effective_gap_policy='accessibility' if accessibility_bed else 'gap_scale')
        if statistic == 'hudson_fst':
            options['negative_fst'] = negative_fst
            settings['negative_fst'] = negative_fst
        if statistic == 'delta_tajima_d':
            options['window_size'] = window_size
            settings.update(window_size=window_size, window_unit='SNP', window_step=window_size,
                            incomplete_window='drop trailing', value_definition='tagged standardized delta' if legacy else 'D_a - D_b')
        if statistic in ('xpehh', 'xpnsl'):
            settings['use_threads'] = use_threads
        record = _provenance(metadata, data, panel_file, command)
        identity = {k: record[k] for k in ('dataset', 'dataset_release', 'individual_manifest_version',
                    'manifest_checksum', 'qc_policy', 'relatedness_policy', 'population_label_source')}
        config_hash = scientific_hash(dict(identity, assembly=assembly, backend=allel.__version__, settings=settings))
        record.update(schema_version='2', output_stage='legacy_compatibility' if legacy else 'raw',
                      assembly=assembly, chromosome=data.chromosome, statistic=statistic,
                      interval=[int(data.positions[0]), int(data.positions[-1])], persisted_representation='pairwise',
                      grid_rule=grid_rule, grid_checksum=checksum, scientific_config_hash=config_hash,
                      settings=settings, frequency_source=frequency_source, grid_marker_count=len(indices),
                      input_marker_count=len(keep), population_counts=companion, status_codes=STATUS_CODES, status_code_dtype='uint8',
                      ranking_background=None, ranking_denominator=None,
                      input_paths={'zarr': str(zarr_dir), 'panel': str(panel_file),
                                   'map_pos': str(genetic_map) if genetic_map else None,
                                   'is_accessible': str(accessibility_bed) if accessibility_bed else None})
        if statistic == 'delta_daf':
            record['ancestral_provenance'] = ancestry
            record['input_checksums']['ancestral_source'] = ancestry['sha256']
            if ancestral_fasta or ancestral_tsv:
                record['input_paths']['ancestral_source'] = str(ancestral_fasta or ancestral_tsv)
        pairs = list(combinations(counts, 2))
        if legacy:
            pair_numbers = {p: i for i, p in enumerate(pairs, 1)}

            def write_legacy(pair, df):
                values = df[statistic].to_numpy()
                first = np.arange(len(df)) * (window_size if statistic == 'delta_tajima_d' else 1)
                last = first + (window_size - 1 if statistic == 'delta_tajima_d' else 0)
                if not np.array_equal(positions[first], df['variant_pos']):
                    raise ValueError('Legacy marker identities are out of alignment')
                status = np.zeros(len(df), dtype=np.uint8)
                status[np.isnan(values)] = STATUS_CODES['nan_unattributed']
                status[np.isinf(values)] = STATUS_CODES['infinite_score']
                _write_pair(stage, pair_numbers[pair], pair, record, values, status, first, last, keys, ranks=df)

            compute_core.run(str(zarr_dir), str(panel_file), str(stage), test=statistic,
                             d_tajima_d_size=window_size, chunked=chunked, output_writer=write_legacy,
                             on_pair_start=lambda pair: context.update(pair=pair))
        else:
            for i, (a, b) in enumerate(pairs, 1):
                context['pair'] = (a, b)
                if statistic in ('xpehh', 'xpnsl'):
                    options.update(haplotypes_a=data.haplotypes(a, indices), haplotypes_b=data.haplotypes(b, indices))
                result = compute_pair(statistic, positions, counts[a], counts[b], pair=(a, b), **options)
                polymorphic = None
                if statistic == 'delta_daf':
                    polymorphic = pair_polymorphic(counts[a].ac, counts[a].an, counts[b].ac, counts[b].an)
                _write_pair(stage, i, (a, b), record, result.values, result.status_code, result.start_index,
                            result.end_index, keys, polymorphic=polymorphic)
        context['pair'] = None
        write_inventory(stage)
